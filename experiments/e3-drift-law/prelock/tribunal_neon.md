### 1. 理论修正（T1′ 下）
- **T1-2 漂移律**：帧内独立项被 $1/N$ 压制，主项由 T1′ 的全帧慢变偏差 $\beta(t)=\mu_{\text{eff}}+\tilde\beta(t)$ 主导（Beltway1 上 $\sigma_\beta\approx 0.02^\circ$、$\tau_{\text{int}}\approx 3\text{ s}$，来源 E2 报告）。在 $s \gg v\tau_{\text{int}}$ 处：
  $$\mathbb{E}\|\Theta(s)\|^2 = D_\theta\,s + \left\|\frac{\bar\eta}{L_{\text{map}}}\int_0^s R_z(\psi(u))\,\mu_{\text{eff}}\,du\right\|^2,\quad D_\theta = \left(\frac{\bar\eta}{L_{\text{map}}}\right)^2 v\!\left(\sigma_{\beta,r}^2\tau_{\text{int},r}+\sigma_{\beta,p}^2\tau_{\text{int},p}\right) + \mathcal{O}\!\left(\frac{\sigma_{\text{ind}}^2 v}{N f_s}\right)$$
  - 可测量量：$\sigma_\beta,\tau_{\text{int}},\mu_{\text{eff}}$（E2 离线配准）、$\bar\eta$（逐帧入图率）、$L_{\text{map}}$（有效匹配点水平杠杆臂 RMS）、$v$（弧长/时间，Beltway1 $\approx 7.65\text{ m/s}$）；帧率 $f_s=10\text{ Hz}$ 在 $\tau_{\text{int}}\gg 1/f_s$ 时于主项中抵消。
  - 量级提示：若 $L_{\text{map}}\sim 20\text{–}40\text{ m}$、$\bar\eta\sim 0.5$，纯扩散项在 Beltway1 终点仅 $\sim 0.07^\circ\text{–}0.15^\circ$，远小于实测 $1.5^\circ\text{–}1.7^\circ$，提示 **Beltway1 可能由弹道项 $\mu_{\text{eff}}$ 主导**（待验证）。
- **T1-3 协方差坍缩**：**阶数不改**（`use-ikfom.hpp` 仅 12 维噪声、`Q_g≡0` 已核实），但需补两条限定：① 仅在 $k \gg f_s\tau_{\text{int}}\approx 30$ 帧且脱离初始先验 `init_P(21,21)=1e-5`（`IMU_Processing.hpp:213`）后进入渐近律 $\sigma_g=\mathcal{O}(k^{-1/2})$、$\text{NEES}_g=\Omega(k^2)$（扩散）或 $\Omega(k^3)$（弹道）；② 常数前置因子被 $\Gamma$ 放大 $10^2\text{–}10^3$ 倍。

---

### 2. E3 实验设计与工程实现（仅开发集）

#### 必做代码改动与两个关键工程坑（核实自源码）
1. **入图率 $\eta$ 逐帧记录（可行，约 15 行 C++）**：
   - `laserMapping.cpp:474–476` 存在覆写 bug：`add_point_size = ikdtree.Add_Points(PointToAdd, true)` 的真实入图数（`ikd_Tree.cpp:520` 返回实际替换/插入的 `tmp_counter`）被第 476 行覆盖成候选数，且 `covariance_log` 在第 1161 行写入、早于第 1177 行 `map_incremental()`。
   - 改法：在 `map_incremental()` 保存 `added_ds = ikdtree.Add_Points(PointToAdd, true)`、`added_nods = ikdtree.Add_Points(PointNoNeedDownsample, false)`、`feats_down_size`、`ikdtree.validnum()` 及有效匹配点水平杠杆臂 RMS $L_{\text{eff}}$，**另写独立文件 `map_stats.csv`**（不改 `states.csv` 110 列，避免破坏下游脚本）。
2. **`Q_g > 0` 改动位置（约 10 行 C++，零模板侵入）**：
   - 勿扩 `use-ikfom.hpp` 的 12→14 维模板（改动面大，且 `esekfom.hpp:384` 用 `(dt*f_w)*Q*(dt*f_w)^T` 会引入 $dt^2$ 缩放坑）。
   - 推荐：在 `laserMapping.cpp` 新增参数 `mapping/grav_proc_noise`（默认 `0.0`，单位 $\text{rad}^2/\text{s}$），在每帧 `p_imu->Process(...)` 后、`kf.update_...` 前执行 `P(21,21)+=q_g*dt_scan; P(22,22)+=q_g*dt_scan; kf.change_P(P)`（S² 切空间已验证位于索引 21–22，见 `laserMapping.cpp:1082`）。
3. **`max_range` 截断与 Launch 覆盖坑（必修）**：
   - **坑 1**：`FAST_LIO` 无最大测距过滤！`mapping/det_range` 仅用于 `lasermap_fov_segment` 滑窗（`laserMapping.cpp:255`），`preprocess.cpp` 仅滤除 `< blind`。必须新增 `preprocess/max_range`（默认 `150.0`），在 `preprocess.cpp` Ouster 分支加 `if (range > max_range*max_range) continue;`。
   - **坑 2**：`configs/odyssey/fastlio2_odyssey.launch:6–8` 在 `<rosparam command="load"/>` 之后硬编码了 `filter_size_surf=0.5`、`filter_size_map=0.5`、`cube_side_length=1000`，会**静默覆盖** `run_lio_matrix.py` 注入的 YAML 值！需把这 3 项迁入 `base_config` 并从 launch 移除（`run_lio_matrix.py` 会校验键存在性）。

#### 矩阵配置、运行次数与耗时（4 路并行，单次 2–3 min）
| 组别 | 目的 | 配置（均基于 `C0_base` + `map_stats.csv`） | 序列×重复 | 次数 | 并行耗时 |
| --- | --- | --- | --- | --- | --- |
| E3-A 基线与幂律 | 测 $\text{rms\_dtilt}(\Delta s)$、$\sigma_g(k)$、$\text{NEES}_g(k)$、$\eta(k)$、$L_{\text{eff}}(k)$ | `C0_base` | Beltway1×3 | 3 | ~3 min |
| E3-B $L_{\text{map}}$ 消融 | 检验漂移率随 $L_{\text{map}}^{-1}$ 缩放 | `max_range` ∈ `{25, 40, 70, 150}` m | Beltway1×3（150 复用 A） | 9 | ~9 min |
| E3-C 体素消融 | 检验 `voxel_size` 对 $\eta$ 与 $\beta$ 的耦合影响 | `filter_size_map` = `filter_size_surf` ∈ `{0.25, 0.5, 1.0}` m | Beltway1×3（0.5 复用 A） | 6 | ~6 min |
| E3-D $Q_g$ 对照 | 检验 T1-3 协方差坍缩与 $Q_g>0$ 恢复一致性 | `grav_proc_noise` ∈ `{0, 1e-7, 1e-6, 1e-5}` $\text{rad}^2/\text{s}$ + `C3_lockg` | Beltway1×3（0 复用 A） | 12 | ~12 min |
| E3-E PG1 仅测坍缩 | 不依赖真值姿态，仅验 $\sigma_g(k)\propto k^{-1/2}$ 与 Z/闭环 | `C0_base` + `grav_proc_noise=1e-6` | PG1×2 | 4 | ~3 min |
| **合计** | 加上 `run_lio_matrix.py` 首次干跑与健康度验证 | — | — | **34 次** | **~33 min** |

#### 事前锁定预测（避免循环论证）
- **参数冻结源**：用 **Beltway1 前 30%（前 ~530 m，约 70 s）** 的 E2 离线子集配准估计 $(\sigma_\beta,\tau_{\text{int}},\mu_{\text{eff}})$，以及对应 `max_range` 下的静态几何 $L_{\text{eff}}$ 与前 30% 的 $\bar\eta$；**写死预测脚本与 SHA256 后，在后 70%（~1.23 km）** 上评估 $\text{rms\_dtilt}(\Delta s)$（$\Delta s\in[20,600]\text{ m}$）与 `max_range` 缩放斜率。
- **证伪判据**：① 后 70% 上预测与实测 $\text{rms\_dtilt}(\Delta s)$ 偏差 $> 1$ 个数量级（或双对数斜率在 $L_{\text{map}}$ 消融中非负/无单调下降）；② `C0_base` 在 $k\in[100,2000]$ 区间 $\log\sigma_g$ 对 $\log k$ 斜率偏离 $-0.5$ 超过 $\pm 0.15$，或 $\text{NEES}_g$ 增长阶数 $< 1.5$；③ $Q_g>0$ 后 $\sigma_g$ 仍以 $k^{-1/2}$ 坍缩。
- **PG1 用法**：因 E2 证实 PG1 真值有 $\sim 0.1^\circ$ 慢变姿态误差，**严禁用 PG1 做 T1-2 倾角漂移率或 $\text{NEES}_g$ 检验**；PG1 仅可用于**不依赖真值姿态的辅助验证**：`σ_g(k) ∝ k^{-1/2}` 内部协方差坍缩、以及停车段加速度计调平/起终点高程差（Z 是否受真值污染需先用首尾静止段核对，**待验证**）。

---

### 3. 致命风险与预防
1. **静默配置失效（工程致命坑）**：未改 `preprocess.cpp` 就调 `det_range`，或未删 `fastlio2_odyssey.launch` 的 `<param>` 就调 `filter_size_map`。**预防**：在 `map_stats.csv` 首行记录生效的 `max_range/filter_size_map/q_g`，并加 10 秒烟雾测试核对点云最大半径与下采样体素。
2. **`max_range` 缩小时同时改变了 $\beta$ 与 $\eta$（混淆）**：切近距点不仅减小 $L_{\text{map}}$，还会改变点数 $N$、$\sigma_\beta$ 与 $\eta$，审稿人会质疑“不是纯 $L_{\text{map}}^{-1}$ 缩放”。**预防**：在每个 `max_range` 下用 E2 离线工具**分别**测出该截断半径对应的 $(\sigma_\beta,\mu_{\text{eff}})$，并结合实测 $\bar\eta$ 代入公式做全量预测，而非只画 $L_{\text{map}}^{-1}$。
3. **单序列外推与前后段非平稳**：Beltway1 是唯一真值干净的开发序列，前 30% 与后 70% 路况/曲率不同。**预防**：在预测公式中显式代入后 70% 的真实航向 $\psi(s)$ 积分弹道项，并区分直道段与弯道段分组报告；同时诚实披露为单序列开发集验证。
4. **`Q_g>0` 与 `ba` 耦合失稳**：增大 `q_g` 可能让滤波器把倾角误差甩给 `ba` 而导致发散。**预防**：同步在 `states.csv` 监控 `ba` 范数、Z RMSE 与 `C3_lockg` 对照。

---

### 4. 最小可行版本（只做 3 件事，总耗时 ~15 min）
1. **修两坑 + 打点**：改 `preprocess.cpp` 加 `max_range`、删 launch 硬编码 `<param>`、加 `map_stats.csv` 记真实 $\eta$ 与 $L_{\text{eff}}$、加 `grav_proc_noise` 开关（约 40 行 C++）。
2. **跑 Beltway1 核心 12 次**：`C0_base`（3 次）、`max_range∈{30, 60}`（6 次）、`grav_proc_noise=1e-6`（3 次），4 路并行约 10–12 min。
3. **事前锁定检验两件事**：前 30% 定标 $\to$ 后 70% 预测 $\text{rms\_dtilt}(\Delta s)$ 与 `max_range` 缩放（检验 T1-2）；拟合 $\sigma_g(k)$ 与 $\text{NEES}_g(k)$ 幂律并对比 $Q_g>0$（检验 T1-3）。
