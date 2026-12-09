# IE-v2 T0 报告：以纯 RLG 姿态参考 `R_rlg` 在 PG1 只读复测 E2 参数 `(c, τ_int)`

- **主机与环境**：`9950x`（容器 `lio-lab`，仓库 `/project`）
- **脚本**：`scripts/ie_v2/recheck_e2_pg1_rlg.py`
- **冻结配准二进制**：`outputs/e2/build/e2_reg_cli`（sha256: `e24d3d99d6cb4707150fb5b29635ebefdda7dfdf42e22c71523529f755b59291`）
- **冻结姿态参考**：`scripts/ie3s/rlg_ref.py:build_pure_rlg_ref`（零参数、地球自转补偿纯 RLG 捷联积分）
- **总判定**：**HARD STOP（常参 `Γ_k` 不普适，硬停止）**
- **证据强度**：**中等（Moderate）**

---

## 1. 结论摘要

1. **原 E2 方法精确复现（通过）**：在 Beltway1 原数据（`outputs/e2/Beltway1/M_GT_step1_v6/registrations.csv`）上复现 `gamma_N` 与 `tau_int_W50`，与 `experiments/e2-common-mode/g3_temporal.json` 绝对误差均为 `0.0`；两轴算术均值 `c = 9.917e-4`（相对设计值 `1.0e-3` 差 `-0.83%`）、`τ_int = 3.165 s`（相对设计值 `3.0 s` 差 `+5.51%`），均落在 `±20%` 容差内（来源：`outputs/ie_v2/t0/repro_e2_orig.json`）。
2. **Beltway1 切换 `R_rlg` 姿态参考一致性验证（通过）**：仅将姿态参考从 `R_lvl` 替换为 `R_rlg`（刚体共系，零新增参数），Beltway1 原外参下 `c_RLG / c_GT = 0.967`、`τ_RLG / τ_GT = 0.992`；RLG 重标定外参下 `c_RLG / c_GT = 1.182`、`τ_RLG / τ_GT = 1.098`，全部落在 `[0.8, 1.25]` 门限内（来源：`outputs/ie_v2/t0/t0_verdict.json`）。
3. **PG1 以 `R_rlg` 按原方法复测（触发 HARD STOP）**：换用 `R_rlg` 消除了原 PG1 GT 的室内姿态漂移（`0.2971°` RMS），使 `c_PG1` 从原污染值 `1.424e-2` 下降 `3.44–3.57×`，但仍停留在 `3.991e-3`（原外参）/ `4.136e-3`（RLG 重标定外参）：
   - **主口径（原外参对称，PG1 RLG vs Beltway1 RLG）**：`c_PG1 / c_Beltway1 = 4.161`（超限 `> 3.0`），`τ_PG1 / τ_Beltway1 = 1.357`（落入 `[1/3, 3]`）；
   - **对称重标定口径（PG1 RLG recal vs Beltway1 RLG recal）**：`c_PG1 / c_Beltway1 = 3.529`（仍超限 `> 3.0`），`τ_PG1 / τ_Beltway1 = 1.243`；
   - **相对原 Beltway1 GT 基准**：`c` 比值为 `4.024`（原外参）/ `4.170`（重标定），`τ_int` 比值为 `1.346` / `1.366`；
   - **分轴与几何均值**：roll 单轴比值 `4.20–6.26×`、pitch 单轴比值 `3.25–3.82×`、两轴几何均值比值 `3.69–4.65×`，**所有口径均超出 `[1/3, 3]`**（来源：`outputs/ie_v2/t0/t0_verdict.json`）。
4. **按 `IE_V2_DESIGN_FINAL_carbon.md §6.1` 判定**：触发前置硬停止（`HARD STOP`），**常参 `Γ_k` 不普适，不锁定几何均值，不进入 IE-v2 编码**。

---

## 2. E2 参数 `(c, τ_int)` 的精确定义与输入数据（任务 1）

### 2.1 脚本与输入溯源
- **配准驱动与冻结二进制**：`scripts/e2/run_e2.py` 调用 `outputs/e2/build/e2_reg_cli`（源码位于 `tools/e2_subset_reg/`），以 300 帧滑动窗口构建体素局部地图（`filter_size_map=0.5 m`, `filter_size_surf=0.5 m`, `point_filter_num=4`, `blind=2.0 m`, `det_range=150.0 m`），并在每帧执行多子集点面配准（`FULL`, `COMB(A/B)`, `RAND(mhalf_k0/k1)` 等）。
- **原 E2 输入数据**：
  - Beltway1：`outputs/e2/Beltway1/M_GT_step1_v6/registrations.csv`（`meta.json` 参数：`start_frame=300, end_frame=2299, step=1, seed=42, dt_ms=2.0, ext_roll=-0.1°, ext_pitch=0.23°, ext_yaw=-0.2°`）与 `outputs/e2/Beltway1/gt_jitter_hydrogen.csv`；
  - ParkingGarage1：`outputs/e2/ParkingGarage1/M_GT_step1_v6/registrations.csv`（`meta.json` 参数：`start_frame=300, end_frame=2237, step=1, seed=42, dt_ms=4.0, ext_roll=0.0°, ext_pitch=0.25°, ext_yaw=-0.2°`）与 `outputs/e2/ParkingGarage1/gt_jitter_hydrogen.csv`。
- **原统计脚本与结果**：`scripts/analysis/e2_g3_temporal.py` + `scripts/analysis/e2_verdict.py` → `experiments/e2-common-mode/g3_temporal.json`；设计终稿对标定基准的引用见 `experiments/ieskf-redesign/IE_V2_DESIGN_DRAFT_carbon.md:35` 与 `IE_V2_DESIGN_FINAL_carbon.md §2.3`。

### 2.2 精确数学定义
在过滤 `data_mode==real`、`failed==0`、`is_gt_jump_pm2==0`、`is_low_speed==0`（速度 `≥ 1.0 m/s`）的有效帧集合上，对横滚（`e_roll`）与俯仰（`e_pitch`）分别计算：
1. **跨子集时滞对称互协方差**（`COMB` 的 `A` 与 `B` 两个互补半帧子集，去均值后，`W = 50` 帧）：
   302634C(m) = \frac{1}{n_m}\sum_{k} \bigl[e_A(k)e_B(k+m) + \mathbf{1}_{m>0}\,e_A(k+m)e_B(k)\bigr], \quad m = 0,1,\dots,W-1302634
2. **帧内共模方差与单点独立方差**：
   - `b = C(0) - σ²_jitter`（扣除参考姿态高频白噪声上界 `Var(r)/2`；实际仅占 `C(0)` 的 `0.05%–2.05%`）；
   - `a = mean_k[ (m_k / 2) · (e_{mhalf,k0}(k) - e_{mhalf,k1}(k))² ]`（来自同帧 `RAND` 随机半帧对，参考姿态误差精确抵消）；
   - `N = median_k(n_eff)`（来自 `FULL/full`）。
3. **参数 `c` 与 `τ_int`**：
   - 帧内信息高估 `γ_N = 1 + N · b / a = 1 + c · N`，故 **`c = b / a = (γ_N - 1) / N`**；
   - Bartlett 窗积分相关时间（帧数）`τ_int,frames = 1 + 2 ∑_{m=1}^{W-1} (1 - m/W) · [C(m) / C(0)]`，乘以名义扫描周期 `Δt = 0.1 s`（实测中位帧间隔 Beltway1 `0.099974 s`、PG1 `0.099975 s`）得 **`τ_int = τ_int,frames × 0.1 s`**；
   - 两轴汇总：按 `IE_V2_DESIGN_DRAFT_carbon.md:35`，取 roll 与 pitch 两轴算术均值（同时报告两轴几何均值与分轴值，300 帧分块自助法 `NB=2000, seed=20261206` 给出 95% CI）。

---

## 3. Beltway1 原方法复现（任务 2）

来源：`outputs/ie_v2/t0/repro_e2_orig.json`，对照 `experiments/e2-common-mode/g3_temporal.json`。

| 序列 / 轴 | 有效帧数 `n` | `N_match` | `b` (`rad²`) | `a` (`rad²`) | `γ_N` [95% CI] | `c = b/a` [95% CI] | `τ_int` (s) [95% CI] | 与 `g3_temporal.json` 差 |
| --- | ---: | ---: | ---: | ---: | --- | --- | --- | --- |
| Beltway1 / roll | 1394 | 7219.0 | 1.060e-7 | 1.814e-4 | 5.218 [3.18, 8.47] | 5.842e-4 [3.02e-4, 1.03e-3] | 2.625 [0.765, 2.892] | `0.0` / `0.0` |
| Beltway1 / pitch | 1394 | 7219.0 | 1.970e-7 | 1.408e-4 | 11.101 [3.36, 23.28] | 1.399e-3 [3.27e-4, 3.09e-3] | 3.706 [1.312, 4.188] | `0.0` / `0.0` |
| **Beltway1 两轴均值** | 1394 | 7219.0 | — | — | **8.159** | **9.917e-4**（几何均值 9.042e-4） | **3.165 s**（几何均值 3.119 s） | — |
| *PG1 原 GT（已作废）* | 1636 | 3998.5 | 5.213e-6 / 3.187e-6 | 3.652e-4 / 2.244e-4 | 58.08 / 57.78 | **1.424e-2**（roll 1.428e-2, pitch 1.420e-2） | **4.028 s**（roll 4.134, pitch 3.923） | `0.0` / `0.0` |

- **复现校验**：`c_mean / 1.0e-3 = 0.9917`（-0.83%），`τ_int_mean / 3.0 s = 1.0551`（+5.51%），均满足 `±20%` 容差（`passed = true`）。

---

## 4. `R_rlg` 姿态替换方法说明（唯一变量，零自由参数）

在保持 `e2_reg_cli` 二进制、全部配准参数、GT 位置阶跃修复（Beltway1 edge 438、PG1 edge 485）与帧掩码完全不变的前提下，仅替换 `_poses.txt` 中的姿态与共系位置：
- 调用 `scripts/ie3s/rlg_ref.py:build_pure_rlg_ref(seq)` 得到零参数纯 RLG 姿态 `R_rlg`（在开阔静止锚点 `k_anc` 处以参考加速度调平的世界系 `W_rlg` 中定义：Beltway1 `k_anc=1601`，PG1 `k_anc=1145`）。
- 为保证位置与姿态处于**同一刚体世界系**（避免引入 `Q_e2_to_rlg` 常值倾角剪错：Beltway1 `[-0.0241°, -0.0251°, 0°]`，PG1 `[+0.0882°, +0.0459°, 0°]`），将修复阶跃后的 `p_lvl` 同步左乘常值正交阵 `Q_e2_to_rlg = R_rlg[k_anc] @ R_lvl_e2[k_anc]^T`，即 `p_rlg_world = Q_e2_to_rlg @ p_lvl`。该变换是全局常值刚体旋转，不改变任何机体系误差或相对位姿，且零新增参数（来源：`outputs/ie_v2/t0/t0_diagnostics.json`）。
- 扣除白噪声项 `σ²_jitter`：按同口径计算 `R_rlg` 帧间增量相对 200 Hz 精确陀螺积分的方差上界 `Var(r)/2`（占 `C(0)` 仅 `0.17%–2.05%`，不扣除时 `c` 变化 `< 2.1%`）。
- **两套外参对称对照**：
  1. **原外参口径（`orig_ext`）**：严格沿用 `M_GT_step1_v6/meta.json` 原外参（Beltway1 `dt=2 ms, r=-0.10°, p=0.23°, y=-0.20°`；PG1 `dt=4 ms, r=0.0°, p=0.25°, y=-0.20°`）。
  2. **RLG 重标定口径（`recal_ext`）**：按原 E2 完整流程（`calibration_v3` 相同窗口与步长），以 `R_rlg` 重新运行 `e2_reg_cli --mode calibrate`：
     - Beltway1 `Beltway1_RLG_cal`：`dt=0 ms, r=-0.15°, p=0.28°, y=-0.15°`，`mean_res=0.05618 m`（原 GT 标定 `0.05658 m`，每维仅差 1 步长；来源：`outputs/ie_v2/t0/Beltway1_RLG_cal/calibration_summary.json`）。
     - PG1 `PG1_RLG_cal`：`dt=8 ms, r=0.0°, p=0.35°, y=-0.20°`，`mean_res=0.05087 m`（原 GT 标定 `0.05144 m`；pitch 从 `0.25°` 回到 `0.35°`，吻合原 PG1 GT 相对 `R_rlg` 的 `-0.144°` 平均俯仰偏差；来源：`outputs/ie_v2/t0/PG1_RLG_cal/calibration_summary.json`）。

---

## 5. Beltway1 换用 `R_rlg` 验证（任务 3）

来源：`outputs/ie_v2/t0/Beltway1_RLG_orig_ext/g3_metrics.json`、`outputs/ie_v2/t0/Beltway1_RLG_recal_ext/g3_metrics.json`、`outputs/ie_v2/t0/t0_verdict.json`。

| 配置 | `N_match` | roll `c` / `τ_int(s)` | pitch `c` / `τ_int(s)` | 两轴均值 `c` (相对 GT) | 两轴均值 `τ_int(s)` (相对 GT) | `[0.8, 1.25]` 判定 |
| --- | ---: | --- | --- | --- | --- | --- |
| Beltway1 原 GT (`M_GT_step1_v6`) | 7219.0 | 5.842e-4 / 2.625 | 1.399e-3 / 3.706 | 9.917e-4 (1.000) | 3.165 (1.000) | 基准 |
| `Beltway1_RLG_orig_ext` | 7209.0 | 4.834e-4 / 2.489 | 1.435e-3 / 3.788 | **9.592e-4 (0.967)** | **3.139 (0.992)** | **PASS** |
| `Beltway1_RLG_recal_ext` | 7256.0 | 6.951e-4 / 2.957 | 1.649e-3 / 3.997 | **1.172e-3 (1.182)** | **3.477 (1.098)** | **PASS** |

- **结论**：在真值干净的 Beltway1 上将姿态参考换为 `R_rlg` 后，无论保持原外参（`0.967` / `0.992`）还是走完整重标定流程（`1.182` / `1.098`），比值均落在 `[0.8, 1.25]` 内，确认替换 `R_rlg` 参考本身不会扭曲 E2 测量结果。

---

## 6. PG1 以 `R_rlg` 复测与跨序列普适性判定（任务 4 & 任务 5）

### 6.1 PG1 完整测量结果
来源：`outputs/ie_v2/t0/PG1_RLG_orig_ext/g3_metrics.json`、`outputs/ie_v2/t0/PG1_RLG_recal_ext/g3_metrics.json`。

| 配置 / 轴 | 有效帧 `n` | `N_match` | `σ_β` (deg) | `a` (`rad²`) | `γ_N` [95% CI] | `c = b/a` [95% CI] | `τ_int` (s) [95% CI] | `ρ(49)` |
| --- | ---: | ---: | ---: | ---: | --- | --- | --- | ---: |
| `PG1_RLG_orig_ext` / roll | 1636 | 4047.0 | 0.0537 | 2.907e-4 | 13.24 [3.83, 24.04] | 3.025e-3 [6.98e-4, 5.69e-3] | 3.977 [3.251, 4.338] | 0.555 |
| `PG1_RLG_orig_ext` / pitch | 1636 | 4047.0 | 0.0547 | 1.839e-4 | 21.06 [8.00, 38.16] | 4.957e-3 [1.73e-3, 9.18e-3] | 4.542 [4.266, 5.309] | 0.426 |
| **`PG1_RLG_orig_ext` 均值** | 1636 | 4047.0 | — | — | **17.15** | **3.991e-3**（几何 3.873e-3） | **4.259 s**（几何 4.250 s） | — |
| `PG1_RLG_recal_ext` / roll | 1636 | 4036.0 | 0.0516 | 2.777e-4 | 12.79 [5.15, 17.21] | 2.920e-3 [1.03e-3, 4.02e-3] | 4.116 [3.199, 4.388] | 0.619 |
| `PG1_RLG_recal_ext` / pitch | 1636 | 4036.0 | 0.0555 | 1.756e-4 | 22.60 [6.16, 47.64] | 5.351e-3 [1.28e-3, 1.16e-2] | 4.529 [4.372, 5.722] | 0.348 |
| **`PG1_RLG_recal_ext` 均值** | 1636 | 4036.0 | — | — | **17.69** | **4.136e-3**（几何 3.953e-3） | **4.323 s**（几何 4.318 s） | — |

### 6.2 PG1 / Beltway1 比值与 `[1/3, 3]` 判定矩阵
来源：`outputs/ie_v2/t0/t0_verdict.json`。

| 对比口径 | `c_PG1 / c_BW1` (两轴均值) | `c` 几何均值比 | roll / pitch `c` 比 | `τ_PG1 / τ_BW1` (两轴均值) | `[1/3, 3]` 判定 |
| --- | ---: | ---: | --- | ---: | --- |
| **主口径：`PG1_RLG_orig_ext` / `BW1_RLG_orig_ext`** | **4.161** | 4.649 | 6.258 / 3.454 | **1.357** | **HARD STOP**（`c` 超限） |
| **对称重标定：`PG1_RLG_recal_ext` / `BW1_RLG_recal_ext`** | **3.529** | 3.693 | 4.201 / 3.246 | **1.243** | **HARD STOP**（`c` 超限） |
| 对原 Beltway1 GT：`PG1_RLG_orig_ext` / `BW1_GT` | **4.024** | 4.283 | 5.178 / 3.543 | **1.346** | **HARD STOP**（`c` 超限） |
| 对原 Beltway1 GT：`PG1_RLG_recal_ext` / `BW1_GT` | **4.170** | 4.372 | 4.999 / 3.824 | **1.366** | **HARD STOP**（`c` 超限） |
| 对设计标称值（`1.0e-3, 3.0 s`）：orig / recal | **3.991 / 4.136** | — | — | **1.420 / 1.441** | **HARD STOP**（`c` 超限） |

所有外参、分母与汇总口径均一致判定为 **HARD STOP**。按规定不计算待锁定几何均值，不修改方法以求通过。

---

## 7. 只读机制诊断与证据强度评估

来源：`outputs/ie_v2/t0/t0_diagnostics.json`（全部为只读事后诊断，不影响主判定）。

### 7.1 为什么换用 `R_rlg` 后 `c_PG1` 仍为 Beltway1 的 3.5–4.2 倍？
1. **独立于 GT 的局部建图验证（`M_LIO_v4`）同向支持 PG1 共模更强**：在完全不使用 GT 位姿建图的原 E2 `M_LIO_v4` 上（来源：`outputs/e2/{Beltway1,ParkingGarage1}/M_LIO_v4/registrations.csv`），Beltway1 的 `c_mean = 1.844e-4`（roll `2.80e-4`, pitch `8.91e-5`），而 PG1 的 `c_mean = 1.346e-3`（roll `8.74e-4`, pitch `1.82e-3`），比值达 **`7.30×`**。说明室内车库狭窄近墙、螺旋坡道与有限视场几何本身确实产生了显著高于室外开阔道路的单位点共模强度 `c`。
2. **PG1 室内位置真值 `p_gt` 存在残余高程慢变漂移（重要混淆披露）**：
   - 分段四分位显示（`PG1_RLG_recal_ext`）：开阔屋顶段 Q3（帧 `1247..1719`，GNSS 良好，`t_err_z_std = 0.0156 m`）的 `c_mean = 5.76e-4`（`σ_β = 0.025° / 0.010°`），与 Beltway1 接近；而室内无 GNSS 坡道段 Q1/Q2/Q4 的 `c_mean` 达 `2.59e-3 – 5.79e-3`，且全段 `t_err_z_std = 0.0463 m`（Beltway1 仅 `0.0127 m`）。
   - 将 `PG1_RLG_recal_ext` 残差与无高程发散轨迹 `outputs/ie2/IE2_PG/rep1/trajectory.tum` 的 300 帧窗相对高程差 `dz_win300` 比对，发现 `Corr(t_err_z, e_pitch) = +0.6901`、`Corr(t_err_z, dz_win300) = -0.6419`、`Corr(e_pitch, dz_win300) = -0.5792`（线性解释方差 `R² = 33.5%`）。
   - 这表明：**`R_rlg` 虽彻底消除了 PG1 的姿态真值误差，但建图仍依赖 Odyssey 室内位置真值 `p_gt`，其室内慢变高程误差（`~5–10 cm / 30 s`）仍向 `c_PG1` 注入了一定比例的伪影**（粗估若按 `1 - R²` 线性折扣，`c_PG1` 约降到 `~2.7e-3`，靠近 `3×` 边界）。
3. **统计不确定性与窗口截断**：
   - 300 帧分块自助法下有效块数仅约 5–6 块，`c_PG1` 95% CI 较宽（如 `recal_ext` roll `[1.03e-3, 4.02e-3]`, pitch `[1.28e-3, 1.16e-2]`），下界与 Beltway1 上界存在重叠；
   - PG1 在 `W=50`（5 s）窗末端自相关 `ρ(49)` 仍高达 `0.35–0.62`，说明 `τ_int = 4.26–4.32 s` 已被 5 s 窗口截断，实际相关时间比表观比值 `1.24–1.36×` 更长。

### 7.2 证据强度评级：**中等（Moderate）**
- **支持硬停止的正面强度**：方法严格零改动、Beltway1 复现误差 `< 6%`、`R_rlg` 对照校验通过 `[0.8, 1.25]`、所有外参/分母/单轴/均值口径全部一致超 `3×`（`3.53–6.26×`），且不依赖 GT 的 `M_LIO_v4` 同样指向 PG1 远高于 Beltway1（`7.30×`）。
- **降级为“中等”的诚实保留**：PG1 室内位置真值 `p_gt` 自身的高程慢变漂移未能通过仅替换姿态 `R_rlg` 消除（`R² = 33.5%` 相关），且分块自助法 95% CI 较宽；因此当前证据明确支持按预锁规则触发 **HARD STOP**，但若需完全剥离 `p_gt` 位置误差以精确标定真实室内 `c`，则需不依赖 GNSS 室内 `p_gt` 的真值位置或退守不依赖常参 `Γ_k` 的方案（参见 `IE_V2_DESIGN_FINAL_carbon.md §6.4` 的 `M-lite`）。

---

## 8. 产物清单（均位于 `9950x`）

- 脚本：`scripts/ie_v2/recheck_e2_pg1_rlg.py`
- 复现结果：`outputs/ie_v2/t0/repro_e2_orig.json`
- Beltway1 `R_rlg` 实测：
  - `outputs/ie_v2/t0/Beltway1_RLG_orig_ext/{meta.json, g3_metrics.json, registrations.csv}`
  - `outputs/ie_v2/t0/Beltway1_RLG_cal/calibration_summary.json`
  - `outputs/ie_v2/t0/Beltway1_RLG_recal_ext/{meta.json, g3_metrics.json, registrations.csv}`
- PG1 `R_rlg` 实测：
  - `outputs/ie_v2/t0/PG1_RLG_orig_ext/{meta.json, g3_metrics.json, registrations.csv}`
  - `outputs/ie_v2/t0/PG1_RLG_cal/calibration_summary.json`
  - `outputs/ie_v2/t0/PG1_RLG_recal_ext/{meta.json, g3_metrics.json, registrations.csv}`
- 汇总与诊断：`outputs/ie_v2/t0/t0_verdict.json`、`outputs/ie_v2/t0/t0_diagnostics.json`、`outputs/ie_v2/t0/REPORT.md`
