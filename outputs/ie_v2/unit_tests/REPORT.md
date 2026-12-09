# IEV2-A 实现与单测报告（FINAL3.1，主机：9950x）

- 仓库与分支：`/project/wt_iev2`（分支 `ie-v2`，起点 `ie3-simple@91266e5`）；构建目录：`/project/ws_iev2`（`catkin_make -DCMAKE_BUILD_TYPE=Release` 通过，无新增错误）。
- 规格依据：`experiments/ieskf-redesign/prelock/PRELOCK_IEV2.md`（优先）与 `IE_V2_DESIGN_FINAL31_carbon.md` §2.1–2.2。

## 1. 点面更新替换位置与 IEKF $\delta x$ 累积说明
- **替换函数**：`wt_iev2/algorithms/vag-fast-lio2/FAST_LIO/include/IKFoM_toolkit/esekfom/esekfom.hpp` 中 `esekf::update_iterated_dyn_share_ie`（**L2047–L2208**；原版 `update_iterated_dyn_share_modified` 与 `predict` 逐位未改）。
  - **L2098–L2160**：以正交变换 $Q=\mathrm{diag}(I_3,\hat R_W,I_{19})$ 在世界系对角化 $\Pi_{\text{tilt}}$（4 维：`rot_xy,theta`）、$\Pi_{\text{nav}}$（16 维：`pos,rot_z,R_LI,t_LI,vel,ba`）、$\Pi_0$（5 维：`bg,w_E`）；构造 $\tilde P^W=CC^\top$（4×4+16×16 块 LDLT），由 20×20 SPD LLT 推穿求 $\tilde S_L^W=C(I_{20}+C^\top M_{20}^W C)^{-1}C^\top$ 再回旋至 $\tilde S_L=Q^\top\tilde S_L^W Q$，与 $\tilde P(I+M_L\tilde P)^{-1}$ 代数恒等且在极端 $P$ 比例下消除跨轴舍入。
  - **L2162–L2166（IEKF 迭代）**：令 $K_h=\tilde S_L(\sigma_p^{-2}H_j^\top r_j)$、$K_x=\tilde S_L M_{L,j}$，前序累计增量 $\delta x^{(j)}=x^{(j)}\boxminus x^-$ 经 SO(3) 切空间平移为 `dx_new`，施加增量步 `dx_ = K_h + (K_x - I) * dx_new`；即 $\delta x^{(j+1)}=\delta x^{(j)}+\text{dx\_}=\tilde S_{L,j}(\sigma_p^{-2}H_j^\top r_j+M_{L,j}\delta x^{(j)})$，与规格完全一致（2 步迭代单测误差 `2.003e-15`）。
  - **L2185–L2203**：收敛后对全协方差 $P^-$ 执行 25×25 Joseph 更新 $P_L^+=(I-\tilde S_L M_L)P^-(I-\tilde S_L M_L)^\top+\tilde S_L M_L\tilde S_L^\top$，随后在 `laserMapping.cpp` 中顺序执行 B2 全状态更新（`ie_apply_b2_update`）与在线静置判定（`updateStaticStartup`）。

## 2. P0 单测结果（`outputs/ie_v2/unit_tests/test_iev2_unit.py`，`all_pass=true`）
| 单测项 | 实测指标 | 门限 | 结果 |
|---|---|---|---|
| 25D 流形与 $\omega_E$ 雅可比 FD | `df_dx=1.58e-10`, `df_dx_wE=2.31e-11`, `df_dx_rot_wE=2.49e-11`, `predict_Fx_wE=2.16e-10`, `df_dw=4.91e-10`, `p2p=5.41e-10`, `grav_rot=1.15e-10`, `grav_ba=5.38e-10` | `< 1e-6` | PASS |
| Q 离散化与 SO(3) 传播 | `q_rate_rel_err=7.22e-16`, `rot_transport_rel_err=9.41e-15` | `< 1e-12` | PASS |
| §2.1 子空间解耦 ①② | `cross_gain_xy_from_z=0.0`, `cross_gain_z_from_xy=0.0`, `pi0_cov_diff=0.0`, `pi0_state_diff=0.0`, `p_post_asym=0.0`, `P_min_eig=2.10e-9`, `sym_cloud_tilt=3.71e-15`, `iekf_2iter_spec_err=2.00e-15` | `< 1e-15` / `< 1e-14` / `>0` | PASS |
| B2 坡面 & 3D 旋转解析 | 坡面 `max_adyn_x=0.0`, `max_zk_err=[0.0076,0.0213,0.00003] mg`; 3D `max_zk_err=[0.0002,0.0213,0.0259] mg` (`ready@scan 9`) | `< 0.1 mg` | PASS |
| B2 含 $\omega_E$ 规范零阶不变 | `gauge_tilt=1.92e-14`, `gauge_yaw=2.82e-14` | `< 1e-12` | PASS |
| 统一先验 4×4 $(b_g,w_E)$ 块 | `cond(k=0)=4.67`, `cond(k=1)=31.65`, `P0_min_eig=1.13e-9`, `hx_B=8.88e-15` | `cond<100, >0` | PASS |
| 静置/动态起步合成序列 | 静置 5s `confirmed=true`, `bg_err=[3.92,2.86,5.81] dph`, `cond=11.16`, 移动后锁死; 动态速度/陀螺 `false_trigger=false, locked_off=true` | `< 20 dph`, 无误触发 | PASS |
| Off-path C++ 单测逐位一致 | `test_offpath_main` vs `test_offpath_wt` `sha256=6cbf4fb8...` | 逐位一致 | PASS |
| `C0_ie_warm` (`imu/warm_bg`) | `ie/enable=false` 首帧 `b_g` 误差 `0.0 rad/s`; `ie/enable=true` 已忽略 | `0` / 忽略 | PASS |
| 参数校验 `ROS_FATAL`（5 项） | 缺 `ie/latitude_deg`；设已删 `init_sigma_bg_dph`/`map_level`/`ba_freeze_T`/`gamma_k` 均立即致命退出 | 均 `ROS_FATAL` | PASS |

- **60 s Beltway1 轨迹逐位比较（`ws_iev2` `c0_ie.yaml` vs `ws_final`，`--offline` 闭环直读）**：
  - `ws_iev2`（597 帧）产出 `sha256=9f371171bc43761811187ff3eb9d5a2b194587eba430eb447ef1f42eaa008a68`，与 `ws_final` 前次运行（`task-364`）完全**逐位一致**（597/597 帧字节相同）。
  - 同批 `main1` vs `main2` 重复性存在 `ikdtree` 后台重建线程 + `MP_PROC_NUM=3` 导致的帧后非确定性（`exact_prefix=75`, `max_pos_diff=0.113 m`）；同批 `iev2` vs `main2` 为 `exact_prefix=200`, `max_pos_diff=0.046 m`，在 `main` 自身重复性内（故未声称任意两次单跑全 597 帧必同哈希）。

## 3. 60 s 冒烟摘要（`outputs/ie_v2/smoke/run_iev2_smoke.py`，零 GT 指标）
| 序列（前 60 s） | 帧数 | NaN/缺列 | `min P_min_eig` | `max/final ‖Θ‖` | `final b_g` (°/h) | `final w_E` (°/h) | 耗时 (mean/p95 ms) | 静置判定 |
|---|---|---|---|---|---|---|---|---|
| Beltway1 (`iev2.yaml`) | 597 | 0 / 0 | `1.64e-10` | `1.479° / 0.053°` | `[28.84, 254.93, 4.36]` | `[-4.28, -2.18]` | `36.9 / 60.4` | **未确认**（见 §5） |
| PG1 (`iev2`+`pg1_warm`) | 597 | 0 / 0 | `1.99e-10` | `1.933° / 0.013°` | `[57.89, 181.39, -5.07]` | `[15.39, -5.39]` | `30.8 / 59.1` | 未触发（正常锁死） |

## 4. 配置与 `git -C wt_iev2 diff --stat`
- 新增配置：`configs/ie_v2/{iev2,iev2_notheta,c0_ie,iev2_cold,pg1_warm}.yaml` 与脚本 `scripts/ie_v2/iev2_compute_pg1_warm.py`。
- `pg1_warm.yaml`（PG1 m300 原始 IMU `[111,118] s`，1749 样本，与 `t0e_run.py` elapsed 基准一致）：均值 `[57.339, 203.819, 66.883] °/h`（`[2.77986448e-4, 9.88144590e-4, 3.24256870e-4] rad/s`），`sha256=b5322d3823c81b1bda559e4a7558393cd3581845345fab70d62af9991b7a9119`；`run_iev2_batch.py --dry-run` 78 任务解析通过。

```text
 .../include/IKFoM_toolkit/esekfom/esekfom.hpp      | 183 +++++-----
 .../FAST_LIO/include/ie_gravity_obs.hpp            |  89 +++--
 .../vag-fast-lio2/FAST_LIO/include/ie_ikfom.hpp    | 391 ++++++++++++++++++---
 .../FAST_LIO/include/ie_imu_processing.hpp         | 251 ++++++++++++-
 .../vag-fast-lio2/FAST_LIO/src/IMU_Processing.hpp  |   5 +-
 .../vag-fast-lio2/FAST_LIO/src/laserMapping.cpp    | 215 ++++++-----
 6 files changed, 868 insertions(+), 266 deletions(-)
```

## 5. 规格解释、边界与待审查发现（未自行增删机制）
1. **SO(3) 协方差切空间平移**：原 IKFoM 在 IEKF 循环与更新末使用 $J_r(\delta\phi)=A(\delta\phi)^\top$ 平移 $P$，使 $R_{\text{cur}}J_r(\delta\phi)R_{\text{prop}}^\top=I+\frac{1}{2}[R_{\text{prop}}\delta\phi]_\times\neq I$，在 $P_{\text{common}}/P_{\text{diff}}\approx 2.7\times 10^6$ 时向 `P_w[rot_xy,theta]` 注入反对称偏斜引发 BW1 第 3 帧 65.7° 跳变。已改为保世界系不变的 $\exp(-\delta\phi)$ 平移（满足 $R_{\text{cur}}\exp(-\delta\phi)R_{\text{prop}}^\top=I$），消除 65.7° 跳变。
2. **BW1 首 1 s 静置判定未确认（待主线审视）**：在严格遵守规格（无新增机制、$\sigma_c=3^\circ$、$\tilde P$ 置零 `P[rot_z,theta]`、直接 $\hat R_W^+$ 入图）下，$R(\Theta)=\exp([\Theta_x,\Theta_y,0])$ 的 BCH 偏航非对易项 $\frac{1}{2}(\Theta_x\delta\alpha_y-\Theta_y\delta\alpha_x)e_z$ 耦合 $P_B/P_\psi\approx 2.7\times 10^6$，使 BW1 在 B2 激活前（`k=1`, `t=0.49 s`）产生 `1.42°` $\Theta$ 瞬态与 `P_22` 压缩；直接 $\hat R_W^+$ 入图导致 `k=5`（`dt=0.50 s`）位移 `0.0286 m`（`0.0572 m/s > 0.05 m/s`），触发严格锁死（`static_confirmed=false`，而 `k=6..11` 均为 `0.042→0.013 m/s`）。因未另造机制，当前仅如实记录；`IMU_init_ie` 在静置未锁死时用初始 ~0.3 s 静置均值作初步 `bg0`（$\kappa=0$，直至满 1 s 才升 $\kappa=1$），使 60 s 末 `w_E=[-4.28,-2.18] °/h`、`Θ=0.053°` 保持有界。
3. **温启动竖直自转与方差口径**：`ie/warm_bg_rad_s` 视作水平标定原始陀螺均值，初始化时扣 $e_z\Omega_E\sin\varphi$；`P_bg,xy = warm_sigma^2 I_2`（$\sigma_{\text{sens},xy}^2=\sigma_{\text{warm}}^2-\sigma_w^2$），$P_{b_g,z}=\sigma_{\text{warm}}^2$（对应水平标定 $\sigma_{w,z}=0$）。
4. **`ie_diag.csv` 兼容列**：完整保留 IE3S 全部列，末尾追加 `P_23,P_24,w_E_x,w_E_y,sigma_w_E_x,sigma_w_E_y`；原 `p_W_*` 与 `t_M_*` 均记录状态 `pos`（因已删除 `ie_p_W`）。

## 6. 追加 A 实现（IEV2-A2，主机：9950x）

### 6.1 修改范围与 diff 摘要
- **核心代码仅修改 1 个文件**：`wt_iev2/algorithms/vag-fast-lio2/FAST_LIO/include/ie_imu_processing.hpp`（零新增参数，未改其他 C++/YAML 文件；单测脚本同步更新 `outputs/ie_v2/unit_tests/test_iev2_unit.py`）。
  - **L90–L188**：新增 `computeRgc()`、`computeStaticSigmaCommonDeg()`（$\sigma_{c,\text{stat}}=\sqrt{\sigma_{xy}^2+(\sigma_{b_a,0}/g)^2}$，M 为 `0.104°`、E 为 `0.314°`）与纯 IMU 三门 `checkImuStaticDetail()`：三轴陀螺标准差 $\le 3\sqrt{Q_{\text{gyr}}f_s}$、$\|\bar\omega\|\le 3\sigma_{b_g,\text{cold}}+\Omega_E$、$|\|\bar f\|-g|\le 3\sqrt{\sigma_{b_a,0}^2+g^2 R_{g,c}/\Delta t}$（均取锁定配置，不用 `acc_cov=0.25`，$\sigma_{b_a,0}$ 取 `ie/init_sigma_ba_mg`）。
  - **L193–L249**：`updateStaticStartup` 删除 LIO 位移速度门与 `static_pos_hist_`，改为纯 IMU 三门判定；`fill_Q` 中的 $\|v_W\|$ 门保持不变。
  - **L326–L404**：`IMU_init_ie` 首帧 IMU 窗口经 `checkImuStatic` 判静且 `!cold_start` 时取 $\sigma_{c,\text{stat}}$，否则取 `3.0°`（`cfg_.init_sigma_common_deg`），并在 `IMU Init Done` 日志输出 `sigma_c`。
- `ws_iev2` Release 重编译通过；`git -C wt_iev2 diff --stat`：`ie_imu_processing.hpp` 由 `251` 行变动更新为 `306` 行（共 6 文件，`923 insertions(+), 266 deletions(-)`，较 IEV2-A 仅改此文件）。

### 6.2 P0 + 追加 A 单测结果（`test_iev2_unit.py`，`all_pass=true`）
- **全部原有 P0 单测重跑通过**：25D/$\omega_E$ 雅可比 FD（`≤8.81e-10 < 1e-6`）、Q 离散化与 SO(3) 传播（`≤9.41e-15`）、§2.1 子空间解耦（跨轴增益 `0.0`、`Pi0 diff=0.0`、`iekf_2iter=2.00e-15`）、B2 解析与规范不变（`≤2.82e-14`）、统一先验 4×4 块（`cond=4.67/31.65`）、Off-path C++ 单测逐位一致（`sha256=6cbf4fb8...`）。
- **新增追加 A 单测通过**：
  - 静止合成（M）：`IMU_init_ie` 取 $\sigma_c=0.104182^\circ$（$\sqrt{P_{21,21}}=0.104183^\circ$），在注入 `0.06 m/s` 伪 LIO 位置漂移下仍于 1.5 s 确认 `static_confirmed=true`，互协方差块精确满足 $\kappa=1$（`kappa_err=0.0`）；静止合成（E）取 $\sigma_c=0.314055^\circ$；`cold_start=true` 静止数据维持 $\sigma_c=3.0^\circ$ 且 `locked_off=true`。
  - 动态合成（三门逐项验证）：陀螺振动（`10×σ_white`）、匀速转动（`0.02 rad/s`）、比力模长偏离（`+0.8 m/s²`）均使 $\sigma_c=3.0^\circ$、`false_trigger=false`、`locked_off=true`。

### 6.3 60 s 冒烟结果与 PG1 sha256 核查（`run_iev2_smoke.py`，零 GT 指标）
| 序列（前 60 s） | 帧数 | NaN/缺列 | `min P_min_eig` | `k≤10 max ‖Θ‖` | `60s max/final ‖Θ‖` | `final b_g` (°/h) | `final w_E` (°/h) | 耗时 (mean/p95 ms) | 静置判定 |
|---|---|---|---|---|---|---|---|---|---|
| Beltway1 (`iev2.yaml`) | 597 | 0 / 0 | `1.01e-10` | **`0.0065°`** | `0.0768° / 0.0559°` | `[46.55, 254.82, -0.55]` | `[-1.30, -8.98]` (max `9.07`) | `36.6 / 64.1` | **`confirmed=true`** (`@1.10s`, 锁死 `@5.80s`) |
| PG1 (`iev2`+`pg1_warm`) | 597 | 0 / 0 | `9.37e-11` | `0.0874°` | `0.3741° / 0.0409°` | `[0.76, 142.11, -30.07]` | `[6.15, -49.04]` (max `49.45`) | `28.5 / 60.5` | 未触发（`@0.52s` 锁死） |

- **其余冒烟项**：`C0_ie_warm`（`init_bg_err=0.0`）与 5 项 `ROS_FATAL` 参数校验全部 PASS；Off-path BW1 60 s `ws_iev2` 产出 `sha256=52876b2c...`（与前批 `ws_final` `main1` 字节完全相同，同批 `main1` vs `main2` 仍有 `ikdtree` 后台重建非确定性 `exact_prefix=200`）。
- **PG1 温启动轨迹 sha256 对比（不一致原因说明）**：
  - 修订前：`58e4b5b30b974168073787c6b61f2bc5998856201eaa93cdb43b5add5001d073`（已留存 `outputs/ie_v2/smoke/pg1_60s_pre_addendumA_trajectory.tum`）；
  - 修订后：`07fd52a9325306950bdef8604019cb904578d8f2a98a2fc54bf7065a07499a5a`。
  - **根因**：PG1 起步 `IMU_init_ie` 窗口（`t=0..0.32 s`, `n=80`）处于平滑直线水平加速（$a_h\approx 0.45\text{ m/s}^2$，恰落入追加 A 明示盲区"无角振动的平稳水平匀加速"），三项纯 IMU 指标均低于阈值：`max_gyr_std=9.74e-4 ≤ 2.07e-3 rad/s`、$\|\bar\omega\|=2.53\text{e-3}\le 4.44\text{e-3 rad/s}$、$|\|\bar f\|-g|=0.015\le 0.244\text{ m/s}^2$。严格按追加 A 规则 1（判静且非 `cold_start`），`IMU_init_ie` 对 PG1 施加了 $\sigma_c=0.104^\circ$（随后 `t=0.52 s` 因 $\|\bar\omega\|=4.77\text{e-3}>4.44\text{e-3}$ 锁死，$\kappa$ 仍为 `0`）。因 PG1 水平加速导致初始比力调平带约 `2.6°` 俯仰误差（`rot_rpy=[0.173,-4.133,-0.006]°`），$\sigma_c=0.104^\circ$ 过紧使 B2 在 `t=1.4..5 s` 出现持续 `-0.48→-0.33 m/s²` 重力新息并泵入零偏与 $w_E$（终值 `b_g=[0.76,142.11,-30.07]`、`w_E_y=-49.04 °/h`，较修订前 `[57.89,181.39,-5.07]` 与 `-5.39 °/h` 明显偏移）。本实现严格忠于追加 A 未另造机制，建议矩阵启动前主线审视温启动路径（`has_warm_bg=true`）是否应保持 $\sigma_c=3^\circ$。

## 7. IEV2-A4：Beltway1 第 5 帧 IEKF 内迭代振荡（主机：9950x，未计算任何 GT 精度指标）

### 7.1 根因（追踪证实）
- **Claude 猜测部分成立，但病根不是"G 每次迭代都重新取值"本身**。病根在于：先验 P⁻ 的共模大方差轴没有随 Θ̂ 平移。exp(−δφ) 平移在世界系保持不变，Θ 是欧氏量、只做恒等平移，于是在整个内迭代中，P⁻ 的共模轴一直停在 B(Θ̂⁻)；而 H_j 与 G(Θ̂_j) 都在 Θ̂_j 处取值。两者的错位 (J_l(α̂_j)−J_l(α̂⁻))E_xy 是 ΔΘ 的一阶量，其 yaw 分量为 ½·J·ΔΘ（J 为 90° 旋转）。这个错位经 P_B·M（约 10⁶）放大，每次迭代产生一个垂直于上一步、且幅度更大的共模步。
- **追踪证据**（`smoke/trace_addb`，scan 5，Neon 留存）：
  - 在 G(Θ̂_j) 坐标下，共模信息 M_cc 依次为 3.0e-4→4.5e-2→0.49→2.88；
  - 交叉项 M_cd 依次为 8e2→1.2e4→2.4e4→7.7e4，与 ΔΘ 成正比；
  - |dθ| 为 0.29°→0.51°→1.05°→4.26°，方向逐次旋转约 90°。
- **离线合成复现**（`unit_tests/iev2_c_osc_experiment.cpp`；σ_c=3°，P 比例约 5e6，8–10 次迭代）：

  | 变体 | Θ̂⁻=0.1° | Θ̂⁻=2° | Θ̂⁻=4° |
  |---|---|---|---|
  | A 现状（G(Θ̂_j) + exp(−δφ)） | 收敛 | 发散，步长 1.7e-3°→3.1° | 发散，最大步长 6.1° |
  | B 仅冻结 G(Θ̂⁻) | 单步 8°，比现状更差 | 发散 | 发散 |
  | E / E′ 加规范平移 T_j | 第 2 步约 1e-7°，第 3 步约 1e-11° | 同左 | 同左 |

  变体 B 否定了"只冻结投影"：此时 yaw 行泄漏 H_j·B(Θ̂⁻)=−½g_z(JΔΘ)ᵀ 是一阶量，而不是 O(ΔΘ²)。

### 7.2 修复（零新增参数，只改 `esekfom.hpp::update_iterated_dyn_share_ie`）
1. **G 冻结在帧初 Θ̂⁻**（`x_propagated.theta`）。解耦先验 P̃⁻ 在内迭代中固定不变。
2. **加入 Θ 规范图 Jacobian**：T_j：δφ_W += (J_l(α̂_j)−J_l(α̂⁻))E_xy·δΘ（body 系下左乘 R_jᵀ）。它的作用位置有三处：
   - Joseph 所用的 P：P_sym=T_j·P·T_jᵀ；
   - 累计增量：dx_new=T_j·dx；
   - 增益：S̃_j=T_j·S̃(P̃⁻, T_jᵀM_jT_j)·T_jᵀ，即先把 M 拉回、求解，再把 S 推回。原有的 4×4+16×16 LDLT 解算器逐字复用。
3. **收敛后**用同一个 T 把 P⁺ 沿最后一步 ΔΘ 携带到 Θ̂⁺。
4. **诊断追踪**：只保留一段由环境变量 `IEV2_TRACE=1` 打开的追踪，默认关闭，不影响估计。冒烟终版就是在追踪关闭的状态下运行的。另新增追踪脚本 `scripts/ie_v2/iev2_trace_bw1.sh`。
- **IEKF 原理**：先验和解耦只在 x⁻ 的规范图里定义一次，每次重线性化的 M_j 经图 Jacobian 拉回同一张图。这就是固定代价函数上的流形 Gauss-Newton，与 exp(−δφ) 的世界系恒等平移是同一口径。
- **不变量**：
  - H_jT_j 恒等于 gᵀ[I₃, −J_l(α̂⁻)E_xy]，所以对每次迭代都精确成立：(H_jT_j)·B(Θ̂⁻)=0，且 yaw 行 ∝ n_ψ(Θ̂⁻)；
  - T 不作用于 Π₀，P̃⁻ 也没有 Π₀ 行，所以 Π₀ 零增益、Π₀(P⁺−P⁻)Π₀=0 都精确成立；
  - 残差：T_j 只是一阶图 Jacobian，误差为 O(ΔΘ·Δε)，只作用在可观分量上，不再乘 P_B。

### 7.3 单测（`test_iev2_unit.py`，需先 source ROS 环境；`all_pass=true`）
- **原有各项全部重跑通过**：
  - 雅可比 ≤8.8e-10；
  - 跨轴增益 0.0、Π₀ 0.0；
  - Addendum B 各项不变（HL_B 2.9e-14、Π₀ 增益 0.0）；
  - B2、统一先验、静置判定、off-path 单测逐位一致。
- **`iekf_2iter_spec_err`**：参考实现已改为追加 C 的规格，误差 1.85e-15。
- **新增 `addendum_c_iekf_oscillation_check`**：8 个合成场景（Θ̂⁻=0.1°/0.5°/2°/4°，σ_c=3°，10 次迭代）。
  - 修复前的参考实现有 3/8 个场景发散，最大放大 3644 倍；‖H B(Θ̂⁻)‖ 的相对值为 9.7e-3。
  - 修复后：‖H T B‖ 相对值为 1.1e-16；收缩比 ≤2.3e-4；第 10 步 2.4e-11°；|ΔΘ| ≤0.0015°；与手算参考的误差 2.7e-13；Π₀ 变化 0.0。

### 7.4 完整冒烟（`run_iev2_smoke.py` 终版，追踪关闭；新增 60 s 逐帧 Θ 跳变指标）

| 检查项 | 结果 | 数字 |
|---|---|---|
| Beltway1 | **不通过** | static_confirmed=true（T_stat=1.10 s）；597 帧；无 NaN；min P_eig 1.27e-10；有界 |
| Beltway1 Θ（k=1–10，°） | 第 5 帧 4.13°→1.87° | 0.0001、0.0203、0.119、0.624、1.869、1.904、1.877、1.843、0.721、0.295 |
| Beltway1 逐帧 Θ 跳变 | **超出 0.3°** | 向量跳变最大 1.90°（k=9），范数跳变最大 1.24° |
| Beltway1 终值 | — | Θ 0.061°；b_g=[46.6, 250.4, 1.0] °/h；\|w_E\| 5.65 °/h（最大 5.66） |
| PG1 温启动 | 通过 | 有界；\|w_E\| 终值 2.45 °/h（≤20）；b_g=[55.8, 198.4, 55.6] °/h |
| off-path | 通过 | 与同批 main1 逐位一致，597/597 行，sha 52876b2c… |
| C0_ie_warm | 通过 | — |
| ROS_FATAL | 5/5 通过 | — |

### 7.5 残余发现（原理层面，未修补，交主线裁决）
- **现象**：用追踪重跑 Beltway1 前 8 帧，内迭代已全部收敛（it≥0 的步长 ≤0.07°，‖H_jB_j‖ 相对值约 6e-17）。剩余的共模步全部出现在 it=−1：第 3 帧 0.11°，第 4 帧 0.64°，第 5 帧 1.52°。
- **成因**：这些步来自先验的共模–差模互协方差，而非 LiDAR 对 B 的直接增益。
  - 帧 1 的反对称 P_cd 为 3.08e-8，即 P_B·5.6e-6 rad，与 Ω_E·sinφ·0.1 s=5.5e-6 rad 吻合。来源是地球自转误差动力学 −ω_E×δφ_W：它使 R_W 的那一半共模绕竖直轴进动，而 Θ 不变。
  - 第 2–5 帧的回归系数 P_cd·P_dd⁻¹ 达 30–120，于是差模新息被放大成度级的共模步。
- **定性**：这是动力学层面的真实弱耦合，与投影实现无关；放大是因为点面信息过度自信（约 2e9）叠加 σ_c=3°。修补它会引入新机制，按停止规则不在本任务内处理。

## 8. IEV2-A5：误差状态 F 删除地球自转–姿态误差耦合 −[ω_E]×δφ_W（主机：9950x，未计算任何 GT 精度指标）

### 8.1 核实
- **F 中确有该项**：`ie_ikfom.hpp::df_dx_ie` 原第 178–179 行，`cov.block<3,3>(3,3) = -ie_hat(omega_e_b)`，即 body 系 −[R̂ᵀω_E]×，等价于世界系 −[ω_E]×δφ_W。predict_ie 中 F_x1 = Exp(−ω̂dt) + A·f_x·dt，P 与 Q 的传播共用这一 F；df_dw 中不含 ω_E。
- **合成复现**（`unit_tests/iev2_a5_earthrate_pcd_check.cpp`；静止，φ=49.24°，ie_build_init_P，σ_c=3°，只做 0.1 s predict）：
  - 保留该项：P_cd 反对称 1.51e-8，与 P_cc·Ω_E sinφ·T/2 精确对应；回归非对角 9.9e-3。
  - 删除该项：P_cd 反对称 −1.6e-22，回归非对角 2e-13。
- **真实数据追踪**（`smoke/trace_a5`，Beltway1 12 帧，`scripts/ie_v2/iev2_trace_bw1_a5.sh`，对照 A4 的 `trace_addc`）：
  - 帧 1 P_cd 反对称：3.08e-8 → 6.1e-19。
  - 第 2–9 帧回归 P_cd·P_dd⁻¹ 非对角项：30–120 → ≤0.72。对角项为 −2 至 −11，属对称部分，不产生竖直轴旋转。
  - it=−1 共模步：第 3–5 帧由 0.10°/0.64°/1.52° 降到 ≤0.025°；前 9 帧 Θ 由最大 1.90° 降到 ≤0.02°。
  - 结论：A4 记录的第 3–8 帧残余跳变确实源于该项。

### 8.2 修改（零参数）
- 删除上述 rot-rot 块，代码中注明"有意省略"（备份 `unit_tests/ie_ikfom.hpp.pre_a5.bak`）。
- 保留不动：名义运动学 get_f_ie 照旧扣除 R̂ᵀω̂_E；w_E 雅可比 −R̂ᵀE_xy；B2 中扣除 ω_E 的做法。
- 量级：Ω_E·σ_c 在 3° 时为 0.79 °/h。雅可比块范数比 ‖[R̂ᵀω_E]×‖/‖[I₃, R̂ᵀE_xy]‖：物理取值约 4.6e-5；单测中 w_E 放大到 5e-4 rad/s，比值为 1.2e-4–4.0e-4。

### 8.3 单测（`test_iev2_unit.py`，先 source ROS；`all_pass=true`）
- **25 维 df_dx 有限差分参考**：从参考中扣除有意省略的 −[R̂ᵀω_E]×，离散 F_x 参考同样扣除 A·(−[R̂ᵀω_E]×)·dt。
  - 新增 `a5_omitted_rotrot_ana_max`，要求严格为 0，实测 0.0，已纳入 jac_pass。
  - `df_dx_rot_wE_abs_err` 改为被省略块自身的有限差分核对，2.5e-11。
  - 其余：df_dx 1.6e-10，F_x 2.2e-10，w_E 块 2.3e-11。
- 原有各项全部重跑通过：追加 B/C、B2、静置判定、单元级 off-path 逐位一致。旧版测试备份为 `test_iev2_unit.py.pre_a5.bak`。

### 8.4 完整冒烟（`run_iev2_smoke.py`；共 3 次，IE 路径三次运行的 Θ/w_E 数字完全相同；汇总存为 `smoke_summary_a5_run{1_concurrent_trace,2,3}.json`）
- PG1 门限新增"逐帧 Θ 跳变 ≤0.3°"，旧版备份为 `run_iev2_smoke.py.pre_a5.bak`。第 1 次运行时追踪与冒烟并发，off-path 结果不计。

| 检查项 | 结果 | 数字 |
|---|---|---|
| Beltway1 | **不通过（只差跳变一项）** | static_confirmed=true；597 帧；无 NaN；有界；min P_eig 1.18e-10 |
| Beltway1 Θ（k=1–10，°） | 第 3–8 帧已平 | 0.0、0.0、0.005、0.016、0.016、0.013、0.014、0.013、**0.348**、0.270 |
| Beltway1 逐帧跳变 | 最大 0.361°（k=9）> 0.3° | 除 k=9 外最大 0.158°；终值 Θ 0.056°，\|w_E\| 5.41 °/h |
| PG1 温启动 | 有界、\|w_E\| 终值 2.54 °/h ≤20 通过；**跳变不通过** | 跳变 2.11°（k=9）、0.85°（k=41）、0.56°（k=40）、0.50°（k=10） |
| off-path | run3 通过 | run3：与同批 main1 逐位一致 597/597，sha 9f371171…；run1/run2 不一致（见 8.5） |
| C0_ie_warm | 通过 | — |
| ROS_FATAL | 5/5 通过 | — |

### 8.5 残余跳变另有成因（证据；按停止规则不修补）
- **k=9 跳变出现在 B2 重力观测的首帧**：ie_diag 中 `ready` 在 Beltway1 和 PG1 都恰好于 index 8 由 0 变 1，gate 为 1.000。
  - 首帧 B2 新息折合倾角：Beltway1 0.386°，Θ 跳 0.361°；PG1 2.263°，Θ 跳 2.11°。新息后验残差分别降到 0.03°/0.16°。
  - 这是 σ_c=3° 共模先验第一次获得重力信息，被一次性校正，与 −[ω_E]×δφ_W 无关。
  - 跳变量等于初始 R_W 的倾角误差：PG1 温启动在运动中初始化，误差约 2.3°；Beltway1 静止初始化后仍有约 0.39°。
- **PG1 k=40–41（0.56°/0.85°）**：v_z 为 −0.76 至 −0.85 m/s（车库坡道）；B2 gate 由 0.997 降到 0.278，新息约 1°；Θ 由 1.55° 回落到 0.17°。属动态与坡道下重力信息带来的修正。
- **定性**：剩余跳变都是观测信息驱动的合法共模修正，不是动力学耦合伪影。"逐帧 ≤0.3°"能否通过，取决于初始倾角误差和 σ_c 的设计，需要主线裁决：例如把 B2 首帧排除在跳变门限之外，或改进初始对准。
- **off-path**：本次只改了 `df_dx_ie`，off-path（IE 关闭）不调用它。但冒烟中 main 二进制自身不可复现。
  - run2：main1≠main2，exact_prefix 529。iev2 off-path 的 sha 9f37… 与 run1 的 main1 完全相同，run2 的 main1 52876b2c 与 run1 的 main_rep2、A4 结果相同。
  - 结论：off-path 的输出落在 main 的可复现输出集合内，但当次"iev2==main1"的严格判定在 run1/run2 中未满足。run3（无并发）：iev2 与 main1 597/597 逐位一致（sha 9f371171…），但同批 main_rep2（57be5c56…）与 main1 也只在前 200 行一致。
  - 单元级 off-path 逐位一致（test_offpath）通过。
