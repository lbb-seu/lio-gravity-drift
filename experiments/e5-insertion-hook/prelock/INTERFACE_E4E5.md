# E4 / E5 接口约定（Claude，2026-12-06；经 Carbon 审阅修订，与判据一并锁定）

目的：E4（离线观测器）与 E5（FAST-LIO2 入图钩子）并行开发。两边只通过本文件约定的**倾角误差消息**耦合。E5 先用"真值神谕"顶替观测器；E4 通过后直接替换消息来源，不改 E5 代码。

## 1. 坐标与符号

- 坐标系：
  - 地图系 `M`：LIO 的世界系；
  - LiDAR 系 `L`；
  - IMU 系 `I`（`states.csv` 中的位姿是 `I → M`）。
  - Odyssey 的 `m300` 已预变换到 Ouster 原点（`docs/design/interfaces.md`），故 `I ≈ L`。实现时仍按通用形式经 `extrinsic_T/R` 换算，不得假设二者相同。
- 真实"上"方向在地图系的表达：`u^M_k ∈ S²`（与重力反向）。地图水平 ⇔ `u^M = e_z`。
- **倾角误差**（地图系，小角）：`θ_k = (u^M_y, −u^M_x) ∈ ℝ²`（rad），即令 `Exp([θ;0]×) u^M ≈ e_z` 的绕地图 x、y 轴的小旋转。
- **入图修正**：入图点 `p_M = p̂_ML + Exp([δ_k;0]×) R̂_ML p_L`，即绕当前 LiDAR 原点、零偏航的小旋转。只作用于写入地图的点，不改 LIO 状态，也不改配准。
- `δ_k = K_k θ̂_k`，`K_k = Σ_geo,k (P_Θ,k + Σ_geo,k)⁻¹`（2×2），`Σ_geo,k = η_k (Δs_k / R_eff,k)(σ_lidar / R_eff,k)² I₂`（rad²）。
  - `η_k`：上一帧实际入图点数 / `feats_down_size`，即 `(added_ds + added_nods) / feats_down_size`；首帧取 1。
  - `Δs_k = ‖p̂_k − p̂_{k−1}‖`（m）。
  - `R_eff,k = max(本帧下采样点水平距离中位数, 2.0 m)`。
  - `σ_lidar = sqrt(LASER_POINT_COV) = 0.0316 m`，取 FAST-LIO2 现有常数，不另调。
  - 静止（`Δs = 0`）或无有效消息时，`δ = 0`。
  - **信赖域**（保向截断）：`δ_k ← δ_k · min(1, κ_max Δs_k / ‖δ_k‖)`，`κ_max = 8σ_lidar / R_eff,k²`（rad/m）。可由配置关闭，仅供诊断配置使用，见 E5 判据。

## 2. 倾角误差消息（唯一耦合点）

ROS 话题 `/gauge/tilt_err`；同时支持离线 CSV `tilt_err.csv`，字段相同。

| 字段 | 含义 |
| --- | --- |
| `stamp` | **因果**时间戳：生成该估计所用的最后一帧 LiDAR 的 `lidar_end_time`；禁止回填到窗口中点 |
| `theta_x, theta_y` | `θ̂`（rad，地图系） |
| `P_xx, P_xy, P_yy` | `P_Θ`（rad²） |
| `valid` | 0/1；为 0 时钩子令 `δ = 0` |
| `source` | `oracle_gt` / `observer_e4` / `zero` |

- 钩子取 `stamp ≤ 当前帧` 的最新一条消息，不做外推。消息时滞如实记录在 `insert_log.csv` 中（逐帧记录 `δ`、`K`、`η`、`Δs`、`R_eff`、是否被信赖域截断、时滞）。
- **真值外参修正 `ΔR_cal`**：Odyssey 真值姿态系与 Ouster 之间存在 `0.30–0.40°` 的刚性俯仰残差（`experiments/gt-pitch-offset/`），在机体系中随航向旋转，不能靠减常值去除。
  - `ΔR_cal` 取 E2 已用的手眼标定 X（Beltway1 全段）。
  - 执行方须在任何 E4/E5 运行前，把 `ΔR_cal` 的数值与来源文件**以追加方式**写入 `PRELOCK.sha256` 旁的 `CAL_APPEND.md` 并加锁。
- 消息生产者：
  - `oracle_gt`（**仅诊断**）：`u^M_k = R̂_ML,k ΔR_cal R_gt,kᵀ e_z`，取绝对值，不减初值；`P_Θ = (0.01°)² I₂`。
  - `observer_e4`（E5-B）：E4 观测器的在线包装，核心与离线版相同。**不做**修正量前馈扣除：钩子的修正只作用于新点，按整图旋转扣除会高估 15–87 倍并形成代数环。稳定性由 T4 小增益条件保证，并由 E5-6 检验。
  - `zero`：钩子已编译但 `δ ≡ 0`，作等价性对照。

## 3. 观测器核心（E4 实现，E5-B 复用）

- 实现为纯 Python 核心模块 `scripts/gauge/observer_core.py`。
  - 输入：原始 IMU 序列、LIO 每帧 `I → M` 位姿序列。
  - 输出：逐帧 `θ̂, P_Θ, b̂_eff,⊥`。
  - 离线（读 `states.csv`）与在线（ROS 节点包装）共用同一核心，禁止写两份实现。
- 固定设计（锁定，不调）：
  - **窗口**：`T_w = 3.0 s`，不重叠，以窗口中点为时间原点，用窗口内全部帧拟合消去速度；输出时间戳按第 2 节取因果时刻。
  - **状态**：倾角在 `S²` 流形上跟踪（以 `u^M` 表示，`θ` 只是它的局部坐标），另含 `b_eff,⊥ ∈ ℝ²`。
  - **初值**：`P_Θ(0) = (0.5°)² I₂`，`P_b(0) = (0.2 m/s²)² I₂`。
  - **Θ 过程噪声**：`Q_Θ = D_θ Δs`，取序列无关的工程先验 `D_θ = 1.0×10⁻² deg²/m`，即每 100 m 预算 1°。**不用**开发集真值标定，以免与 E4-3 构成循环。
  - **b 过程噪声**：按时间，连续时间 `q_b = 1×10⁻⁴ (m/s²)²/s`，取配置 `b_acc_cov` 的数值。
  - **观测协方差**：由窗口拟合残差自洽给出，不得手调缩放。
  - **IMU**：用 `m300`，与 LIO 同源。
- 敏感性分析（只报告，不据此改设计）：`D_θ × {0.1, 10}`；`T_w ∈ {2.5, 3.5} s`。

## 4. 代码位置与隔离

- **E5**：
  - 代码在工作树 `/project/wt_e5`（分支 `e5-insertion-hook`，基于 main `9eb0dcd`），只改 `algorithms/vag-fast-lio2/FAST_LIO/`，新增 `scripts/e5/` 与 `configs/e5/`；
  - 构建在 `/project/ws_e5`，其中 `src/FAST_LIO → /project/wt_e5/algorithms/vag-fast-lio2/FAST_LIO`；
  - 钩子默认关闭（`gauge/enable: false`），关闭时代码路径与原版一致。
- **E4**：代码在 main 工作区的 `scripts/gauge/`、`scripts/e4/`。E5-B 通过绝对路径导入 main 中的 `observer_core.py`，不复制。
- **输出**：`/project/outputs/e4/`、`/project/outputs/e5/`，用绝对路径。
- **判据与报告**：放在 `experiments/e4-gauge-observer/`、`experiments/e5-insertion-hook/`，只在 main 上维护。
- **执行顺序门禁**：E4-0、E5-0 通过并记录结果文件哈希之前，严禁运行后续编号。
