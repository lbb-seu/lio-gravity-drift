# PRELOCK_IE3：IE 第 3 轮（修实现缺陷 + 输出平滑）

状态：锁定后只可追加（v2 版已吸收 Carbon 审阅 6 条，全部采纳）。除本文明确改动的地方外，一律沿用 `PRELOCK_IE2.md`（sha fd9d7be4…）与 IE-2 的实现（ws_ie sha f96a1c6c…）。

## 背景
IE-2 判定 FAIL，唯一未通过项是 G4_RPE_t5：PG1 在 t ≥ 5 s 的 100 m RPE 为 C0 的 1.198 倍，门限 1.15 倍（`outputs/ie2/verdict_summary.md`）。

诊断来源：`outputs/ie3d/REPORT.md` 与 `outputs/ie2c/REPORT.md`。查明的问题：
- **4 个实现缺陷**：B1 至 B4，见下文；
- **输出整流**：输出位置按 p_W,k = p_W,k−1 + R(Θ_k)·Δt_M,k 逐帧累加。Θ 的 ±0.06° 小抖动在螺旋坡道上被整流成每段 ±0.11 m 的高度弯曲。

## 改动一：修复实现缺陷（不改任何参数；ie/enable=false 时与 main 逐位一致）
已按 Carbon 审阅 `CARBON_REVIEW_IE3.md` 第 1–4 条修订，以下文字取自审阅意见。

- **B1：重调平时的协方差注入。**
  - 现状：`ie_ikfom.hpp` 的秩-2 注入中，`B_rot` 与 `B_vel` 直接乘 `E_xy`，漏乘左雅可比映射 `L_Θ = R(Θ)·J_Θ(Θ)`。
  - 修复：`no_theta = false` 时令 `L_Θ = R(Θ_new)·J_Θ(Θ_new)`，取 `B_rot = R_newᵀ·L_Θ`、`B_vel = −⌊v_new⌋_×·L_Θ`、`B_Θ = I₂`（其余块为 0），使地图点 `p_m = t_M + R(Θ)ᵀR p_I` 与地图速度 `\dot t_M = R(Θ)ᵀ v` 同时对共模扰动一阶不变。
  - 单测：`no_theta = false` 注入后，任意非退化点面下 `‖h_x·B‖_∞ < 1e-9` 且 `‖(df_dx_ie·B)_pos‖_∞ < 1e-9`。

- **B2：重力观测中的中点姿态与陀螺前传对齐。**
  - 现状：`ie_gravity_obs.hpp` 中 `v_b` 与 `init_meas_sum_` 用帧末 `R_map_body` 替代帧中点姿态；`dR_fwd` 缺 `mid` 帧后半帧旋转，且 `prepareScan` 未衔接帧边界 `last_imu_` 与 `t_end`（每帧少积约 4 ms）。
  - 修复：`pushPosterior` 用 `R_mid = R_prev·Exp(½·log(R_prevᵀR_end))` 计算 `v_b = R_midᵀ·(Δt_M/dt)` 并存入 `ScanRecord`，`init_meas_sum_` 改用 `buf_[mid].R_mid * g_raw_mid`；`prepareScan` 缓存上一帧末尾 IMU 完整积分 `[t_prev_end, t_end]` 并在中点 `t_mid = ½(t_prev_end + t_end)` 处切分保存后半帧旋转 `dR_tail_half`，前传改为左乘 `dR_fwd = buf_[mid].dR_tail_half * buf_[mid+1].dR_gyro * … * pending_.dR_gyro`。
  - 单测：在常值偏航角速度 25°/s、匀速 5 m/s、坡度 6% 的解析螺旋轨迹上，验证 `a_dyn` 纵向偏差与最终观测 `z_k − R_endᵀ(−g_w)` 各轴偏差均 `< 0.1 mg`。

- **B3：`b_a` 冻结期的 Schmidt-Kalman（Consider）协方差与重调平互协方差。**
  - `t = 0` 即初始化 `x.ba = 0`、`P_ba = σ²_{ba,0}·I₃`。
  - 冻结期 `t < ba_freeze_T`：令 `Q_ba = 0`（动态起步 `theta_frozen` 期间同时令 `df_dx_ie` 中 `vel` 对 `ba` 块为 0 以防未调平倾角串入），重力观测**保留真实雅可比 `H_ba = W_g·H_{ba,k}`（不置 0）**；在 `update_iterated_dyn_share_ie` 每次内迭代收敛判据前将增量 `dx` 的 `ba` 分量置 0（保证 `x.ba ≡ 0`），并在末尾 `P = (I − K·H)·P_pre` 后仅恢复 `3×3` 对角块 `P.block<3,3>(18,18) = P_pre.block<3,3>(18,18)`（与 Joseph 型 Schmidt-Kalman 协方差严格恒等且保正定）。
  - 动态起步重调平（`t = T_init`）：随 `init_meas_sum_` 同步累积 `M̄_ba = (Σ g_k·R_mid,k·H_ba,mid,k) / max(Σ g_k, 1)`，记 `J_{δ,ba} = (1/g)·E_xyᵀ·⌊e_z⌋_×·M̄_ba`，将 `σ²_init` 拆为 `σ²_init,noba = W·σ²_vsm/max(Σg_k,1) + (σ_bg,0·(T_init−1)/2)²` 与 `b_a` 映射项：`P ← F_δ·P·F_δᵀ + B·(σ²_init,noba·I₂)·Bᵀ + (B·J_{δ,ba})·P_ba·(B·J_{δ,ba})ᵀ`，并写入互协方差 `P_{·,ba} ← F_δ·P_{·,ba} + B·J_{δ,ba}·P_ba`（对称赋给 `P_{ba,·}`）。
  - `t ≥ ba_freeze_T` 解冻时无需改写 `P`，直接放开 `Q_ba` 与 `dx_ba` 更新。
  - 单测：静止状态（`σ_ba,0 = 5.196 mg`）经 `[1, 5) s` 40 次重力更新后，`x.ba == 0`、`σ_rot ≥ σ_ba,0/g`、`corr(rot, ba)` 与解析值误差 `< 0.02`，且 `[5, 10] s` 解冻静止期间 `σ_ba` 不发生虚假坍缩。

- **B4：静止判定与首秒冻结统一。**
  - 删除 `ie_imu_processing.hpp` 中基于首 0.1 s 的独立静止判定。
  - `t < 1 s`（分类完成前）：`b_g ≡ 0` 不更新（`Q_bg = 0`、`df_dx_ie` 中 `rot` 对 `bg` 块置 0、`dx_bg = 0`、`P_bg = 1e-10·I₃` 保可逆），且无论静/动态统一冻结 `Θ ≡ 0`（`Q_Θ = 0`、`h_x` 中 `Θ` 列为 0、`dx_Θ = 0`、`P_Θ = 1e-10·I₂`）。
  - 将 `elapsed ≥ 1.0 s` 分类检查移至 `prepareScan` 中 `buf_.size() < W` 提前返回之前，且不受 `init_relevel` 开关门控（判据沿用 IE-2 `[0, 1] s` LiDAR 位移、最大速度与陀螺均值）：判为静止则令 `b_g = mean_gyr([0,1]s)`、`P_bg = σ²_{bg,static}·I₃`（清零 `bg` 互协方差），并解冻 `Θ`（若 `!no_theta` 赋 `P_Θ = σ²_{Θ,0}·I₂`）；判为动态则令 `b_g = 0`、`P_bg = σ²_{bg,dyn}·I₃`（`σ_{bg,dyn} = 300 °/h`），若 `init_relevel = true` 继续冻结 `Θ ≡ 0` 至 `t = T_init`（若 `init_relevel = false` 则解冻 `Θ`）。

## 改动二：输出平滑（`ie/output_smooth_L` = 50 m，事先固定，不做扫描；属于第 3 轮新增的输出层方法改动，不是缺陷修复）
- 滤波器内部状态与更新一律不变；只改输出。R_W,k = R_k。
- 输出用的 `Θ_out` 按里程做零阶保持一阶低通：`Θ_out,k = Θ_out,k−1 + α_k·(Θ_k − Θ_out,k−1)`，其中 `α_k = 1 − exp(−Δs_k / L) ∈ [0, 1)`，`Δs_k = ‖Δt_M,k‖`，`L = 50 m`（`no_theta = true` 时恒有 `Θ_out,k ≡ 0`）。
- 初值与重调平复位：首帧令 `Θ_out,0 = Θ_0`；动态起步在 `t = T_init` 触发 `init_relevel` 的当帧（完成该帧滤波更新后、积分 `p_W,k` 前），直接将 `Θ_out,k` 复位为 `Θ_k`（不对 `[0, T_init)` 冻结 `0` 到重调平角的初始化阶跃做低通滞后）。
- 双轨迹同步输出（`ie/enable = true` 时）：同一次运行并行积分 `p_W`（用 `Θ_out,k`）与 `p_W,raw`（用 `Θ_k`），分别发布 `/Odometry` 与 `/Odometry_raw` 经同一 TUM 录制器写出 `trajectory.tum` 与 `trajectory_raw.tum`（保证时间戳与浮点格式完全一致；`C0_main`、`C0_ie`、`VF` 无 `Θ` 平滑，仅产出单一 `trajectory.tum` 作为统一基线）。
- 分层双判定（避免事后加机制掩盖原口径结论）：同时给出两项明确判定结论——(1) **原口径修缺陷判定**（以 `IE3` 的 `trajectory_raw.tum` 对全套 P0/G1/G2/G4 门限判定，零新增机制/参数）；(2) **IE-3 输出平滑扩展判定**（以 `IE3` 的 `trajectory.tum` 判定，明确标记 `output_smooth_L = 50 m` 为第 3 轮新增输出层方法改动）。若 (1) 通过，则确认原 IE 方法成立；若 (1) 未过而 (2) 通过，结论须记为‘IE-2 原输出律不成立，仅经 IE-3 输出平滑扩展后成立（同步报告 Beltway1-M/E 的全局 Z 滞后增量）’。

## 判据门限：与 IE-2 完全相同，任一不过即对应判定 FAIL
- P0：
  - 单测：原有单测全部重跑，加上 B1–B4 的新单测；
  - 同批 C0_ie 与 C0_main：Z ≤ 3%，XY ≤ 8%。
- G1、G2、G4 的门限与口径不变。按上面的分层双判定，分别对 trajectory_raw.tum 与 trajectory.tum 各判一次。
- 若 (2) 通过而 (1) 未过，需同时报告 Beltway1-M 与 E 的全局 Z 相对 (1) 的增量。
- PG1 真值质量：另报一份以纯 RLG 姿态为参考的 NEES 与 RPE，只报告，不作为判定。
- 另报 IE3 与 IE-2 的差。

## 矩阵：与 IE-2 相同，共 87 次，同批交错，SLOT_MAX = 4，1.5x
- IE3、IE3_noTheta 使用新二进制。
- C0_main、C0_ie、VF 同批重跑。
- E 场景使用相同的 15 个种子。

---
## 追加（2026-12-07）：作废
本预锁在实现完成前作废，未产生任何运行结果，由 PRELOCK_IE3S.md 取代。
- 原因：用户评审认为起步特例的修补层层叠加，属于打补丁，改为简化设计。
- 未完成的实现已存档：。
- 更正上一行：未完成的实现已存档至 outputs/ie3/_abandoned_complex_partial.diff 与 outputs/ie3/_abandoned_*.hpp。
