# PRELOCK VS-2：VAG 匹配核重力观测 + 动态起步重力初始化（开发集）

锁定人：Claude（2026-12-06）。锁定后只能追加，不得修改。

## 背景
- **VS-1**（α = 0.05，PRELOCK_VS.md）只有一项未通过：P2，Beltway1 俯仰 1.5–3.0 Hz 占比 56.9%，门限 ≤ 45%。其余各项全部通过，α_crit 落在 (0.20, 0.25]。
- **VS-M 离线检验通过**（`outputs/vsm/vsm_metrics.json`）。现行观测中，比力为单帧平均，速度斜率为 W 帧最小二乘，两者时间核不匹配。改用匹配核后，W = 5 时 1.5–3.0 Hz 误差功率降到 0.157（Beltway1）和 0.125（PG1），< 0.2 Hz 不变。
- **PG1 动态起步问题**：VS-1 中 V05_PG 的 100 m RPE 为 0.618 m，C0_PG 为 0.309 m；首段 0–100 m 为 1.256 m 对 0.256 m。原因是起步时车在动，重力参考 u_w_ref 由静止假设初始化而锁偏。

## 方法改动（wt_vs2 / ws_vs2；两个开关默认关闭，关闭时与原版逐位一致）
1. **`vag/matched_kernel: true`**：
   - 重力观测改为 g_raw = Σ_i c_i · (R_mid←i · f_b[i]) − a_dyn；
   - c_i 由窗口内各帧的 buf_[i].t_end 实时计算，公式与 `scripts/vsm/eval_matched_kernel.py` 的 `matched_kernel_weights` 完全相同（等间距 W = 5 时为 [0.1, 0.25, 0.3, 0.25, 0.1]）；
   - R_mid←i 把第 i 帧的 f_b 旋到 mid 机体系，链乘方向与该脚本的 `compute_observations` 相同；
   - 实现后须用同一组输入与离线脚本逐帧核验 g_raw，差 < 1e-9；
   - 其余（a_dyn、门控、互补滤波）不变。
2. **`vag/init_from_meas: true`**：
   - 取 t − t0 ∈ [1.0 s, 5.0 s] 内满窗帧的当前 g_raw，跳过前 1.0 s 的 IESKF 速度/零偏收敛瞬态。g_raw 随 matched_kernel 开关切换，以便 INIT_PG 消融。
   - 用中心帧的 buf_[mid].R_post 转到世界系，按 cur_gate_ 加权求和，再归一化为 u_w_ref。权重和 < 1e-3 时，回退到原静态初始化。
   - t − t0 < T_init 期间：VAG 不做姿态修正，也暂不锁定 IESKF 的 state.grav。
   - 满 T_init、定出 u_w_ref 时，同步把 state.grav 及 g_init 更新为 −g_mag · u_w_ref，再按 lock_gravity 锁定。
   - T_init = 5.0 s、跳过段 1.0 s 在锁定后不得调整。

## 矩阵（ws_vs2 二进制，SLOT_MAX = 4，回放 1.5x，与 VS-1 实际执行的速率相同，见 vs1_health.json 中 eff_rate = 1.5x；C0、C0_PG 复用 VS-1 同机同日结果）
| 名称 | 序列 | 设置（以 VS-1 的 V05 为母本，α = 0.05、λ = 0.5、W = 5） | 次数 |
| --- | --- | --- | --- |
| V2 | Beltway1 | matched_kernel + init_from_meas | 3 |
| V2_PG | ParkingGarage1 | 同上 | 3 |
| MK | Beltway1 | 只开 matched_kernel（消融） | 3 |
| MK_PG | ParkingGarage1 | 只开 matched_kernel（消融） | 1 |
| INIT_PG | ParkingGarage1 | 只开 init_from_meas（消融） | 1 |
| OFF | Beltway1 | 两开关都关，即新二进制回归检验，应与 VS-1 的 V05 一致 | 1 |
| X2_W3 / X2_PG_W3 | Beltway1 / PG1 | V2 + W = 3 | 各 3 |
| X2_A15 / X2_A25 | Beltway1 | V2，α ∈ {0.15, 0.25} | 各 1 |

## 度量与运行资格门
与 VS-1 的锁定执行口径（vs1_verdict_summary.md）一致：
- 1.5–3.0 Hz 占比固定用 Welch 法（256 点，Hann 窗，50% 重叠），只统计 v_gt ≥ 0.5 m/s 的运动段；
- Beltway1 失控定义为全程 tilt_drift_max > 5.0°；
- PG1 失控定义为 t ≥ 10 s 内 max‖Δrot‖ > 1.0°；
- 运行资格门不变。

## 判据
- **P0 回归**：OFF 与 VS-1 V05 均值相比，4-DoF Z、4-DoF XY 差均 ≤ 3%，tilt_drift_max 差 ≤ 0.05°，且俯仰 1.5–3.0 Hz 占比差 ≤ 3 个百分点（实测须 > 53%，兼作 P2 阳性对照）。不过则全部作废，先查实现。
- **P1 精度（V2，3 次均值）**：
  - 4-DoF Z ≤ 1.30 m；
  - 100 m RPE ≤ 1.05 × C0；
  - 4-DoF XY ≤ 1.10 × C0。
  - C0 取 VS-1 的 C0 三次均值，即 Z 7.115 m、RPE 0.3813 m、XY 0.5830 m 的同批值。
- **P2 稳定代理（V2）**：
  - 横滚、俯仰 1.5–3.0 Hz 占比均 ≤ 45%；
  - ‖Δrot‖ 均值 ≤ 0.035°；
  - tilt_drift_max ≤ 1.0°（3/3）。
- **P3 压力**：
  - X2_W3、X2_PG_W3 均 3/3 不失控；
  - X2_A15 不失控，从而裕度 ≥ 3 倍；
  - X2_A25 只报告。
- **P4 PG1（本次判定）**：
  - V2_PG 的 100 m RPE ≤ 1.15 × C0_PG（C0_PG 取 VS-1 均值）；
  - 首段 0–100 m 的 RPE ≤ 2 × C0_PG 首段；
  - 4-DoF Z ≤ C0_PG。
  - 倾角类指标在 PG1 上只报告。
- **消融（只报告）**：MK、MK_PG、INIT_PG 分别说明两个改动各自的贡献。

## 结论规则
- **P0–P4 全过**：V2 定为 VAG-final 候选，进入冻结前审阅。
- **任一项不过**：写明是哪一项，不当场调参，回到 Claude 处决定。

## 修订记录
- 锁定前按 Carbon 审阅（vs2r_c_out.txt）采纳 6 条：init 跳过前 1 s、用中心帧姿态、按门控加权、回写 state.grav；c_i 与旋转方向绑定离线脚本；度量口径写明；回放速率写明为 1.5x（与 VS-1 实际相同，Carbon 关于 1.0x 的前提不成立）；P0 增加 XY 与频谱阳性对照。
