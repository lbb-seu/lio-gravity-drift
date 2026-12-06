# PRELOCK VS-1：VAG 稳定化（开发集，零代码改动）

锁定人：Claude（2026-12-06）。锁定后只能追加，不得修改。

## 目的
把 VAG 的默认互补系数从 α = 0.15 降到 α = 0.05，给出有稳定裕度的定版参数。参数名为 `vag/gyro_comp_alpha`。

**依据（E1-v2）**：在 Beltway1、λ = 0.5、W = 5 的条件下：
- α = 0.35 时失控，倾角漂移达 16.35°；
- α = 0.05 时倾角漂移 0.38°；
- 现行 α = 0.15 的稳定裕度只有约 2.3 倍，HT2 已失控。

不改代码，使用 ws_e1 的冻结二进制。

## 矩阵（实时回放，经 slot.sh 调度，P ≤ 4；序列只用 Beltway1、ParkingGarage1）
| 名称 | 序列 | 配置 | 次数 |
| --- | --- | --- | --- |
| C0 | Beltway1 | `configs/step1/C0_base.yaml` | 3 |
| V15 | Beltway1 | `configs/step1/L050.yaml`（α = 0.15，现行） | 3 |
| V05 | Beltway1 | 同 L050，但 α = 0.05 | 3 |
| V05_PG | ParkingGarage1 | 同 L050，但 α = 0.05 | 3 |
| C0_PG | ParkingGarage1 | C0_base | 3 |
| X_W3 | Beltway1 | V05 + `vel_window = 3`（E1 中 α = 0.15 时失控 7.45°） | 3 |
| X_PG_W3 | ParkingGarage1 | V05 + `vel_window = 3`（E1-v2 中 PG_W3 失控） | 3 |
| X_A10 / X_A20 / X_A25 | Beltway1 | λ = 0.5，α ∈ {0.10, 0.20, 0.25}，用于定位 α_crit | 各 1 |

- **运行资格门**：单次运行须满足 eff_rate ≥ 1.45x、coverage ≥ 99.5%、all_finite，且无 loop back 告警。未通过的运行标记作废并重跑，不计入 P1–P3 判定。

## 度量
- **评测口径**：
  - 4-DoF Z/XY RMSE 由 `eval_odyssey.py` 计算（`--gt-cal odyssey`），100 m RPE 按 `official_metrics_ref.py`（`--gt-cal odyssey`）计算；
  - tilt_drift_max 取全程 |tilt_drift| 的最大值。
- **稳定性代理指标**（与 M-lite 判定脚本口径一致）：
  - 横滚、俯仰 drot（states.csv 第 107、108 列；Welch 法，Hann 窗，256 点，50% 重叠，10 Hz）在 1.5–3.0 Hz 的功率占比；
  - 每帧三轴姿态更新角范数 ‖Δrot‖（口径与 outputs/mlite/baselines.json 一致）的均值与最大值；
  - 只统计 v_gt ≥ 0.5 m/s 的运动段。
- **失控定义**：Beltway1 上 tilt_drift_max > 5°。PG1 剔除起步锁偏的瞬态后（取 t ≥ 10 s 且 v_gt ≥ 0.5 m/s），以 max‖Δrot‖ > 1.0° 判失控。

## 判据（Beltway1；P1、P2 取 3 次均值，标注"全部"的项须 3/3 通过）
- **P1 精度**：
  - V05 的 4-DoF Z ≤ 1.30 m；
  - 100 m RPE ≤ 1.05 × C0 均值；
  - 4-DoF XY ≤ 1.10 × C0 均值。
- **P2 稳定代理**：
  - V05 的横滚、俯仰 1.5–3.0 Hz 功率占比均 ≤ 45%，且同批 V15 的俯仰占比 > 55%（灵敏度阳性对照）；
  - ‖Δrot‖ 均值 ≤ 0.035°；
  - tilt_drift_max ≤ 1.0°（全部）。
- **P3 压力**：
  - X_W3 在 Beltway1 上 3/3 不失控；
  - X_PG_W3 在 PG1 上 3/3 不失控；
  - 同批 V15（3/3）与 X_A10 均不失控，从而实证 α_crit > 0.15，裕度 α_crit / 0.05 > 3。X_A20 / X_A25 定位 α_crit 只报告，不作为门。
- **P4 PG1（只报告，不判）**：V05_PG 相对 C0_PG 的 100 m RPE、4-DoF Z、首段 0–100 m 误差。已知动态起步锁错 g_init 的问题，只记录。

## 结论规则
- **P1–P3 全过**：α = 0.05 定为 VAG-final，进入基线对比与冻结阶段。
- **任一项不过**：不当场调参。写明是哪一项未通过，然后回到 Claude 处决定下一候选，例如杠杆臂补偿。


## 修订记录
- 锁定前按 Carbon 审阅（vsr_c_out.txt）采纳 5 条：频带改为 1.5–3.0 Hz 并加阳性对照；PG1 失控定义改用 t ≥ 10 s 后 max‖Δrot‖ > 1.0°；RPE 口径固定、容差 1.05；压力项各跑 3 次；增设运行资格门。
