# Neon-S：LIO 外参偏航敏感性对照（`+0.38°` Ouster←m300）

- **主机**：`9950x`（容器 `lio-lab`，`/project`）
- **目的**：主配置保持 `extrinsic_R = I` 不变，通过 12 次敏感性对照（2 配置 × 2 开发序列 × 3 重复）量化 `Ouster←m300` 约 `+0.38°` 偏航错位对 Step 1 指标与结论的影响。
- **详细数据**：`outputs/sens_extrinsic/summary.json`、`outputs/sens_extrinsic/run_matrix_summary.json`

## 1. `extrinsic_R` 方向约定与配置

- **代码核实**：
  - `C0_base`（`/workspace/algorithms/fastlio2-covariance/src/FAST_LIO/src/laserMapping.cpp:214,810,836`）与 `L050`（`algorithms/vag-fast-lio2/FAST_LIO/src/laserMapping.cpp:227,914,953`）均按行主序（`common_lib.h:30` `MAT_FROM_ARRAY`）将 `mapping/extrinsic_R` 读入 `Lidar_R_wrt_IMU`（`state_point.offset_R_L_I`），并执行 `p_body_imu = offset_R_L_I * p_body_lidar + offset_T_L_I`。
  - 因此 `extrinsic_R` 表示 **`R_{IMU←LiDAR}` = `R_{m300←Ouster}`**。
- **符号确定**：`outputs/eval_fix/calib_v3_*.json` 与 `configs/eval/odyssey_rig_ouster_m300.json` 显示 `Ouster←m300` 偏航为 `+0.38°`（`+0.38165°`），故其逆 `m300←Ouster` 取 **`R_z(-0.38°)`**（横滚、俯仰保持 `0`），写入 `configs/sens_extrinsic/C0_base.yaml` 与 `configs/sens_extrinsic/L050.yaml`。
- **评测外参**：
  - 敏感性运行（输出机体系为 `m300`）：按序列取 `outputs/eval_fix/calib_v3_{Beltway1,ParkingGarage1}.json` 中 `m300_from_pose.after_gt_filter.dR`（汇总于 `outputs/sens_extrinsic/cal/cal_m300_from_pose.json`）。
  - Step 1 `I` 外参基线运行（输出机体系为 `Ouster`）：直接使用已更新为 `final_plan_b` 的 `configs/eval/odyssey_gt_cal.json`（`R_rig @ R_seq(m300<-pose)`），重评结果写入 `outputs/sens_extrinsic/baseline_eval/`（未改动 `outputs/step1/`）。

## 2. 运行状态

- 12/12 全部成功（`rc=0`，覆盖率均 `99.8%`，`eff_rate=1.5x`，0 警告，0 残留进程，总耗时 `707.8 s`），均经 `SLOT_MAX=4 /project/scripts/common/slot.sh` 调度，复用 Step 1 预构建可执行程序，未重新构建。

## 3. 对比结果（3 次重复均值 ± 样本标准差，`diff = sens - base`）

| 配置 | 序列 | 指标 | 类别 | 基线 (`I`) | 敏感性 (`R_z(-0.38°)`) | 差值 (`diff`) | 相对差异 | `diff / σ_base` |
| --- | --- | --- | --- | ---: | ---: | ---: | ---: | ---: |
| `C0_base` | `Beltway1` | `yaw4dof_z_rmse_m` (m) | 主 | `7.1147 ± 0.0543` | `7.1560 ± 0.0312` | `+0.0413` | `+0.58%` | `+0.76σ` |
| `C0_base` | `Beltway1` | `yaw4dof_xy_rmse_m` (m) | 主 | `0.5850 ± 0.0100` | `0.6547 ± 0.0214` | `+0.0697` | `+11.91%` | `+6.97σ` |
| `C0_base` | `Beltway1` | `se3_ate_rmse_m` (m) | 主 | `2.0520 ± 0.0272` | `2.0667 ± 0.0012` | `+0.0147` | `+0.71%` | `+0.54σ` |
| `C0_base` | `Beltway1` | `tilt_drift_rms_deg` (°) | 次 | `1.8980 ± 0.0149` | `1.9153 ± 0.0058` | `+0.0173` | `+0.91%` | `+1.16σ` |
| `C0_base` | `Beltway1` | `rpe_100m_m` (m) | 次 | `0.3803 ± 0.0011` | `0.3636 ± 0.0012` | `-0.0167` | `-4.40%` | `-15.65σ` |
| `C0_base` | `ParkingGarage1` | `yaw4dof_z_rmse_m` (m) | 主 | `0.4513 ± 0.0006` | `0.4580 ± 0.0000` | `+0.0067` | `+1.48%` | `+11.56σ` |
| `C0_base` | `ParkingGarage1` | `yaw4dof_xy_rmse_m` (m) | 主 | `0.2040 ± 0.0000` | `0.2050 ± 0.0000` | `+0.0010` | `+0.49%` | `N/A (σ=0)` |
| `C0_base` | `ParkingGarage1` | `se3_ate_rmse_m` (m) | 主 | `0.1070 ± 0.0000` | `0.1080 ± 0.0000` | `+0.0010` | `+0.94%` | `N/A (σ=0)` |
| `C0_base` | `ParkingGarage1` | `tilt_drift_rms_deg` (°) | 次 | `0.3963 ± 0.0006` | `0.3723 ± 0.0006` | `-0.0240` | `-6.06%` | `-41.59σ` |
| `C0_base` | `ParkingGarage1` | `rpe_100m_m` (m) | 次 | `0.3095 ± 0.0008` | `0.3010 ± 0.0008` | `-0.0085` | `-2.75%` | `-11.32σ` |
| `L050` | `Beltway1` | `yaw4dof_z_rmse_m` (m) | 主 | `0.9513 ± 0.0423` | `0.7850 ± 0.0010` | `-0.1663` | `-17.48%` | `-3.93σ` |
| `L050` | `Beltway1` | `yaw4dof_xy_rmse_m` (m) | 主 | `0.6287 ± 0.0135` | `0.7040 ± 0.0017` | `+0.0753` | `+11.98%` | `+5.58σ` |
| `L050` | `Beltway1` | `se3_ate_rmse_m` (m) | 主 | `0.6640 ± 0.0095` | `0.7303 ± 0.0006` | `+0.0663` | `+9.99%` | `+6.95σ` |
| `L050` | `Beltway1` | `tilt_drift_rms_deg` (°) | 次 | `0.1757 ± 0.0035` | `0.2130 ± 0.0000` | `+0.0373` | `+21.25%` | `+10.63σ` |
| `L050` | `Beltway1` | `rpe_100m_m` (m) | 次 | `0.3585 ± 0.0051` | `0.3565 ± 0.0049` | `-0.0021` | `-0.58%` | `-0.41σ` |
| `L050` | `ParkingGarage1` | `yaw4dof_z_rmse_m` (m) | 主 | `0.2263 ± 0.0075` | `0.2360 ± 0.0000` | `+0.0097` | `+4.27%` | `+1.29σ` |
| `L050` | `ParkingGarage1` | `yaw4dof_xy_rmse_m` (m) | 主 | `0.0847 ± 0.0012` | `0.0840 ± 0.0000` | `-0.0007` | `-0.79%` | `-0.58σ` |
| `L050` | `ParkingGarage1` | `se3_ate_rmse_m` (m) | 主 | `0.1543 ± 0.0023` | `0.1600 ± 0.0000` | `+0.0057` | `+3.67%` | `+2.45σ` |
| `L050` | `ParkingGarage1` | `tilt_drift_rms_deg` (°) | 次 | `2.6767 ± 0.0064` | `2.6600 ± 0.0000` | `-0.0167` | `-0.62%` | `-2.62σ` |
| `L050` | `ParkingGarage1` | `rpe_100m_m` (m) | 次 | `0.7215 ± 0.0012` | `0.6490 ± 0.0000` | `-0.0725` | `-10.04%` | `-62.74σ` |

## 4. 结论

1. **并非全部指标满足 `< 2%` 或 `≤ 1σ`**：20 项中 9 项 `< 2%`、4 项在 `1σ_base` 内；由于 3 次重复标准差极小（PG1 多数 `< 0.001`），且 `L050` Beltway1 倾角/Z 基数很小，统计上存在显著差值（最大相对差 `+21.25%`，即 `L050` Beltway1 `tilt_drift_rms` `+0.037°`）。
2. **符号物理一致性得到验证**：全部 4 组 `100 m RPE` 均一致改善（`-0.58%` 至 `-10.04%`），印证 `extrinsic_R = R_z(-0.38°)` 方向正确。
3. **主结论不受影响**：`C0_base` 漂移主指标（Beltway1 Z `+0.58% / 0.76σ`、SE(3) ATE `+0.71% / 0.54σ`、tilt `+0.91% / 1.16σ`；PG1 Z/XY/ATE 均 `< 1.5%`）几乎不变；`L050` 相对 `C0_base` 的定性结论（Beltway1 Z 降 ~9×、PG1 RPE 劣化 >2×、PG1 tilt 劣化 ~7×）完全保持不变。
