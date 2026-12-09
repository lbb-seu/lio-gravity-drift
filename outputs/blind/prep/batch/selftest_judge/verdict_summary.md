# BLIND 逐序列判定报告（开发集自测）

- **主机**: 9950x（容器 `lio-lab`，`/project`）
- **预锁校验**: `verified` (`d9b0c9a2ffb78d70f0a701311890fb070be96d1e9e83da46d41a5661a43c9155`, match=True)
- **B组倾角门限口径**: `drot_t10`
- **总判定（零容忍：任一序列失败即 FAIL）**: **PASS** (2/2 序列通过)
- **未通过序列**: 无

## 1. 逐序列判定总表

| 序列 | 组 | 口径 | 外参资格 | 结果 | 未通过门 |
| --- | --- | --- | --- | --- | --- |
| Beltway1_M | A | A | PASS | **PASS** | 无 |
| ParkingGarage1 | B | B | PASS | **PASS** | 无 |

## 2. 逐序列逐项门限明细

| 序列 | 组 | 判据 | 实测值 | 阈值 | 结果 | 来源 |
| --- | --- | --- | --- | --- | --- | --- |
| Beltway1_M | A | Beltway1_M (A) IEV2 tilt_drift_max <= 1.0 deg | 0.3470 deg | <= 1.0000 deg | **PASS** | `Beltway1_M/IEV2/` |
| Beltway1_M | A | Beltway1_M (A) IEV2 100m RPE <= 1.05 x C0 | 0.3290 m (0.8783x) | <= 0.3933 m (1.05x) | **PASS** | `Beltway1_M/{IEV2,C0}/` |
| Beltway1_M | A | Beltway1_M (A) IEV2 XY <= 1.10 x C0 | 0.6100 m (0.9059x) | <= 0.7407 m (1.10x) | **PASS** | `Beltway1_M/{IEV2,C0}/` |
| Beltway1_M | A | Beltway1_M (A) IEV2 Z <= 1.00 x C0 | 0.3277 m (0.0447x) | <= 7.3310 m (1.00x) | **PASS** | `Beltway1_M/{IEV2,C0}/` |
| ParkingGarage1 | B | ParkingGarage1 (B) IEV2 max||Δrot||(t>=10s) <= 1.0 deg | 0.0176 deg | <= 1.0000 deg | **PASS** | `ParkingGarage1/IEV2/` |
| ParkingGarage1 | B | ParkingGarage1 (B, t>=5s) IEV2 100m RPE <= 1.15 x C0 | 0.2423 m (0.8172x) | <= 0.3410 m (1.15x) | **PASS** | `ParkingGarage1/{IEV2,C0}/` |
| ParkingGarage1 | B | ParkingGarage1 (B, t>=5s) IEV2 首段 0-100m RPE <= 2.00 x C0 | 0.1360 m (0.6430x) | <= 0.4230 m (2.00x) | **PASS** | `ParkingGarage1/{IEV2,C0}/` |
| ParkingGarage1 | B | ParkingGarage1 (B, t>=5s) IEV2 XY <= 1.10 x C0_warm | 0.0867 m (0.6563x) | <= 0.1453 m (1.10x) | **PASS** | `ParkingGarage1/{IEV2,C0_warm}/` |
| ParkingGarage1 | B | ParkingGarage1 (B, t>=5s) IEV2 Z <= 1.00 x C0 | 0.1187 m (0.4689x) | <= 0.2532 m (1.00x) | **PASS** | `ParkingGarage1/{IEV2,C0}/` |

## 3. 逐序列基准选择（B 组 / <2s 起步取 min(C0, C0_warm)）

| 序列 | 口径 | 指标 | C0 | C0_warm | 选用基准 | 来源 |
| --- | --- | --- | ---: | ---: | ---: | --- |
| Beltway1_M | A | yaw4dof_z_rmse_m | 7.3310 | — | 7.3310 | `C0` |
| Beltway1_M | A | yaw4dof_xy_rmse_m | 0.6733 | — | 0.6733 | `C0` |
| Beltway1_M | A | rpe_100m_m | 0.3746 | — | 0.3746 | `C0` |
| ParkingGarage1 | B | yaw4dof_z_t5_rmse_m | 0.2532 | 0.2558 | 0.2532 | `C0` |
| ParkingGarage1 | B | yaw4dof_xy_t5_rmse_m | 0.1333 | 0.1321 | 0.1321 | `C0_warm` |
| ParkingGarage1 | B | rpe_100m_t5_m | 0.2965 | 0.3014 | 0.2965 | `C0` |
| ParkingGarage1 | B | rpe_seg0_t5_m | 0.2115 | 0.2126 | 0.2115 | `C0` |

## 4. 全配置汇总（含只报告项：noTheta、cold）

| 序列 | 配置 | n | Z (m) | XY (m) | 100m RPE (m) | t>=5s Z (m) | t>=5s XY (m) | t>=5s RPE (m) | t>=5s 首段 (m) | tilt_max (°) | tilt_t5 (°) | 运动段 P90 (°) | 运动段 max\|e_W\| (°) | max‖Δrot‖(t≥10s, °) |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Beltway1_M | C0 | 3 | 7.3310 | 0.6733 | 0.3746 | 7.3911 | 0.6658 | 0.3745 | 0.2228 | 2.695 | 2.686 | 2.572 | 2.684 | 0.0783 |
| Beltway1_M | IEV2 | 3 | 0.3277 | 0.6100 | 0.3290 | 0.3295 | 0.6061 | 0.3289 | 0.2144 | 0.347 | 0.153 | 0.082 | 0.138 | 0.0136 |
| Beltway1_M | IEV2_noTheta | 3 | 6.3277 | 0.6107 | 0.3589 | 6.2807 | 0.6032 | 0.3587 | 0.2137 | 2.342 | 2.330 | 2.225 | 2.334 | 0.0404 |
| Beltway1_M | IEV2_cold | 3 | 0.3403 | 0.6543 | 0.3236 | 0.3415 | 0.6516 | 0.3235 | 0.2131 | 0.332 | 0.270 | 0.088 | 0.133 | 0.0566 |
| ParkingGarage1 | C0 | 3 | 0.4537 | 0.2050 | 0.3073 | 0.2532 | 0.1333 | 0.2965 | 0.2115 | 1.174 | 1.135 | 2.660 | 2.775 | 0.0988 |
| ParkingGarage1 | C0_warm | 3 | 0.4547 | 0.2040 | 0.3104 | 0.2558 | 0.1321 | 0.3014 | 0.2126 | 1.185 | 1.140 | 2.667 | 2.775 | 0.1048 |
| ParkingGarage1 | IEV2 | 3 | 0.1200 | 0.0860 | 0.5850 | 0.1187 | 0.0867 | 0.2423 | 0.1360 | 3.735 | 1.068 | 0.128 | 0.173 | 0.0176 |
| ParkingGarage1 | IEV2_noTheta | 3 | 0.4560 | 0.2060 | 0.3108 | 0.4581 | 0.2010 | 0.3003 | 0.1978 | 1.194 | 1.145 | 2.668 | 2.787 | 0.0192 |
| ParkingGarage1 | IEV2_cold | 3 | 0.1040 | 0.0850 | 0.5434 | 0.1038 | 0.0854 | 0.4351 | 0.6845 | 4.972 | 2.538 | 0.212 | 0.448 | 0.0712 |

## 5. 只报告诊断项（NEES、ŵ_E、100 m |bend_z|、noTheta 旁证）

| 序列 | 配置 | NEES_eval 中位 (均值) | NEES_raw 中位 | ŵ_E 终值模长 / 真值‖ω_E,h‖ / 误差 (°/h) | 100m max\|bend_z\| (m) | noTheta 假设过门 |
| --- | --- | --- | ---: | --- | ---: | --- |
| Beltway1_M | C0 | — | — | — | 0.8737 | — |
| Beltway1_M | IEV2 | 0.309 (0.359) | 0.543 | 11.81 / 9.82 / — | 1.0724 | — |
| Beltway1_M | IEV2_noTheta | 343.612 (502.455) | 452187.011 | 6.99 / 9.82 / — | 0.9008 | FAIL(Beltway1_M_tilt) |
| Beltway1_M | IEV2_cold | 0.173 (0.250) | 0.302 | 11.32 / 9.82 / — | 1.0385 | — |
| ParkingGarage1 | C0 | — | — | — | 0.3620 | — |
| ParkingGarage1 | C0_warm | — | — | — | 0.3743 | — |
| ParkingGarage1 | IEV2 | 0.621 (0.657) [RLG] | 1.145 | 8.38 / 9.82 / — | 0.2621 | — |
| ParkingGarage1 | IEV2_noTheta | 1292.808 (1308.764) [RLG] | 617657.454 | 28.57 / 9.82 / — | 0.3847 | FAIL(ParkingGarage1_XY_t5, ParkingGarage1_Z_t5) |
| ParkingGarage1 | IEV2_cold | 0.605 (0.670) [RLG] | 0.905 | 6.32 / 9.82 / — | 0.6696 | — |
