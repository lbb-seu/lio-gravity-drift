# IE2 判定报告（PRELOCK_IE2.md 口径）

- **主机**: 9950x（容器 `lio-lab`，`/project`）
- **预锁校验**: `fd9d7be460028ec965731ecc35aca792cb380ec4e9f25b0cfb8b4eb8b4221a8c` (match=True)
- **二进制**: `f96a1c6c3f95d1ec3a8564064159fbfcb74178db3d85f233e008277d3555a887  /project/ws_ie/devel/lib/fast_lio/fastlio_mapping
b3f8126909710267cb6acae5810755597687914163371794be8ebc6f07358b35  /project/ws_final/devel/lib/fast_lio/fastlio_mapping`
- **总判定**: **FAIL** | **结论**: **IE 原型不成立**
- **未通过项**: G4_RPE_t5

## 判定表（单一判定，`trajectory.tum`）

| 组 | 判据 | 实测值 | 阈值 | 结果 | 来源 |
| --- | --- | --- | --- | --- | --- |
| P0 | 离线单测（原雅可比单测 + P0/B2/静态起步单测 + 关闭路径逐位一致） | max_jac=1.05e-09, pm_err=1.79e-14, bit_id=True | all_pass=True | **PASS** | `outputs/ie2/unit_test_results.json` |
| P0 | 同批 C0_ie_M vs C0_main_M Z | 7.3643 vs 7.3877 (0.32%) | <= 3.00% | **PASS** | `outputs/ie2/{C0_ie_M,C0_main_M}/` |
| P0 | 同批 C0_ie_M vs C0_main_M XY | 0.6560 vs 0.6733 (2.57%) | <= 8.00% | **PASS** | `outputs/ie2/{C0_ie_M,C0_main_M}/` |
| P0 | 同批 C0_ie_PG vs C0_main_PG Z | 0.4537 vs 0.4533 (0.08%) | <= 3.00% | **PASS** | `outputs/ie2/{C0_ie_PG,C0_main_PG}/` |
| P0 | 同批 C0_ie_PG vs C0_main_PG XY | 0.2050 vs 0.2050 (0.00%) | <= 8.00% | **PASS** | `outputs/ie2/{C0_ie_PG,C0_main_PG}/` |
| G1 | Beltway1-M IE2 Z <= 1.30 m | 0.5557 m | <= 1.3000 m | **PASS** | `outputs/ie2/IE2_M/` |
| G1 | Beltway1-M IE2 tilt_drift_max <= 1.0 deg | 0.2340 deg | <= 1.0000 deg | **PASS** | `outputs/ie2/IE2_M/` |
| G1 | Beltway1-M IE2 RPE <= 1.05 x C0_ie | 0.3359 m (0.8979x) | <= 0.3928 m (1.05x) | **PASS** | `outputs/ie2/{IE2_M,C0_ie_M}/` |
| G1 | Beltway1-M IE2 XY <= 1.10 x C0_ie | 0.6633 m (1.0112x) | <= 0.7216 m (1.10x) | **PASS** | `outputs/ie2/{IE2_M,C0_ie_M}/` |
| G1 | Beltway1-M IE2 NEES median in [0.5, 2.0] | med=0.6782 (mean=1.1678) | [0.5, 2.0] | **PASS** | `outputs/ie2/IE2_M/*/ie_diag.csv` |
| G2 | Beltway1-E (15 seeds) IE2 moving tilt P90 mean <= 0.6 deg | 0.2119 deg | <= 0.6000 deg | **PASS** | `outputs/ie2/IE2_E/` |
| G2 | Beltway1-E (15 seeds) IE2 Z mean <= 1.5 m | 0.6654 m | <= 1.5000 m | **PASS** | `outputs/ie2/IE2_E/` |
| G2 | Beltway1-E (15 seeds) IE2 NEES median in [0.5, 2.0] | med=1.6271 (mean=1.7824) | [0.5, 2.0] | **PASS** | `outputs/ie2/IE2_E/*/ie_diag.csv` |
| G4 | PG1-M IE2 max||drot||(t>=10s) <= 1.0 deg | 0.0165 deg | <= 1.0000 deg | **PASS** | `outputs/ie2/IE2_PG/` |
| G4 | PG1-M (t>=5s) IE2 Z <= 1.05 x C0_PG | 0.0842 m (0.3325x) | <= 0.2658 m (1.05x) | **PASS** | `outputs/ie2/{IE2_PG,C0_ie_PG}/` |
| G4 | PG1-M (t>=5s) IE2 100m RPE <= 1.15 x C0_PG | 0.3553 m (1.1978x) | <= 0.3411 m (1.15x) | **FAIL** | `outputs/ie2/{IE2_PG,C0_ie_PG}/` |
| G4 | PG1-M (t>=5s) IE2 首段 0-100m RPE <= 2.0 x C0_PG 首段 | 0.1211 m (0.5726x) | <= 0.4230 m (2.00x) | **PASS** | `outputs/ie2/{IE2_PG,C0_ie_PG}/` |

## 各配置汇总（同批交错 87 路）

| 配置 | 序列 | n | Z (m) | XY (m) | 100m RPE (m) | t>=5s Z (m) | t>=5s RPE (m) | t>=5s 首段 (m) | tilt_max (°) | 运动段 P90 (°) | NEES 中位 (均值) | max‖Δrot‖(t≥10s, °) |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | --- | ---: |
| C0_main_M | Beltway1 | 3 | 7.3877 | 0.6733 | 0.3744 | 7.4479 | 0.3743 | 0.2228 | 2.704 | 2.583 | — | 0.0783 |
| C0_ie_M | Beltway1 | 3 | 7.3643 | 0.6560 | 0.3741 | 7.4246 | 0.3740 | 0.2229 | 2.704 | 2.588 | — | 0.0783 |
| VF_M | Beltway1 | 3 | 0.9750 | 0.6850 | 0.3767 | 1.1063 | 0.3766 | 0.2197 | 0.364 | 0.214 | — | 0.0588 |
| IE2_M | Beltway1 | 3 | 0.5557 | 0.6633 | 0.3359 | 0.5605 | 0.3363 | 0.2313 | 0.234 | 0.155 | 0.678 (1.168) | 0.0129 |
| IE2_noTheta_M | Beltway1 | 3 | 7.2093 | 0.6447 | 0.3709 | 7.1574 | 0.3708 | 0.2156 | 2.676 | 2.527 | 425.752 (636.451) | 0.0363 |
| C0_main_PG | ParkingGarage1 | 3 | 0.4533 | 0.2050 | 0.3074 | 0.2531 | 0.2968 | 0.2115 | 1.174 | 2.862 | — | 0.0988 |
| C0_ie_PG | ParkingGarage1 | 3 | 0.4537 | 0.2050 | 0.3074 | 0.2532 | 0.2966 | 0.2115 | 1.175 | 2.864 | — | 0.0988 |
| VF_PG | ParkingGarage1 | 3 | 0.4480 | 0.2060 | 0.2971 | 0.2227 | 0.2691 | 0.2609 | 0.893 | 2.973 | — | 0.0950 |
| IE2_PG | ParkingGarage1 | 3 | 0.0840 | 0.0840 | 0.5731 | 0.0842 | 0.3553 | 0.1211 | 3.782 | 0.513 | 8.762 (17.447) | 0.0165 |
| C0_ie_E | Beltway1 | 15 | 7.0141 | 0.6778 | 0.3733 | 7.0777 | 0.3732 | 0.2240 | 2.730 | 2.554 | — | 0.0829 |
| VF_E | Beltway1 | 15 | 2.8625 | 0.6783 | 0.4259 | 2.8351 | 0.4258 | 0.2654 | 0.918 | 0.508 | — | 0.0871 |
| IE2_E | Beltway1 | 15 | 0.6654 | 0.6417 | 0.3356 | 0.6650 | 0.3359 | 0.2481 | 0.490 | 0.212 | 1.627 (1.782) | 0.0229 |
| IE2_noTheta_E | Beltway1 | 15 | 6.7227 | 0.6173 | 0.3702 | 6.6752 | 0.3700 | 0.2165 | 2.689 | 2.494 | 464.158 (646.631) | 0.0493 |

## PG1 纯 RLG 姿态参考评测（只报告，不作为判定）

- GT vs 纯 RLG 倾角差: RMS=`0.2971°`, med=`0.1936°`, max=`1.0602°`
- `IE2_PG` vs `C0_ie_PG` t>=5s 100m RPE 比值（纯 RLG 姿态）: `1.2236x`

| 配置 | t>=5s RPE (RLG, m) | t>=5s 首段 (RLG, m) | t>=5s RPE (GT, m) | NEES 中位 (RLG) | NEES 均值 (RLG) |
| --- | ---: | ---: | ---: | ---: | ---: |
| C0_main_PG | 0.2332 | 0.1938 | 0.2968 | — | — |
| C0_ie_PG | 0.2332 | 0.1938 | 0.2966 | — | — |
| VF_PG | 0.2218 | 0.2434 | 0.2691 | — | — |
| IE2_PG | 0.2853 | 0.1069 | 0.3553 | 4.4497 | 5.7809 |

## PG1 起步收敛诊断（t = 1、2、5、10 s，IE2_PG vs `outputs/ie2/IE2_PG`，只报告）

| t (s) | IE2_PG 倾角误差 GT (°) | IE2_PG 倾角误差 GT (°) | IE2_PG 倾角误差 RLG (°) | IE2_PG 倾角误差 RLG (°) | IE2_PG ‖Θ‖ (°) (Θx, Θy) | IE2_PG ‖Θ‖ (°) (Θx, Θy) |
| ---: | ---: | ---: | ---: | ---: | --- | --- |
| 1 | 3.1853 | 3.1853 | 3.0498 | 3.0498 | 2.3896 (-2.3246, 0.5536) | 2.3896 (-2.3246, 0.5536) |
| 2 | 2.6975 | 2.6975 | 2.5706 | 2.5706 | 0.0000 (0.0000, 0.0000) | 0.0000 (0.0000, 0.0000) |
| 5 | 2.6617 | 2.6617 | 2.5313 | 2.5313 | 0.0000 (0.0000, 0.0000) | 0.0000 (0.0000, 0.0000) |
| 10 | 0.4042 | 0.4042 | 0.3768 | 0.3768 | 2.5931 (-0.2572, 2.5804) | 2.5931 (-0.2572, 2.5804) |

## IE2 与 IE-2 差值对比（来源 `outputs/ie2/verdict.json`，只报告）

| 对比项 | 指标 | IE2 | IE-2 | Δ(IE2-IE2) |
| --- | --- | ---: | ---: | ---: |
| IE2_M_vs_IE2_M | yaw4dof_z_rmse_m | 0.5557 | 0.5557 | +0.0000 |
| IE2_M_vs_IE2_M | yaw4dof_xy_rmse_m | 0.6633 | 0.6633 | +0.0000 |
| IE2_M_vs_IE2_M | rpe_100m_m | 0.3359 | 0.3359 | +0.0000 |
| IE2_M_vs_IE2_M | tilt_drift_max_deg_mean | 0.2340 | 0.2340 | +0.0000 |
| IE2_M_vs_IE2_M | nees_median_mean | 0.6782 | 0.6782 | +0.0000 |
| IE2_noTheta_M_vs_IE2_noTheta_M | yaw4dof_z_rmse_m | 7.2093 | 7.2093 | +0.0000 |
| IE2_noTheta_M_vs_IE2_noTheta_M | yaw4dof_xy_rmse_m | 0.6447 | 0.6447 | +0.0000 |
| IE2_noTheta_M_vs_IE2_noTheta_M | rpe_100m_m | 0.3709 | 0.3709 | +0.0000 |
| IE2_noTheta_M_vs_IE2_noTheta_M | tilt_drift_max_deg_mean | 2.6760 | 2.6760 | +0.0000 |
| IE2_noTheta_M_vs_IE2_noTheta_M | nees_median_mean | 425.7520 | 425.7520 | +0.0000 |
| IE2_PG_vs_IE2_PG | yaw4dof_z_t5_rmse_m | 0.0842 | 0.0842 | +0.0000 |
| IE2_PG_vs_IE2_PG | rpe_100m_t5_m | 0.3553 | 0.3553 | +0.0000 |
| IE2_PG_vs_IE2_PG | rpe_seg0_t5_m | 0.1211 | 0.1211 | +0.0000 |
| IE2_PG_vs_IE2_PG | drot_max_after_10s_deg_max | 0.0165 | 0.0165 | +0.0000 |
| IE2_PG_vs_IE2_PG | yaw4dof_z_rmse_m | 0.0840 | 0.0840 | +0.0000 |
| IE2_PG_vs_IE2_PG | rpe_100m_m | 0.5731 | 0.5731 | +0.0000 |
| IE2_E_vs_IE2_E | yaw4dof_z_rmse_m | 0.6654 | 0.6654 | +0.0000 |
| IE2_E_vs_IE2_E | moving_tilt_p90_deg | 0.2119 | 0.2119 | +0.0000 |
| IE2_E_vs_IE2_E | nees_median_mean | 1.6271 | 1.6271 | +0.0000 |
| IE2_E_vs_IE2_E | rpe_100m_m | 0.3356 | 0.3356 | +0.0000 |
| IE2_noTheta_E_vs_IE2_noTheta_E | yaw4dof_z_rmse_m | 6.7227 | 6.7227 | +0.0000 |
| IE2_noTheta_E_vs_IE2_noTheta_E | moving_tilt_p90_deg | 2.4941 | 2.4941 | +0.0000 |
| IE2_noTheta_E_vs_IE2_noTheta_E | nees_median_mean | 464.1580 | 464.1580 | +0.0000 |
| C0_ie_M_vs_C0_ie_M | yaw4dof_z_rmse_m | 7.3643 | 7.3643 | +0.0000 |
| C0_ie_M_vs_C0_ie_M | yaw4dof_xy_rmse_m | 0.6560 | 0.6560 | +0.0000 |
| C0_ie_M_vs_C0_ie_M | rpe_100m_m | 0.3741 | 0.3741 | +0.0000 |
| C0_ie_PG_vs_C0_ie_PG | yaw4dof_z_t5_rmse_m | 0.2532 | 0.2532 | +0.0000 |
| C0_ie_PG_vs_C0_ie_PG | rpe_100m_t5_m | 0.2966 | 0.2966 | +0.0000 |
| C0_ie_PG_vs_C0_ie_PG | rpe_seg0_t5_m | 0.2115 | 0.2115 | +0.0000 |
| VF_M_vs_VF_M | yaw4dof_z_rmse_m | 0.9750 | 0.9750 | +0.0000 |
| VF_M_vs_VF_M | tilt_drift_max_deg_mean | 0.3640 | 0.3640 | +0.0000 |
| VF_M_vs_VF_M | rpe_100m_m | 0.3767 | 0.3767 | +0.0000 |
| VF_PG_vs_VF_PG | yaw4dof_z_t5_rmse_m | 0.2227 | 0.2227 | +0.0000 |
| VF_PG_vs_VF_PG | rpe_100m_t5_m | 0.2691 | 0.2691 | +0.0000 |
| VF_E_vs_VF_E | yaw4dof_z_rmse_m | 2.8625 | 2.8625 | +0.0000 |
| VF_E_vs_VF_E | moving_tilt_p90_deg | 0.5080 | 0.5080 | +0.0000 |
