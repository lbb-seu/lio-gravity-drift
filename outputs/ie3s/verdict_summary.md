# IE3S 判定报告（PRELOCK_IE3S.md 口径）

- **主机**: 9950x（容器 `lio-lab`，`/project`）
- **预锁校验**: `57ef9c99e4d5981af714316709d12731a95f581bbce11d54dde550c42b5a58ae` (match=False)
- **二进制**: `e2dd1284149cadfad50cb2ba36d8ee826802f07b0b2894c3e3e7f23df37f89ae  /project/ws_ie3s/devel/lib/fast_lio/fastlio_mapping`
- **总判定**: **FAIL** | **结论**: **IE 原型不成立**
- **未通过项**: G1_tilt, G2_NEES, G4_RPE_t5

## 判定表（单一判定，`trajectory.tum`）

| 组 | 判据 | 实测值 | 阈值 | 结果 | 来源 |
| --- | --- | --- | --- | --- | --- |
| P0 | 离线单测（原雅可比单测 + P0/B2/静态起步单测 + 关闭路径逐位一致） | max_jac=7.67e-10, bit_id=True | all_pass=True | **PASS** | `outputs/ie3s/unit_test_results.json` |
| P0 | 同批 C0_ie_M vs C0_main_M Z | 7.3813 vs 7.3867 (0.07%) | <= 3.00% | **PASS** | `outputs/ie3s/{C0_ie_M,C0_main_M}/` |
| P0 | 同批 C0_ie_M vs C0_main_M XY | 0.6700 vs 0.6503 (3.02%) | <= 8.00% | **PASS** | `outputs/ie3s/{C0_ie_M,C0_main_M}/` |
| P0 | 同批 C0_ie_PG vs C0_main_PG Z | 0.4537 vs 0.4530 (0.15%) | <= 3.00% | **PASS** | `outputs/ie3s/{C0_ie_PG,C0_main_PG}/` |
| P0 | 同批 C0_ie_PG vs C0_main_PG XY | 0.2050 vs 0.2050 (0.00%) | <= 8.00% | **PASS** | `outputs/ie3s/{C0_ie_PG,C0_main_PG}/` |
| G1 | Beltway1-M IE3S Z <= 1.30 m | 0.5697 m | <= 1.3000 m | **PASS** | `outputs/ie3s/IE3S_M/` |
| G1 | Beltway1-M IE3S tilt_drift_max <= 1.0 deg | 1.3630 deg | <= 1.0000 deg | **FAIL** | `outputs/ie3s/IE3S_M/` |
| G1 | Beltway1-M IE3S RPE <= 1.05 x C0_ie | 0.3313 m (0.8873x) | <= 0.3921 m (1.05x) | **PASS** | `outputs/ie3s/{IE3S_M,C0_ie_M}/` |
| G1 | Beltway1-M IE3S XY <= 1.10 x C0_ie | 0.6003 m (0.8960x) | <= 0.7370 m (1.10x) | **PASS** | `outputs/ie3s/{IE3S_M,C0_ie_M}/` |
| G1 | Beltway1-M IE3S NEES median in [0.5, 2.0] | med=0.9869 (mean=1.4440) | [0.5, 2.0] | **PASS** | `outputs/ie3s/IE3S_M/*/ie_diag.csv` |
| G2 | Beltway1-E (15 seeds) IE3S moving tilt P90 mean <= 0.6 deg | 0.2211 deg | <= 0.6000 deg | **PASS** | `outputs/ie3s/IE3S_E/` |
| G2 | Beltway1-E (15 seeds) IE3S Z mean <= 1.5 m | 0.7202 m | <= 1.5000 m | **PASS** | `outputs/ie3s/IE3S_E/` |
| G2 | Beltway1-E (15 seeds) IE3S NEES median in [0.5, 2.0] | med=2.0782 (mean=2.1282) | [0.5, 2.0] | **FAIL** | `outputs/ie3s/IE3S_E/*/ie_diag.csv` |
| G4 | PG1-M IE3S max||drot||(t>=10s) <= 1.0 deg | 0.0377 deg | <= 1.0000 deg | **PASS** | `outputs/ie3s/IE3S_PG/` |
| G4 | PG1-M (t>=5s) IE3S Z <= 1.05 x C0_PG | 0.2168 m (0.8563x) | <= 0.2658 m (1.05x) | **PASS** | `outputs/ie3s/{IE3S_PG,C0_ie_PG}/` |
| G4 | PG1-M (t>=5s) IE3S 100m RPE <= 1.15 x C0_PG | 0.4528 m (1.5263x) | <= 0.3412 m (1.15x) | **FAIL** | `outputs/ie3s/{IE3S_PG,C0_ie_PG}/` |
| G4 | PG1-M (t>=5s) IE3S 首段 0-100m RPE <= 2.0 x C0_PG 首段 | 0.0730 m (0.3452x) | <= 0.4230 m (2.00x) | **PASS** | `outputs/ie3s/{IE3S_PG,C0_ie_PG}/` |

## 各配置汇总（同批交错 87 路）

| 配置 | 序列 | n | Z (m) | XY (m) | 100m RPE (m) | t>=5s Z (m) | t>=5s RPE (m) | t>=5s 首段 (m) | tilt_max (°) | 运动段 P90 (°) | NEES 中位 (均值) | max‖Δrot‖(t≥10s, °) |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | --- | ---: |
| C0_main_M | Beltway1 | 3 | 7.3867 | 0.6503 | 0.3739 | 7.4469 | 0.3738 | 0.2229 | 2.712 | 2.589 | — | 0.0813 |
| C0_ie_M | Beltway1 | 3 | 7.3813 | 0.6700 | 0.3734 | 7.4412 | 0.3733 | 0.2229 | 2.701 | 2.580 | — | 0.0783 |
| VF_M | Beltway1 | 3 | 0.9757 | 0.6970 | 0.3777 | 1.1069 | 0.3776 | 0.2197 | 0.364 | 0.216 | — | 0.0520 |
| IE3S_M | Beltway1 | 3 | 0.5697 | 0.6003 | 0.3313 | 0.5749 | 0.3316 | 0.2302 | 1.363 | 0.163 | 0.987 (1.444) | 0.0117 |
| IE3S_noTheta_M | Beltway1 | 3 | 7.2353 | 0.6090 | 0.3736 | 7.1837 | 0.3735 | 0.2179 | 2.699 | 2.547 | 428.401 (645.091) | 0.0360 |
| C0_main_PG | ParkingGarage1 | 3 | 0.4530 | 0.2050 | 0.3079 | 0.2531 | 0.2975 | 0.2115 | 1.173 | 2.862 | — | 0.1069 |
| C0_ie_PG | ParkingGarage1 | 3 | 0.4537 | 0.2050 | 0.3075 | 0.2532 | 0.2967 | 0.2115 | 1.172 | 2.864 | — | 0.1069 |
| VF_PG | ParkingGarage1 | 3 | 0.4480 | 0.2060 | 0.2972 | 0.2227 | 0.2692 | 0.2609 | 0.890 | 2.973 | — | 0.0950 |
| IE3S_PG | ParkingGarage1 | 3 | 0.2210 | 0.0840 | 0.7344 | 0.2168 | 0.4528 | 0.0730 | 3.853 | 0.926 | 6.615 (25.002) | 0.0377 |
| C0_ie_E | Beltway1 | 15 | 6.9999 | 0.6733 | 0.3736 | 7.0636 | 0.3735 | 0.2240 | 2.727 | 2.552 | — | 0.0859 |
| VF_E | Beltway1 | 15 | 2.8601 | 0.6754 | 0.4260 | 2.8327 | 0.4259 | 0.2652 | 0.917 | 0.508 | — | 0.0832 |
| IE3S_E | Beltway1 | 15 | 0.7202 | 0.6352 | 0.3354 | 0.7237 | 0.3359 | 0.2901 | 0.638 | 0.221 | 2.078 (2.128) | 0.0661 |
| IE3S_noTheta_E | Beltway1 | 15 | 6.6923 | 0.6245 | 0.3694 | 6.6450 | 0.3692 | 0.2167 | 2.686 | 2.490 | 464.006 (643.599) | 0.0501 |

## PG1 纯 RLG 姿态参考评测（只报告，不作为判定）

- GT vs 纯 RLG 倾角差: RMS=`0.2971°`, med=`0.1936°`, max=`1.0602°`
- `IE3S_PG` vs `C0_ie_PG` t>=5s 100m RPE 比值（纯 RLG 姿态）: `1.638x`

| 配置 | t>=5s RPE (RLG, m) | t>=5s 首段 (RLG, m) | t>=5s RPE (GT, m) | NEES 中位 (RLG) | NEES 均值 (RLG) |
| --- | ---: | ---: | ---: | ---: | ---: |
| C0_main_PG | 0.2337 | 0.1938 | 0.2975 | — | — |
| C0_ie_PG | 0.2330 | 0.1938 | 0.2967 | — | — |
| VF_PG | 0.2220 | 0.2434 | 0.2692 | — | — |
| IE3S_PG | 0.3817 | 0.0713 | 0.4528 | 4.5008 | 12.9666 |

## PG1 起步收敛诊断（t = 1、2、5、10 s，IE3S_PG vs `outputs/ie2/IE2_PG`，只报告）

| t (s) | IE3S_PG 倾角误差 GT (°) | IE2_PG 倾角误差 GT (°) | IE3S_PG 倾角误差 RLG (°) | IE2_PG 倾角误差 RLG (°) | IE3S_PG ‖Θ‖ (°) (Θx, Θy) | IE2_PG ‖Θ‖ (°) (Θx, Θy) |
| ---: | ---: | ---: | ---: | ---: | --- | --- |
| 1 | 1.7826 | 3.1853 | 1.6408 | 3.0498 | 1.7006 (-1.0785, 1.3149) | 2.3896 (-2.3246, 0.5536) |
| 2 | 0.0988 | 2.6975 | 0.1061 | 2.5706 | 2.6049 (0.0707, 2.6039) | 0.0000 (0.0000, 0.0000) |
| 5 | 0.0562 | 2.6617 | 0.0935 | 2.5313 | 2.6101 (-0.0014, 2.6101) | 0.0000 (0.0000, 0.0000) |
| 10 | 0.2441 | 0.4042 | 0.1381 | 0.3768 | 2.3579 (0.1610, 2.3524) | 2.5931 (-0.2572, 2.5804) |

## IE3S 与 IE-2 差值对比（来源 `outputs/ie2/verdict.json`，只报告）

| 对比项 | 指标 | IE3S | IE-2 | Δ(IE3S-IE2) |
| --- | --- | ---: | ---: | ---: |
| IE3S_M_vs_IE2_M | yaw4dof_z_rmse_m | 0.5697 | 0.5557 | +0.0140 |
| IE3S_M_vs_IE2_M | yaw4dof_xy_rmse_m | 0.6003 | 0.6633 | -0.0630 |
| IE3S_M_vs_IE2_M | rpe_100m_m | 0.3313 | 0.3359 | -0.0046 |
| IE3S_M_vs_IE2_M | tilt_drift_max_deg_mean | 1.3630 | 0.2340 | +1.1290 |
| IE3S_M_vs_IE2_M | nees_median_mean | 0.9869 | 0.6782 | +0.3087 |
| IE3S_noTheta_M_vs_IE2_noTheta_M | yaw4dof_z_rmse_m | 7.2353 | 7.2093 | +0.0260 |
| IE3S_noTheta_M_vs_IE2_noTheta_M | yaw4dof_xy_rmse_m | 0.6090 | 0.6447 | -0.0357 |
| IE3S_noTheta_M_vs_IE2_noTheta_M | rpe_100m_m | 0.3736 | 0.3709 | +0.0026 |
| IE3S_noTheta_M_vs_IE2_noTheta_M | tilt_drift_max_deg_mean | 2.6993 | 2.6760 | +0.0233 |
| IE3S_noTheta_M_vs_IE2_noTheta_M | nees_median_mean | 428.4005 | 425.7520 | +2.6486 |
| IE3S_PG_vs_IE2_PG | yaw4dof_z_t5_rmse_m | 0.2168 | 0.0842 | +0.1326 |
| IE3S_PG_vs_IE2_PG | rpe_100m_t5_m | 0.4528 | 0.3553 | +0.0975 |
| IE3S_PG_vs_IE2_PG | rpe_seg0_t5_m | 0.0730 | 0.1211 | -0.0481 |
| IE3S_PG_vs_IE2_PG | drot_max_after_10s_deg_max | 0.0377 | 0.0165 | +0.0211 |
| IE3S_PG_vs_IE2_PG | yaw4dof_z_rmse_m | 0.2210 | 0.0840 | +0.1370 |
| IE3S_PG_vs_IE2_PG | rpe_100m_m | 0.7344 | 0.5731 | +0.1613 |
| IE3S_E_vs_IE2_E | yaw4dof_z_rmse_m | 0.7202 | 0.6654 | +0.0548 |
| IE3S_E_vs_IE2_E | moving_tilt_p90_deg | 0.2211 | 0.2119 | +0.0092 |
| IE3S_E_vs_IE2_E | nees_median_mean | 2.0782 | 1.6271 | +0.4511 |
| IE3S_E_vs_IE2_E | rpe_100m_m | 0.3354 | 0.3356 | -0.0001 |
| IE3S_noTheta_E_vs_IE2_noTheta_E | yaw4dof_z_rmse_m | 6.6923 | 6.7227 | -0.0305 |
| IE3S_noTheta_E_vs_IE2_noTheta_E | moving_tilt_p90_deg | 2.4903 | 2.4941 | -0.0038 |
| IE3S_noTheta_E_vs_IE2_noTheta_E | nees_median_mean | 464.0059 | 464.1580 | -0.1521 |
| C0_ie_M_vs_C0_ie_M | yaw4dof_z_rmse_m | 7.3813 | 7.3643 | +0.0170 |
| C0_ie_M_vs_C0_ie_M | yaw4dof_xy_rmse_m | 0.6700 | 0.6560 | +0.0140 |
| C0_ie_M_vs_C0_ie_M | rpe_100m_m | 0.3734 | 0.3741 | -0.0007 |
| C0_ie_PG_vs_C0_ie_PG | yaw4dof_z_t5_rmse_m | 0.2532 | 0.2532 | +0.0000 |
| C0_ie_PG_vs_C0_ie_PG | rpe_100m_t5_m | 0.2967 | 0.2966 | +0.0001 |
| C0_ie_PG_vs_C0_ie_PG | rpe_seg0_t5_m | 0.2115 | 0.2115 | +0.0000 |
| VF_M_vs_VF_M | yaw4dof_z_rmse_m | 0.9757 | 0.9750 | +0.0007 |
| VF_M_vs_VF_M | tilt_drift_max_deg_mean | 0.3640 | 0.3640 | +0.0000 |
| VF_M_vs_VF_M | rpe_100m_m | 0.3777 | 0.3767 | +0.0009 |
| VF_PG_vs_VF_PG | yaw4dof_z_t5_rmse_m | 0.2227 | 0.2227 | +0.0000 |
| VF_PG_vs_VF_PG | rpe_100m_t5_m | 0.2692 | 0.2691 | +0.0001 |
| VF_E_vs_VF_E | yaw4dof_z_rmse_m | 2.8601 | 2.8625 | -0.0024 |
| VF_E_vs_VF_E | moving_tilt_p90_deg | 0.5079 | 0.5080 | -0.0001 |
