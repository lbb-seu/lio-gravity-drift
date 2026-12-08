# BLIND 逐序列判定报告（盲测）

- **主机**: 9950x（容器 `lio-lab`，`/project`）
- **预锁校验**: `verified` (`5ec5d76e54ec9dac5349d824adfec592f04ca63091382a9a36ea6abc2928a1ad`, match=True)
- **B组倾角门限口径**: `drot_t10`
- **总判定（零容忍：任一序列失败即 FAIL）**: **FAIL** (1/6 序列通过)
- **未通过序列**: Boreas_freeway, Boreas_skyway, CountryRoad1, ForestRoad1, InnerCity1

## 1. 逐序列判定总表

| 序列 | 组 | 口径 | 外参资格 | 结果 | 未通过门 |
| --- | --- | --- | --- | --- | --- |
| Boreas_freeway | A | A | PASS | **FAIL** | Boreas_freeway_tilt |
| Boreas_skyway | A | A | PASS | **FAIL** | Boreas_skyway_tilt |
| CountryRoad1 | A | A | PASS | **FAIL** | CountryRoad1_XY |
| ForestRoad1 | A | A | FALLBACK(none) | **FAIL** | ForestRoad1_RPE |
| Highway1 | B | B | PASS | **PASS** | 无 |
| InnerCity1 | B | B | PASS | **FAIL** | InnerCity1_RPE_t5 |

## 2. 逐序列逐项门限明细

| 序列 | 组 | 判据 | 实测值 | 阈值 | 结果 | 来源 |
| --- | --- | --- | --- | --- | --- | --- |
| Boreas_freeway | A | Boreas_freeway (A) IEV2 tilt_drift_max <= 1.0 deg | 1.2660 deg | <= 1.0000 deg | **FAIL** | `Boreas_freeway/IEV2/` |
| Boreas_freeway | A | Boreas_freeway (A) IEV2 100m RPE <= 1.05 x C0 | 0.1305 m (0.5568x) | <= 0.2462 m (1.05x) | **PASS** | `Boreas_freeway/{IEV2,C0}/` |
| Boreas_freeway | A | Boreas_freeway (A) IEV2 XY <= 1.10 x C0 | 714.7870 m (0.3500x) | <= 2246.4035 m (1.10x) | **PASS** | `Boreas_freeway/{IEV2,C0}/` |
| Boreas_freeway | A | Boreas_freeway (A) IEV2 Z <= 1.00 x C0 | 53.6077 m (0.0075x) | <= 7179.0637 m (1.00x) | **PASS** | `Boreas_freeway/{IEV2,C0}/` |
| Boreas_skyway | A | Boreas_skyway (A) IEV2 tilt_drift_max <= 1.0 deg | 1.3587 deg | <= 1.0000 deg | **FAIL** | `Boreas_skyway/IEV2/` |
| Boreas_skyway | A | Boreas_skyway (A) IEV2 100m RPE <= 1.05 x C0 | 2.1589 m (0.5384x) | <= 4.2105 m (1.05x) | **PASS** | `Boreas_skyway/{IEV2,C0}/` |
| Boreas_skyway | A | Boreas_skyway (A) IEV2 XY <= 1.10 x C0 | 72.3577 m (0.9382x) | <= 84.8386 m (1.10x) | **PASS** | `Boreas_skyway/{IEV2,C0}/` |
| Boreas_skyway | A | Boreas_skyway (A) IEV2 Z <= 1.00 x C0 | 12.9717 m (0.2007x) | <= 64.6290 m (1.00x) | **PASS** | `Boreas_skyway/{IEV2,C0}/` |
| CountryRoad1 | A | CountryRoad1 (A) IEV2 tilt_drift_max <= 1.0 deg | 0.4850 deg | <= 1.0000 deg | **PASS** | `CountryRoad1/IEV2/` |
| CountryRoad1 | A | CountryRoad1 (A) IEV2 100m RPE <= 1.05 x C0 | 0.2362 m (0.7307x) | <= 0.3394 m (1.05x) | **PASS** | `CountryRoad1/{IEV2,C0}/` |
| CountryRoad1 | A | CountryRoad1 (A) IEV2 XY <= 1.10 x C0 | 16.7627 m (1.2566x) | <= 14.6740 m (1.10x) | **FAIL** | `CountryRoad1/{IEV2,C0}/` |
| CountryRoad1 | A | CountryRoad1 (A) IEV2 Z <= 1.00 x C0 | 1.2177 m (0.0180x) | <= 67.6450 m (1.00x) | **PASS** | `CountryRoad1/{IEV2,C0}/` |
| ForestRoad1 | A | ForestRoad1 IEV2 tilt_drift_max <= 1.0 deg | SKIP_FALLBACK (extrinsic unqualified) | <= 1.0000 deg | SKIP(fallback) | `outputs/blind/judge/calib/ForestRoad1_eval_cal.json` |
| ForestRoad1 | A | ForestRoad1 (A) IEV2 100m RPE <= 1.05 x C0 | 0.6908 m (1.1438x) | <= 0.6342 m (1.05x) | **FAIL** | `ForestRoad1/{IEV2,C0}/` |
| ForestRoad1 | A | ForestRoad1 (A) IEV2 XY <= 1.10 x C0 | 0.4910 m (0.2875x) | <= 1.8788 m (1.10x) | **PASS** | `ForestRoad1/{IEV2,C0}/` |
| ForestRoad1 | A | ForestRoad1 (A) IEV2 Z <= 1.00 x C0 | 0.7000 m (0.2181x) | <= 3.2093 m (1.00x) | **PASS** | `ForestRoad1/{IEV2,C0}/` |
| Highway1 | B | Highway1 (B) IEV2 max||Δrot||(t>=10s) <= 1.0 deg | 0.0563 deg | <= 1.0000 deg | **PASS** | `Highway1/IEV2/` |
| Highway1 | B | Highway1 (B, t>=5s) IEV2 100m RPE <= 1.15 x C0_warm | 0.3989 m (0.9347x) | <= 0.4908 m (1.15x) | **PASS** | `Highway1/{IEV2,C0_warm}/` |
| Highway1 | B | Highway1 (B, t>=5s) IEV2 首段 0-100m RPE <= 2.00 x C0_warm | 0.2716 m (0.6907x) | <= 0.7864 m (2.00x) | **PASS** | `Highway1/{IEV2,C0_warm}/` |
| Highway1 | B | Highway1 (B, t>=5s) IEV2 XY <= 1.10 x C0 | 23.1765 m (0.9961x) | <= 25.5940 m (1.10x) | **PASS** | `Highway1/{IEV2,C0}/` |
| Highway1 | B | Highway1 (B, t>=5s) IEV2 Z <= 1.00 x C0 | 2.5977 m (0.0066x) | <= 394.8256 m (1.00x) | **PASS** | `Highway1/{IEV2,C0}/` |
| InnerCity1 | B | InnerCity1 (B) IEV2 max||Δrot||(t>=10s) <= 1.0 deg | 0.0188 deg | <= 1.0000 deg | **PASS** | `InnerCity1/IEV2/` |
| InnerCity1 | B | InnerCity1 (B, t>=5s) IEV2 100m RPE <= 1.15 x C0 | 0.4963 m (1.3457x) | <= 0.4241 m (1.15x) | **FAIL** | `InnerCity1/{IEV2,C0}/` |
| InnerCity1 | B | InnerCity1 (B, t>=5s) IEV2 首段 0-100m RPE <= 2.00 x C0 | 0.3083 m (0.9165x) | <= 0.6728 m (2.00x) | **PASS** | `InnerCity1/{IEV2,C0}/` |
| InnerCity1 | B | InnerCity1 (B, t>=5s) IEV2 XY <= 1.10 x C0 | 0.4144 m (0.8430x) | <= 0.5407 m (1.10x) | **PASS** | `InnerCity1/{IEV2,C0}/` |
| InnerCity1 | B | InnerCity1 (B, t>=5s) IEV2 Z <= 1.00 x C0_warm | 0.7344 m (0.1664x) | <= 4.4132 m (1.00x) | **PASS** | `InnerCity1/{IEV2,C0_warm}/` |

## 3. 逐序列基准选择（B 组 / <2s 起步取 min(C0, C0_warm)）

| 序列 | 口径 | 指标 | C0 | C0_warm | 选用基准 | 来源 |
| --- | --- | --- | ---: | ---: | ---: | --- |
| Boreas_freeway | A | yaw4dof_z_rmse_m | 7179.0637 | — | 7179.0637 | `C0` |
| Boreas_freeway | A | yaw4dof_xy_rmse_m | 2042.1850 | — | 2042.1850 | `C0` |
| Boreas_freeway | A | rpe_100m_m | 0.2344 | — | 0.2344 | `C0` |
| Boreas_skyway | A | yaw4dof_z_rmse_m | 64.6290 | — | 64.6290 | `C0` |
| Boreas_skyway | A | yaw4dof_xy_rmse_m | 77.1260 | — | 77.1260 | `C0` |
| Boreas_skyway | A | rpe_100m_m | 4.0100 | — | 4.0100 | `C0` |
| CountryRoad1 | A | yaw4dof_z_rmse_m | 67.6450 | — | 67.6450 | `C0` |
| CountryRoad1 | A | yaw4dof_xy_rmse_m | 13.3400 | — | 13.3400 | `C0` |
| CountryRoad1 | A | rpe_100m_m | 0.3232 | — | 0.3232 | `C0` |
| ForestRoad1 | A | yaw4dof_z_rmse_m | 3.2093 | — | 3.2093 | `C0` |
| ForestRoad1 | A | yaw4dof_xy_rmse_m | 1.7080 | — | 1.7080 | `C0` |
| ForestRoad1 | A | rpe_100m_m | 0.6040 | — | 0.6040 | `C0` |
| Highway1 | B | yaw4dof_z_t5_rmse_m | 394.8256 | 399.5142 | 394.8256 | `C0` |
| Highway1 | B | yaw4dof_xy_t5_rmse_m | 23.2673 | 25.3032 | 23.2673 | `C0` |
| Highway1 | B | rpe_100m_t5_m | 0.4323 | 0.4268 | 0.4268 | `C0_warm` |
| Highway1 | B | rpe_seg0_t5_m | 0.3940 | 0.3932 | 0.3932 | `C0_warm` |
| InnerCity1 | B | yaw4dof_z_t5_rmse_m | 4.5325 | 4.4132 | 4.4132 | `C0_warm` |
| InnerCity1 | B | yaw4dof_xy_t5_rmse_m | 0.4916 | 0.5094 | 0.4916 | `C0` |
| InnerCity1 | B | rpe_100m_t5_m | 0.3688 | 0.3734 | 0.3688 | `C0` |
| InnerCity1 | B | rpe_seg0_t5_m | 0.3364 | 0.3592 | 0.3364 | `C0` |

## 4. 全配置汇总（含只报告项：noTheta、cold）

| 序列 | 配置 | n | Z (m) | XY (m) | 100m RPE (m) | t>=5s Z (m) | t>=5s XY (m) | t>=5s RPE (m) | t>=5s 首段 (m) | tilt_max (°) | tilt_t5 (°) | 运动段 P90 (°) | 运动段 max\|e_W\| (°) | max‖Δrot‖(t≥10s, °) |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Boreas_freeway | C0 | 3 | 7179.0637 | 2042.1850 | 0.2344 | 7198.4881 | 2055.5323 | 0.2344 | 0.1287 | 58.367 | 58.357 | 54.949 | 58.606 | 0.3227 |
| Boreas_freeway | IEV2 | 3 | 53.6077 | 714.7870 | 0.1305 | 53.4636 | 713.8566 | 0.1306 | 0.2764 | 1.266 | 1.222 | 0.373 | 1.289 | 0.2698 |
| Boreas_freeway | IEV2_noTheta | 3 | 7211.1230 | 2097.9680 | 0.1625 | 7205.7597 | 2097.6583 | 0.1625 | 0.1415 | 59.971 | 59.960 | 56.192 | 60.207 | 0.3194 |
| Boreas_freeway | IEV2_cold | 1 | 54.6770 | 711.4940 | 0.1303 | 54.5333 | 710.5624 | 0.1304 | 0.2764 | 1.266 | 1.226 | 0.373 | 1.289 | 0.2698 |
| Boreas_skyway | C0 | 3 | 64.6290 | 77.1260 | 4.0100 | 63.1240 | 76.6928 | 4.0100 | 0.1366 | 4.803 | 4.806 | 4.576 | 4.814 | 0.1979 |
| Boreas_skyway | IEV2 | 3 | 12.9717 | 72.3577 | 2.1589 | 12.9640 | 71.6076 | 2.1588 | 0.1073 | 1.359 | 1.282 | 1.226 | 1.440 | 0.1120 |
| Boreas_skyway | IEV2_noTheta | 3 | 65.8477 | 59.2683 | 2.1703 | 65.7598 | 58.6602 | 2.1703 | 0.1409 | 4.879 | 4.875 | 4.679 | 4.908 | 0.1928 |
| Boreas_skyway | IEV2_cold | 1 | 15.1190 | 76.8700 | 2.5247 | 15.1432 | 76.0989 | 2.5246 | 0.1072 | 1.518 | 1.287 | 1.147 | 1.424 | 0.1120 |
| CountryRoad1 | C0 | 3 | 67.6450 | 13.3400 | 0.3232 | 67.1811 | 13.2123 | 0.3265 | 0.2758 | 7.853 | 7.875 | 6.927 | 7.774 | 0.1821 |
| CountryRoad1 | IEV2 | 3 | 1.2177 | 16.7627 | 0.2362 | 1.2215 | 16.6393 | 0.2338 | 0.2144 | 0.485 | 0.255 | 0.146 | 0.230 | 0.0334 |
| CountryRoad1 | IEV2_noTheta | 3 | 58.0853 | 20.4870 | 0.2961 | 58.0256 | 20.3507 | 0.2971 | 0.2553 | 6.570 | 6.577 | 5.699 | 6.499 | 0.0260 |
| CountryRoad1 | IEV2_cold | 1 | 1.8000 | 6.7110 | 0.2560 | 1.7924 | 6.6531 | 0.2492 | 0.2450 | 0.378 | 0.255 | 0.158 | 0.262 | 0.0865 |
| ForestRoad1 | C0 | 3 | 3.2093 | 1.7080 | 0.6040 | 3.2418 | 1.6222 | 0.6069 | 0.7651 | — | — | — | — | — |
| ForestRoad1 | IEV2 | 3 | 0.7000 | 0.4910 | 0.6908 | 0.7046 | 0.4762 | 0.6866 | 0.7651 | — | — | — | — | — |
| ForestRoad1 | IEV2_noTheta | 3 | 2.4570 | 0.5990 | 0.5801 | 2.4508 | 0.5710 | 0.5840 | 0.6762 | — | — | — | — | — |
| ForestRoad1 | IEV2_cold | 1 | 0.6740 | 1.4930 | 0.7093 | 0.6779 | 1.4076 | 0.7159 | 0.8702 | — | — | — | — | — |
| Highway1 | C0 | 3 | 397.1080 | 23.3107 | 0.4323 | 394.8256 | 23.2673 | 0.4323 | 0.3940 | 17.501 | 17.505 | 17.155 | 17.515 | 0.1388 |
| Highway1 | C0_warm | 3 | 401.8733 | 25.3847 | 0.4273 | 399.5142 | 25.3032 | 0.4268 | 0.3932 | 17.644 | 17.649 | 17.308 | 17.659 | 0.1667 |
| Highway1 | IEV2 | 3 | 2.6013 | 23.4157 | 0.3868 | 2.5977 | 23.1765 | 0.3989 | 0.2716 | 0.585 | 0.579 | 0.232 | 0.579 | 0.0563 |
| Highway1 | IEV2_noTheta | 3 | 305.4120 | 15.5037 | 1.0385 | 304.4838 | 15.5058 | 1.0879 | 0.3680 | 12.805 | 12.820 | 12.602 | 12.820 | 0.0336 |
| InnerCity1 | C0 | 3 | 3.0700 | 0.5013 | 0.3669 | 4.5325 | 0.4916 | 0.3688 | 0.3364 | 3.666 | 3.629 | 1.799 | 1.951 | 0.0482 |
| InnerCity1 | C0_warm | 3 | 3.0630 | 0.5233 | 0.3707 | 4.4132 | 0.5094 | 0.3734 | 0.3592 | 3.651 | 3.616 | 1.797 | 1.940 | 0.0575 |
| InnerCity1 | IEV2 | 3 | 0.7500 | 0.4327 | 0.9853 | 0.7344 | 0.4144 | 0.4963 | 0.3083 | 2.335 | 1.573 | 0.652 | 1.561 | 0.0188 |
| InnerCity1 | IEV2_noTheta | 3 | 3.1507 | 0.5730 | 0.3567 | 3.0011 | 0.5446 | 0.3619 | 0.3655 | 3.428 | 3.391 | 1.688 | 1.950 | 0.0150 |
| Suburb1 | C0 | 3 | 100.8280 | 5.3150 | 0.3522 | 101.9732 | 5.3812 | 0.3432 | 0.2077 | 10.976 | 10.946 | 10.046 | 10.684 | 0.1292 |
| Suburb1 | IEV2_cold | 3 | 1.3287 | 2.4923 | 0.2390 | 1.3189 | 2.4643 | 0.2301 | 0.1478 | 0.437 | 0.251 | 0.128 | 0.195 | 0.0886 |

## 5. 只报告诊断项（NEES、ŵ_E、100 m |bend_z|、noTheta 旁证）

| 序列 | 配置 | NEES_eval 中位 (均值) | NEES_raw 中位 | ŵ_E 终值模长 / 真值‖ω_E,h‖ / 误差 (°/h) | 100m max\|bend_z\| (m) | noTheta 假设过门 |
| --- | --- | --- | ---: | --- | ---: | --- |
| Boreas_freeway | C0 | — | — | — | 0.2539 | — |
| Boreas_freeway | IEV2 | 3.881 (5.109) | 7.859 | 8.64 / 10.87 / — | 0.6295 | — |
| Boreas_freeway | IEV2_noTheta | 238504.960 (286397.053) | 683432322.551 | 9.41 / 10.87 / — | 0.2368 | FAIL(Boreas_freeway_tilt, Boreas_freeway_Z) |
| Boreas_freeway | IEV2_cold | 4.169 (5.157) | 8.494 | 9.79 / 10.87 / — | 0.6094 | — |
| Boreas_skyway | C0 | — | — | — | 0.6067 | — |
| Boreas_skyway | IEV2 | 47.888 (56.976) | 75.216 | 8.55 / 10.87 / — | 0.8571 | — |
| Boreas_skyway | IEV2_noTheta | 929.611 (1647.251) | 1298297.354 | 0.40 / 10.87 / — | 0.5409 | FAIL(Boreas_skyway_tilt, Boreas_skyway_Z) |
| Boreas_skyway | IEV2_cold | 37.874 (47.188) | 62.421 | 8.38 / 10.87 / — | 0.9114 | — |
| CountryRoad1 | C0 | — | — | — | 0.3548 | — |
| CountryRoad1 | IEV2 | 0.526 (0.822) | 1.129 | 11.06 / 9.82 / — | 0.4054 | — |
| CountryRoad1 | IEV2_noTheta | 1915.074 (3077.862) | 2889633.735 | 71.44 / 9.82 / — | 0.3522 | FAIL(CountryRoad1_tilt, CountryRoad1_XY) |
| CountryRoad1 | IEV2_cold | 0.406 (0.821) | 0.793 | 11.16 / 9.82 / — | 0.4155 | — |
| ForestRoad1 | C0 | — | — | — | — | — |
| ForestRoad1 | IEV2 | — | — | 7.24 / 9.81 / — | — | — |
| ForestRoad1 | IEV2_noTheta | — | — | 11.72 / 9.81 / — | — | PASS |
| ForestRoad1 | IEV2_cold | — | — | 8.36 / 9.81 / — | — | — |
| Highway1 | C0 | — | — | — | 0.3356 | — |
| Highway1 | C0_warm | — | — | — | 0.3537 | — |
| Highway1 | IEV2 | 0.570 (2.123) | 1.150 | 11.95 / 9.82 / — | 0.3593 | — |
| Highway1 | IEV2_noTheta | 17190.284 (16475.860) | 17150031.375 | 132.14 / 9.82 / — | 0.2863 | FAIL(Highway1_RPE_t5) |
| InnerCity1 | C0 | — | — | — | 0.4325 | — |
| InnerCity1 | C0_warm | — | — | — | 0.4234 | — |
| InnerCity1 | IEV2 | 3.882 (16.962) | 6.709 | 34.32 / 9.82 / — | 3.0040 | — |
| InnerCity1 | IEV2_noTheta | 174.506 (216.681) | 199033.002 | 3.51 / 9.82 / — | 0.4003 | FAIL(InnerCity1_XY_t5) |
| Suburb1 | C0 | — | — | — | 0.3604 | — |
| Suburb1 | IEV2_cold | 0.501 (0.645) | 0.823 | 6.05 / 9.81 / — | 0.1965 | — |
