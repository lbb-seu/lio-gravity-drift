# BLIND 逐序列判定报告（盲测）

- **主机**: 9950x（容器 `lio-lab`，`/project`）
- **预锁校验**: `verified` (`5ec5d76e54ec9dac5349d824adfec592f04ca63091382a9a36ea6abc2928a1ad`, match=True)
- **B组倾角门限口径**: `drot_t10`
- **总判定（零容忍：任一序列失败即 FAIL）**: **FAIL** (0/3 序列通过)
- **未通过序列**: Boreas_skyway, CountryRoad1, ForestRoad1

## 1. 逐序列判定总表

| 序列 | 组 | 口径 | 外参资格 | 结果 | 未通过门 |
| --- | --- | --- | --- | --- | --- |
| Boreas_skyway | A | A | PASS | **FAIL** | Boreas_skyway_tilt |
| CountryRoad1 | A | A | PASS | **FAIL** | CountryRoad1_XY |
| ForestRoad1 | A | A | FALLBACK(none) | **FAIL** | ForestRoad1_RPE |

## 2. 逐序列逐项门限明细

| 序列 | 组 | 判据 | 实测值 | 阈值 | 结果 | 来源 |
| --- | --- | --- | --- | --- | --- | --- |
| Boreas_skyway | A | Boreas_skyway (A) IEV2 tilt_drift_max <= 1.0 deg | 1.3587 deg | <= 1.0000 deg | **FAIL** | `Boreas_skyway/IEV2/` |
| Boreas_skyway | A | Boreas_skyway (A) IEV2 100m RPE <= 1.05 x C0 | 2.1589 m (0.5384x) | <= 4.2105 m (1.05x) | **PASS** | `Boreas_skyway/{IEV2,C0}/` |
| Boreas_skyway | A | Boreas_skyway (A) IEV2 XY <= 1.10 x C0 | 72.3577 m (0.9382x) | <= 84.8386 m (1.10x) | **PASS** | `Boreas_skyway/{IEV2,C0}/` |
| Boreas_skyway | A | Boreas_skyway (A) IEV2 Z <= 1.00 x C0 | 12.9717 m (0.2007x) | <= 64.6290 m (1.00x) | **PASS** | `Boreas_skyway/{IEV2,C0}/` |
| CountryRoad1 | A | CountryRoad1 (A) IEV2 tilt_drift_max <= 1.0 deg | 0.4850 deg | <= 1.0000 deg | **PASS** | `CountryRoad1/IEV2/` |
| CountryRoad1 | A | CountryRoad1 (A) IEV2 100m RPE <= 1.05 x C0 | 0.2362 m (0.7307x) | <= 0.3394 m (1.05x) | **PASS** | `CountryRoad1/{IEV2,C0}/` |
| CountryRoad1 | A | CountryRoad1 (A) IEV2 XY <= 1.10 x C0 | 16.7627 m (1.2566x) | <= 14.6740 m (1.10x) | **FAIL** | `CountryRoad1/{IEV2,C0}/` |
| CountryRoad1 | A | CountryRoad1 (A) IEV2 Z <= 1.00 x C0 | 1.2177 m (0.0180x) | <= 67.6450 m (1.00x) | **PASS** | `CountryRoad1/{IEV2,C0}/` |
| ForestRoad1 | A | ForestRoad1 IEV2 tilt_drift_max <= 1.0 deg | SKIP_FALLBACK (extrinsic unqualified) | <= 1.0000 deg | SKIP(fallback) | `outputs/blind/judge_prelim/calib/ForestRoad1_eval_cal.json` |
| ForestRoad1 | A | ForestRoad1 (A) IEV2 100m RPE <= 1.05 x C0 | 0.6908 m (1.1438x) | <= 0.6342 m (1.05x) | **FAIL** | `ForestRoad1/{IEV2,C0}/` |
| ForestRoad1 | A | ForestRoad1 (A) IEV2 XY <= 1.10 x C0 | 0.4910 m (0.2875x) | <= 1.8788 m (1.10x) | **PASS** | `ForestRoad1/{IEV2,C0}/` |
| ForestRoad1 | A | ForestRoad1 (A) IEV2 Z <= 1.00 x C0 | 0.7000 m (0.2181x) | <= 3.2093 m (1.00x) | **PASS** | `ForestRoad1/{IEV2,C0}/` |

## 3. 逐序列基准选择（B 组 / <2s 起步取 min(C0, C0_warm)）

| 序列 | 口径 | 指标 | C0 | C0_warm | 选用基准 | 来源 |
| --- | --- | --- | ---: | ---: | ---: | --- |
| Boreas_skyway | A | yaw4dof_z_rmse_m | 64.6290 | — | 64.6290 | `C0` |
| Boreas_skyway | A | yaw4dof_xy_rmse_m | 77.1260 | — | 77.1260 | `C0` |
| Boreas_skyway | A | rpe_100m_m | 4.0100 | — | 4.0100 | `C0` |
| CountryRoad1 | A | yaw4dof_z_rmse_m | 67.6450 | — | 67.6450 | `C0` |
| CountryRoad1 | A | yaw4dof_xy_rmse_m | 13.3400 | — | 13.3400 | `C0` |
| CountryRoad1 | A | rpe_100m_m | 0.3232 | — | 0.3232 | `C0` |
| ForestRoad1 | A | yaw4dof_z_rmse_m | 3.2093 | — | 3.2093 | `C0` |
| ForestRoad1 | A | yaw4dof_xy_rmse_m | 1.7080 | — | 1.7080 | `C0` |
| ForestRoad1 | A | rpe_100m_m | 0.6040 | — | 0.6040 | `C0` |

## 4. 全配置汇总（含只报告项：noTheta、cold）

| 序列 | 配置 | n | Z (m) | XY (m) | 100m RPE (m) | t>=5s Z (m) | t>=5s XY (m) | t>=5s RPE (m) | t>=5s 首段 (m) | tilt_max (°) | tilt_t5 (°) | 运动段 P90 (°) | 运动段 max\|e_W\| (°) | max‖Δrot‖(t≥10s, °) |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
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

## 5. 只报告诊断项（NEES、ŵ_E、100 m |bend_z|、noTheta 旁证）

| 序列 | 配置 | NEES_eval 中位 (均值) | NEES_raw 中位 | ŵ_E 终值模长 / 真值‖ω_E,h‖ / 误差 (°/h) | 100m max\|bend_z\| (m) | noTheta 假设过门 |
| --- | --- | --- | ---: | --- | ---: | --- |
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
