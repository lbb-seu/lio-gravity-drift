# IE 判定报告（PRELOCK_IE.md 锁定口径）

- **主机**: 9950x（容器 `lio-lab`，`/project`）
- **预锁校验**: `a62f4b2b3cfa7dcaf4cccd714407703d420772d4476b39bc2aa7d2c03641e12b` (match=True)
- **二进制**: `071f2509f518cd952b8e5ffe30a305c27b2f4d77dacc6b5b9dbfa511992e8687  /project/ws_ie/devel/lib/fast_lio/fastlio_mapping`
- **总判定**: **FAIL** | **结论**: **IE 原型不成立**
- **未通过项**: P0_C0_M_XY, P0_VF_M_XY, G2_NEES, G4_RPE

## 判定表

| 组 | 判据 | 实测值 | 阈值 | 结果 | 来源 |
| --- | --- | --- | --- | --- | --- |
| P0 | 离线单测（雅可比差分 < 1e-6 + 关闭路径逐位一致） | max_jac=1.05e-09, bit_id=True | < 1e-6 & bit_id=True | **PASS** | `outputs/ie/unit_test_results.json` |
| P0 | C0_M vs main(VS-4) C0 Z | 7.3887 vs 7.3203 (0.93%) | <= 3.00% | **PASS** | `outputs/ie/C0_M/, outputs/vs4/verdict.json` |
| P0 | C0_M vs main(VS-4) C0 XY | 0.6773 vs 0.6567 (3.15%) | <= 3.00% | **FAIL** | `outputs/ie/C0_M/, outputs/vs4/verdict.json` |
| P0 | VF_M vs main(VS-4) V7 Z | 0.9757 vs 0.9730 (0.27%) | <= 3.00% | **PASS** | `outputs/ie/VF_M/, outputs/vs4/verdict.json` |
| P0 | VF_M vs main(VS-4) V7 XY | 0.6903 vs 0.6550 (5.39%) | <= 3.00% | **FAIL** | `outputs/ie/VF_M/, outputs/vs4/verdict.json` |
| P0 | C0_PG vs main(VS-4) C0_PG Z | 0.4537 vs 0.4533 (0.07%) | <= 3.00% | **PASS** | `outputs/ie/C0_PG/, outputs/vs4/verdict.json` |
| P0 | C0_PG vs main(VS-4) C0_PG XY | 0.2050 vs 0.2050 (0.00%) | <= 3.00% | **PASS** | `outputs/ie/C0_PG/, outputs/vs4/verdict.json` |
| P0 | VF_PG vs main(VS-4) V7_PG Z | 0.4480 vs 0.4480 (0.00%) | <= 3.00% | **PASS** | `outputs/ie/VF_PG/, outputs/vs4/verdict.json` |
| P0 | VF_PG vs main(VS-4) V7_PG XY | 0.2060 vs 0.2060 (0.00%) | <= 3.00% | **PASS** | `outputs/ie/VF_PG/, outputs/vs4/verdict.json` |
| G1 | Beltway1-M IE Z <= 1.30 m | 0.5573 m | <= 1.3000 m | **PASS** | `outputs/ie/IE_M/` |
| G1 | Beltway1-M IE tilt_drift_max <= 1.0 deg | 0.2340 deg | <= 1.0000 deg | **PASS** | `outputs/ie/IE_M/` |
| G1 | Beltway1-M IE RPE <= 1.05 x C0 | 0.3358 m (0.8950x) | <= 0.3940 m (1.05x) | **PASS** | `outputs/ie/{IE_M,C0_M}/` |
| G1 | Beltway1-M IE XY <= 1.10 x C0 | 0.6683 m (0.9867x) | <= 0.7451 m (1.10x) | **PASS** | `outputs/ie/{IE_M,C0_M}/` |
| G1 | Beltway1-M IE NEES median in [0.5, 2.0] | med=0.7299 (mean=1.2199) | [0.5, 2.0] | **PASS** | `outputs/ie/IE_M/*/ie_diag.csv` |
| G2 | Beltway1-E IE moving tilt P90 mean <= 0.6 deg | 0.2227 deg | <= 0.6000 deg | **PASS** | `outputs/ie/IE_E/` |
| G2 | Beltway1-E IE Z mean <= 1.5 m | 0.7074 m | <= 1.5000 m | **PASS** | `outputs/ie/IE_E/` |
| G2 | Beltway1-E IE NEES median in [0.5, 2.0] | med=2.0102 (mean=2.0158) | [0.5, 2.0] | **FAIL** | `outputs/ie/IE_E/*/ie_diag.csv` |
| G4 | PG1-M IE max||drot||(t>=10s) <= 1.0 deg | 0.0276 deg | <= 1.0000 deg | **PASS** | `outputs/ie/IE_PG/` |
| G4 | PG1-M IE Z <= 1.05 x C0_PG | 0.4277 m (0.9427x) | <= 0.4764 m (1.05x) | **PASS** | `outputs/ie/{IE_PG,C0_PG}/` |
| G4 | PG1-M IE RPE <= 1.15 x C0_PG | 1.0058 m (3.2733x) | <= 0.3534 m (1.15x) | **FAIL** | `outputs/ie/{IE_PG,C0_PG}/` |

## 各配置汇总（ws_ie 单一构建，同批交错）

| 配置 | 序列 | n | Z (m) | XY (m) | 100m RPE (m) | tilt_drift_max (°) | 运动段 P90 (°) | NEES 中位 (均值) | max‖Δrot‖(t≥10s, °) |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | --- | ---: |
| C0_M | Beltway1 | 3 | 7.3887 | 0.6773 | 0.3752 | 2.716 | 2.579 | — | 0.0783 |
| VF_M | Beltway1 | 3 | 0.9757 | 0.6903 | 0.3772 | 0.364 | 0.215 | — | 0.0588 |
| IE_M | Beltway1 | 3 | 0.5573 | 0.6683 | 0.3358 | 0.234 | 0.157 | 0.730 (1.220) | 0.0127 |
| IE_noTheta_M | Beltway1 | 3 | 7.2040 | 0.6207 | 0.3729 | 2.679 | 2.525 | 427.418 (634.707) | 0.0362 |
| IE_level_M | Beltway1 | 1 | 0.5710 | 0.6200 | 0.3336 | 0.235 | 0.166 | 1.122 (1.531) | 0.0130 |
| C0_PG | ParkingGarage1 | 3 | 0.4537 | 0.2050 | 0.3073 | 1.173 | 2.864 | — | 0.0988 |
| VF_PG | ParkingGarage1 | 3 | 0.4480 | 0.2060 | 0.2971 | 0.893 | 2.973 | — | 0.0950 |
| IE_PG | ParkingGarage1 | 3 | 0.4277 | 0.0840 | 1.0058 | 3.819 | 0.976 | 10.117 (30.999) | 0.0276 |
| C0_E | Beltway1 | 5 | 6.5820 | 0.6766 | 0.3722 | 2.735 | 2.488 | — | 0.0811 |
| VF_E | Beltway1 | 5 | 3.3402 | 0.6928 | 0.4446 | 1.142 | 0.610 | — | 0.0776 |
| IE_E | Beltway1 | 5 | 0.7074 | 0.6370 | 0.3351 | 0.591 | 0.223 | 2.010 (2.016) | 0.0223 |
| IE_noTheta_E | Beltway1 | 5 | 6.3006 | 0.6158 | 0.3702 | 2.693 | 2.432 | 457.406 (615.401) | 0.0493 |

## Beltway1-E 逐种子对比（Z / 运动段倾角 P90 / NEES 中位）

| Seed | C0 Z / P90 | VF Z / P90 | IE Z / P90 / NEES_med | IE_noTheta Z / P90 / NEES_med |
| --- | --- | --- | --- | --- |
| 11 | 7.624m / 2.506° | 1.889m / 0.725° | 0.966m / 0.285° / 3.242 | 7.283m / 2.447° / 405.736 |
| 22 | 5.457m / 2.421° | 3.622m / 0.543° | 0.356m / 0.159° / 0.640 | 5.151m / 2.317° / 448.136 |
| 33 | 4.874m / 2.221° | 4.892m / 0.671° | 0.452m / 0.171° / 0.895 | 4.665m / 2.184° / 367.279 |
| 44 | 7.299m / 2.474° | 2.328m / 0.465° | 0.836m / 0.251° / 3.123 | 7.122m / 2.452° / 402.048 |
| 55 | 7.656m / 2.816° | 3.970m / 0.644° | 0.927m / 0.247° / 2.150 | 7.282m / 2.759° / 663.830 |

## G3 相对 VF 与消融对比（只报告）

- **Beltway1-M**：IE Z=`0.5573 m` vs VF `0.9757 m` vs IE_noTheta `7.2040 m` vs IE_level `0.5710 m`；IE tilt_max=`0.234°` (P90=`0.157°`) vs VF `0.364°` (`0.215°`) vs IE_noTheta `2.679°` (`2.525°`) vs IE_level `0.235°` (`0.166°`)。
- **Beltway1-E**：IE Z=`0.7074 m` vs VF `3.3402 m` vs IE_noTheta `6.3006 m`；IE P90=`0.223°` vs VF `0.610°` vs IE_noTheta `2.432°`；IE 全面优于 VF=True，全面优于 IE_noTheta=True。

## 噪声单位与参数说明（PRELOCK_IE §4, §6, §8）

- **连续谱离散化**：IE 在 `UndistortPcl_ie` 中按 `Q_ikfom = Q_c / dt`（`Q_Θ,ikfom = q_Θ·‖v‖ / dt`，`‖v‖ < 0.05 m/s` 时置 0），抵消 `esekfom::predict` 中的 `dt²` 乘法；原版 C0 在 250 Hz（`dt = 0.004 s`）下 `gyr_cov=0.1, acc_cov=0.1, b_gyr_cov=1e-4, b_acc_cov=1e-4` 等效连续谱为 `Q_c,eff = Q_C0 · dt = [4e-4, 4e-4, 4e-7, 4e-7]`。
- **q_Θ 锁定值**：`q_Θ = 2.5e-3 deg²/m = 7.6154e-7 rad²/m`。m300 下 `σ_ng² + σ_bg,0²·τ_g = 5.43e-9 rad²/s`，E 场景为 `2.45e-7 rad²/s`；巡航 `v = 10 m/s` 时 `q_Θ·v = 7.62e-6 rad²/s`，分别为 m300 的 `1402×`、E 场景的 `31×`（均 `≥ 10×`），且将 62 °/h 地图漂移向 `b_g` 的泄漏压至 `< 1%`。
- **地球自转下限**：不显式建模 `ω_ie`；M 场景水平 `b_gyr_cov_xy = 1.4e-12 rad²/s³`（追踪时间常数 ~58 s，5 s 重力闭环下姿态滞后 < 0.04°），E 场景固有 `2(3°/h)²/300 = 1.41e-12` 已自然覆盖。
- **上游 IKFoM Bug 修复**：`esekfom.hpp:312` 原版 `scalar_type(1/2)` 为整除 `0`，导致 `F_x1` 对 SO(3) 协方差退化为 `I_3` 而未随角速度旋转；IE 专用 `predict_ie` 改为 `scalar_type(0.5)`，原版 `predict` 保持不动以确保关闭路径逐位一致。
