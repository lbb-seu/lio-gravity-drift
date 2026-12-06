# Odyssey Highway runs (2026-12-04) — frozen configs, single run each, rate 1.3x, m300 IMU

GT: Highway1 official lidar_poses_ref; HighwayTunnel2 rebuilt from refsys (devkit logic, paper-odyssey/gt_reconstructed; check vs official on Highway1: <=7.7 cm / 0.07 deg).
Configs: baseline paper-odyssey/configs/fastlio2_odyssey.yaml; VAG paper-online/configs/vag_v2_lam050.yaml (md5 4e872fdd...); Auto paper-online/configs/vag_auto_odyssey.yaml (md5 b2101bdc...).

| seq | algo | origin-aligned APE | SE3 ATE | 4DoF Z RMSE | Z end | 4DoF XY | tilt end (deg) |
|---|---|---:|---:|---:|---:|---:|---:|
| Highway1 (12.05 km) | KISS-ICP | 900.9 | 119.4 | 487.0 | -1322.9 | 66.4 | 20.15 |
| | FAST-LIO2 | 655.7 | 72.9 | 381.7 | -1044.9 | 22.6 | 16.83 |
| | VAG v2_lam050 | 57.5 | 24.0 | 2.64 | -7.4 | 24.0 | 0.60 |
| | Auto-VAG | 51.8 | 18.7 | 10.15 | -24.1 | 18.8 | 0.64 |
| HighwayTunnel2 (19.46 km) | KISS-ICP | 1509.8 | 239.9 | 1058.0 | -3234.4 | 239.5 | 29.10 |
| | FAST-LIO2 | 1277.1 | 111.8 | 924.3 | -2808.4 | 119.5 | 22.29 |
| | VAG v2_lam050 | 556.5 | 140.8 | 5.95 | +12.5 | 140.7 | 1.00 |
| | Auto-VAG | 435.0 | 110.9 | 42.4 | +126.8 | 110.4 | 0.48 |

Official Table 3 APE: Highway1 KISS 818.98 / RKO-LIO 518.07; HighwayTunnel2 KISS 1136.33 / RKO-LIO 590.45.

> **修订（2026-12-06，评测外参口径）**：原结论（未修正真值）上表中 `SE3 ATE`、`4DoF Z RMSE`、`Z end`、`4DoF XY` 仅依赖位置，对评测外参不变，VAG 在 4-DoF Z 上的量级优势不变；`origin-aligned APE` 与 `tilt end` 受外参口径影响，因 Highway1 / HighwayTunnel2 属测试集，当前未重算，待冻结评测时按冻结外参算子（final，见 experiments/eval-calibration/README.md）逐序列标定后重算。原因：原评测未对 Odyssey 真值施加逐序列外参 `ΔR_eval`。

## Official-style metrics vs Odyssey Table 3 (2026-12-04)
Ours computed with paper-highway/official_metrics_ours.json (script: scratch official_metrics.py): APE = no alignment (both start at identity), RPE = consecutive 100 m segments translation RMSE, KITTI = mean translational % over 100..800 m.
Convention check: our KISS-ICP vs official KISS on Beltway1 RPE/KITTI 1.16/1.05 vs 1.13/1.05.
Finding: 未修正外参口径下的 100 m RPE 升高，是外参伪影与真实闭环代价的叠加；原"VAG 在全部 Odyssey 序列上恶化 100 m RPE"结论作废。按冻结外参（final，见 `experiments/eval-calibration/README.md`）修正后，开发集 Beltway1 上 VAG 不劣于/略优于 C0（C0_base 0.380 m → L050 0.359 m，配对差 L050 − C0_base = −0.022 ± 0.005 m，−5.7%，3 次重复，`outputs/eval_fix/reeval_final_by_config.json`）；ParkingGarage1 上 C0_base 0.310 m → L050 0.722 m（配对差 +0.412 ± 0.001 m，3 次重复，`outputs/eval_fix/reeval_final_by_config.json`），受真值姿态不一致影响只报告、不下结论（`outputs/eval_fix/pgcal/pgcal.json`）；测试集（Highway1、HighwayTunnel2、InnerCity1）的 RPE/APE 数值待冻结评测，其中 HighwayTunnel2 的 1.49 m 含开阔段失控造成的真实退化（见 `experiments/vag-xy-degradation/REPORT.md`）。No published LIO-SAM numbers on Odyssey found.

> **修订（2026-12-06，评测外参口径）**：原结论（未修正真值）称 VAG 在全部 Odyssey 序列上恶化 100 m RPE（未修正口径：Beltway1 0.577→0.690 m、ParkingGarage1 0.282→0.667 m、HT2 0.64→1.49 m、Highway1 0.53→0.91 m、InnerCity1 0.44→0.95 m），该结论作废；按冻结外参（final，见 experiments/eval-calibration/README.md）修正后，Beltway1 上 VAG 100 m RPE 为 0.359 m，不劣于/略优于 C0_base 的 0.380 m（配对差 L050 − C0_base = −0.022 ± 0.005 m，−5.7%，3 次重复，`outputs/eval_fix/reeval_final_by_config.json`），PG1 为 C0_base 0.310 m → L050 0.722 m（配对差 +0.412 ± 0.001 m，3 次重复，受真值姿态不一致影响只报告、不下结论，`outputs/eval_fix/pgcal/pgcal.json`），HT2 的 1.49 m 含开阔段失控造成的真实退化，测试集数值待冻结评测。原因：原评测未对 Odyssey 真值施加逐序列冻结外参 `ΔR_eval`（Beltway1 RPY +0.04/−0.32/+0.23°、PG1 +0.05/−0.32/+0.30°），未修正真值的俯仰偏置引入每 100 m 约 0.5 m 的竖直 RPE 伪影，且 C0 漂移部分抵消了该伪影（`outputs/e5/STEP1_CRITERION.md`）。
