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

## Official-style metrics vs Odyssey Table 3 (2026-12-04)
Ours computed with paper-highway/official_metrics_ours.json (script: scratch official_metrics.py): APE = no alignment (both start at identity), RPE = consecutive 100 m segments translation RMSE, KITTI = mean translational % over 100..800 m.
Convention check: our KISS-ICP vs official KISS on Beltway1 RPE/KITTI 1.16/1.05 vs 1.13/1.05.
Finding: VAG improves APE/Z but WORSENS 100 m RPE vs FAST-LIO2 on every sequence (e.g. HT2 0.64->1.49, Highway1 0.53->0.91, InnerCity1 0.44->0.95, ParkingGarage1 0.28->0.67). No published LIO-SAM numbers on Odyssey found.
