# T-RO Master Cross-Architecture & Cross-Dataset Evaluation Report

## 1. Architecture-Agnostic Validation on Odyssey (IJRR 2026) — FAST-LIO2 (IESKF) & DLIO (Geometric Observer)

| Seq | Dist (km) | FL2 Base Z (m) | **VAG-FL2 Z (m)** | **Auto-VAG-FL2 Z (m)** | DLIO Base Z (m) | **VAG-DLIO Z (m)** | VAG-DLIO Drop | VAG-DLIO Tilt RMS/End (°) |
|---|---:|---:|---:|---:|---:|---:|---:|---|
| Suburb1 | 4.52 | 101.38 | **1.19** (84.9x) | **0.496** (204.4x) | 101.49 | **1.259** | **80.6x (98.8%)** | 0.65 / 0.40 |
| CountryRoad1 | 8.74 | 64.47 | **2.71** (23.8x) | — | *(exited)* | — | — | — |
| Beltway1 | 1.76 | 7.15 | **0.92** (7.7x) | **0.485** (14.7x) | 12.63 | **1.777** | **7.1x (85.9%)** | 0.50 / 0.48 |
| ForestRoad1 | 1.62 | 3.07 | **0.83** (3.7x) | — | 3.02 | **0.805** | **3.8x (73.4%)** | 0.49 / 0.28 |
| InnerCity1 | 1.26 | 3.06 | **0.75** (4.1x) | — | 5.21 | **0.951** | **5.5x (81.8%)** | 0.46 / 0.42 |
| ParkingGarage1 | 0.60 | 0.45 | **0.22** (2.0x) | **0.363** (1.2x) | 0.47 | **0.142** | **3.3x (69.8%)** | 0.52 / 0.36 |

## 2. Bunker Real Vehicle — Zero-Manual-Param Self-Calibrating VAG-FAST-LIO2

| Bag | Dist (km) | Baseline Z (m) | VAG Raw 0° Z (m) | **Auto-VAG (Zero Manual Param) Z (m)** | Manual -0.82° VAG Z (m) |
|---|---:|---:|---:|---:|---:|
| 20260720_151037 | 8.00 | 655.67 | 40.55 | **14.665** (44.7x) | 5.515 (118.9x) |
| 20260719_230230_15 | 1.48 | 58.64 | 6.78 | **6.780** (8.6x) | 0.114 (514.4x) |
| 20260720_092125_104 | 1.04 | 4.75 | 5.04 | **0.348** (13.6x) | 0.696 (6.8x) |
