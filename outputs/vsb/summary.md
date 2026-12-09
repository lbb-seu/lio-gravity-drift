# VS-B 开发集基线对比汇总（9950x）

- **评测口径**：`scripts/odyssey/eval_odyssey.py --gt-cal odyssey` + `scripts/step1/metrics_step1.py --gt-cal odyssey`
- **开发集序列**：`Beltway1`、`ParkingGarage1`（各配置 3 次重复，下表为 3 次均值 ± 标准差）

## 1. 基线指标对比表

### Beltway1

| 配置 | 4-DoF Z (m) | 4-DoF XY (m) | 100m RPE (m) | KITTI (%) | tilt_drift_max (deg) | 数据来源 |
|---|---:|---:|---:|---:|---:|---|
| C0 (FAST-LIO2 online-g, step1) | 7.115 ± 0.044 | 0.585 ± 0.008 | 0.380 ± 0.001 | 0.524 ± 0.003 | 2.668 ± 0.013 | `outputs/eval_fix/reeval_final_by_config.json` (`step1/C0_base/Beltway1`), `outputs/eval_fix/reeval_final_summary.csv` |
| G0 (FAST-LIO2 lock_g, ws_e1 + C3_lockg.yaml) | 7.062 ± 0.019 | 0.564 ± 0.019 | 0.377 ± 0.001 | 0.523 ± 0.001 | 2.642 ± 0.008 | `outputs/vsb/G0_Beltway1/rep{1..3}/{eval,official_metrics}.json` |
| RKO-LIO default (v0.4.3, ws_rko/venv) | 3.482 ± 0.000 | 0.484 ± 0.000 | 0.362 ± 0.000 | 0.330 ± 0.000 | 1.446 ± 0.000 | `outputs/vsb/rko_default_Beltway1/rep{1..3}/{eval,official_metrics}.json` |
| step1 L050 (VAG alpha=0.15, w=0.50) | 0.951 ± 0.035 | 0.629 ± 0.011 | 0.358 ± 0.004 | 0.243 ± 0.003 | 0.538 ± 0.000 | `outputs/eval_fix/reeval_final_by_config.json` (`step1/L050/Beltway1`), `outputs/eval_fix/reeval_final_summary.csv` |

### ParkingGarage1

| 配置 | 4-DoF Z (m) | 4-DoF XY (m) | 100m RPE (m) | KITTI (%) | tilt_drift_max (deg) | 数据来源 |
|---|---:|---:|---:|---:|---:|---|
| C0 (FAST-LIO2 online-g, step1) | 0.451 ± 0.001 | 0.204 ± 0.000 | 0.309 ± 0.001 | 0.146 ± 0.000 | 1.179 ± 0.001 | `outputs/eval_fix/reeval_final_by_config.json` (`step1/C0_base/ParkingGarage1`), `outputs/eval_fix/reeval_final_summary.csv` |
| G0 (FAST-LIO2 lock_g, ws_e1 + C3_lockg.yaml) | 0.451 ± 0.000 | 0.211 ± 0.000 | 0.310 ± 0.000 | 0.153 ± 0.000 | 1.179 ± 0.003 | `outputs/vsb/G0_ParkingGarage1/rep{1..3}/{eval,official_metrics}.json` |
| RKO-LIO default (v0.4.3, ws_rko/venv) | 0.247 ± 0.000 | 0.100 ± 0.000 | 0.332 ± 0.000 | 0.185 ± 0.000 | 1.339 ± 0.000 | `outputs/vsb/rko_default_ParkingGarage1/rep{1..3}/{eval,official_metrics}.json` |
| step1 L050 (VAG alpha=0.15, w=0.50) | 0.226 ± 0.006 | 0.085 ± 0.001 | 0.722 ± 0.001 | 0.182 ± 0.003 | 3.594 ± 0.010 | `outputs/eval_fix/reeval_final_by_config.json` (`step1/L050/ParkingGarage1`), `outputs/eval_fix/reeval_final_summary.csv` |

## 2. arXiv:2609.13675 (`jiejie567/rethink-lio-gravity`) 等价性判断

- **Online gravity (23D) vs C0 (`configs/step1/C0_base.yaml`)**：**等价**（标准 23D FAST-LIO2，在线估计 `g ∈ S^2` 与 `ba`，`extrinsic_est_en=false`，标称 `b_acc_cov=1e-4`；仅论文评测用前缀 SE(3) 对齐而非 Odyssey 4-DoF/t0）。
- **Fixed gravity (`FixG`, 21D) vs G0 (`configs/step1/C3_lockg.yaml`)**：**不完全等价**，存在两处差异（本次不另跑）：
  1. **状态实现**：2609.13675 在编译期将重力从状态流形彻底移除（23D→21D 独立二进制）；我们的 G0（`ws_e1`, `lock_gravity=true`）保留 23D 状态，在更新前后重置 `x.grav=g_init` 并将协方差重力行列清零、对角钳制为 `1e-10`。
  2. **加速度计偏置噪声**：2609.13675 标称 `FixG` 维持 `b_acc_cov=1e-4`（另在 `exp_tuning_tightba.yaml` 单独测试紧缩）；我们的 G0（`C3_lockg.yaml`）将 `b_acc_cov` 降至 `1e-6`。

## 3. 运行健康状况

| 配置 | 序列 | rep | coverage (%) | n_assoc / n_gt | gt_cal | 来源文件 |
|---|---|---:|---:|---:|---|---|
| G0 | Beltway1 | rep1 | 99.8 | 2297 / 2301 | odyssey | `outputs/vsb/G0_Beltway1/rep1/eval.json` |
| G0 | Beltway1 | rep2 | 99.8 | 2297 / 2301 | odyssey | `outputs/vsb/G0_Beltway1/rep2/eval.json` |
| G0 | Beltway1 | rep3 | 99.8 | 2297 / 2301 | odyssey | `outputs/vsb/G0_Beltway1/rep3/eval.json` |
| rko_default | Beltway1 | rep1 | 100.0 | 2300 / 2301 | odyssey | `outputs/vsb/rko_default_Beltway1/rep1/eval.json` |
| rko_default | Beltway1 | rep2 | 100.0 | 2300 / 2301 | odyssey | `outputs/vsb/rko_default_Beltway1/rep2/eval.json` |
| rko_default | Beltway1 | rep3 | 100.0 | 2300 / 2301 | odyssey | `outputs/vsb/rko_default_Beltway1/rep3/eval.json` |
| G0 | ParkingGarage1 | rep1 | 99.8 | 2235 / 2239 | odyssey | `outputs/vsb/G0_ParkingGarage1/rep1/eval.json` |
| G0 | ParkingGarage1 | rep2 | 99.8 | 2235 / 2239 | odyssey | `outputs/vsb/G0_ParkingGarage1/rep2/eval.json` |
| G0 | ParkingGarage1 | rep3 | 99.8 | 2235 / 2239 | odyssey | `outputs/vsb/G0_ParkingGarage1/rep3/eval.json` |
| rko_default | ParkingGarage1 | rep1 | 100.0 | 2238 / 2239 | odyssey | `outputs/vsb/rko_default_ParkingGarage1/rep1/eval.json` |
| rko_default | ParkingGarage1 | rep2 | 100.0 | 2238 / 2239 | odyssey | `outputs/vsb/rko_default_ParkingGarage1/rep2/eval.json` |
| rko_default | ParkingGarage1 | rep3 | 100.0 | 2238 / 2239 | odyssey | `outputs/vsb/rko_default_ParkingGarage1/rep3/eval.json` |
