# BLIND-D 进度记录（9950x）

- **任务**：盲测批量运行器（`scripts/blind/run_blind_batch.py`）、盲测配置矩阵（`configs/blind/matrix.yaml`）与盲测判定脚本（`scripts/blind/judge_blind.py`）。
- **合规**：仅编写脚本与配置并做离线自测（`--dry-run` 与开发集 Beltway1-M / PG1 复现），不运行任何盲测序列，不读取任何盲测 GT 位姿。

## 进展流水
- [x] **Step 1**: 审阅模板脚本（`run_iev2_batch.py`、`judge_ie_v2.py`、`run_final_batch.py`、`eval_final.py`、`eval-calibration/README.md`、`blind_inventory/inventory.json`），核验冻结二进制 sha256 = `677924b5b53ac78db87c568ee9c26d4e10f71d841fe93d6898ce2b5ebc093b3d`。
- [x] **Step 2**: 生成数据驱动盲测矩阵 `configs/blind/matrix.yaml`（17 条序列，基线 160 次运行，`Boreas_freeway` 置于每轮最前，引用 `configs/blind/imu_params.yaml`）。
- [x] **Step 3**: 编写 `scripts/blind/run_blind_batch.py`（`slot.sh` 调度、二进制/预锁最后一行 sha 校验、动态加载 IMU 参数、Stage-0 无 GT 健康检查）。
- [x] **Step 4**: 编写 `scripts/blind/judge_blind.py`（逐序列零容忍判定、B 组 `min(C0, C0_warm)` 与 `t>=5s` 切片、Odyssey `final` 外参与兜底规则、Boreas/NC 外参适配）。
- [x] **Step 5**: 完成 `--dry-run`（160 作业、冻结二进制 sha 匹配）与 `--selftest-dev`（Beltway1-M/PG1 9 组汇总与 `outputs/ie_v2/judge/verdict_summary.md` 误差 `0.0`），并写出 `outputs/blind/prep/batch/REPORT.md`。
