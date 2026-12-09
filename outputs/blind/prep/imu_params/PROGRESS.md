# BLIND-C 进度记录（9950x）

- **任务**：盲测用 IMU 参数表（还原 M300 开发集推导公式，从官方数据手册推导 DMU41 与 ICM-20948，输出配置草案 `configs/blind/imu_params.yaml` 与推导报告 `outputs/blind/prep/imu_params/REPORT.md`）。
- **合规**：全过程未读取任何盲测序列传感器数据或 GT 位姿，未运行任何盲测评估，未修改锁定目录与已有文件。

## 进展流水
- [x] **Step 1**: 检查 `9950x` 容器 `lio-lab` 仓库与 `configs/ie_v2/iev2.yaml`、`configs/blind/matrix.yaml`。
- [x] **Step 2**: 追溯 `scripts/tr/run_tr_batch.py`、`wt_tr/.../ctf_tilt_filter.hpp`、`scripts/ie/judge_ie.py`、`experiments/ieskf-redesign/`、`PRELOCK_TR.md`、`PRELOCK_IE.md`、`PRELOCK_IEV2.md` 及 `git log -p`（最早引入提交 `d5fa7909`），完整还原 M300 5 个参数的公式与 `b_gyr_cov_xy`/`init_sigma_ba_mg=0.51` 物理来源。
- [x] **Step 3**: 通过网络检索核实 iMAR `iNAT-M300`、Silicon Sensing `DMU41`（`dmu41-00-0100-131-rev-3.pdf`）与 TDK InvenSense `ICM-20948`（`DS-000189`）官方手册规格及缺失项。
- [x] **Step 4**: 用 Python 脚本复算三组参数，验证 `m300` 与 `configs/ie_v2/iev2.yaml` 逐项一致（相对误差 `< 7e-4`）。
- [x] **Step 5**: 生成 `configs/blind/imu_params.yaml`（草案）、`outputs/blind/prep/imu_params/REPORT.md` 与本进度文件，并完成自动化校验。
