# BLIND-D 准备报告：盲测批量运行器、配置矩阵与判定脚本（9950x）

- **主机与路径**：`9950x`（容器 `lio-lab`，`/project`）
- **冻结二进制**：`/project/ws_iev2/devel/lib/fast_lio/fastlio_mapping`
  - sha256：`677924b5b53ac78db87c568ee9c26d4e10f71d841fe93d6898ce2b5ebc093b3d`（校验 `match=True`）
- **盲测零泄漏合规**：未运行任何盲测序列、未读取任何盲测 GT 位姿、未修改任何模板或冻结目录文件（`wt_iev2/`、`ws_*`、`configs/ie_v2/`、`scripts/ie_v2/`、`scripts/final/`）。

---

## 1. 产出清单

| 产物 | 作用 | 说明 |
|---|---|---|
| `configs/blind/matrix.yaml` | 盲测数据驱动矩阵 | 17 条序列（A/B/C/D 组）、纬度、IMU 参数组引用、传感器配置、运行轮次顺序 |
| `scripts/blind/run_blind_batch.py` | 盲测批量运行器 | 复制并改造自 `scripts/ie_v2/run_iev2_batch.py`；读取 `matrix.yaml` 与 `configs/blind/imu_params.yaml` |
| `scripts/blind/judge_blind.py` | 盲测逐序列判定脚本 | 复制并改造自 `scripts/ie_v2/judge_ie_v2.py` 与 `scripts/final/eval_final.py` |
| `outputs/blind/prep/batch/dry_run_manifest.json` | `--dry-run` 自测清单 | 完整 160 个作业清单、端口、叠加计划与依赖检查状态 |
| `outputs/blind/prep/batch/selftest_judge/` | 开发集复现自测产出 | `verdict.json` 与 `verdict_summary.md`（指向 `outputs/ie_v2/` 只读校验） |
| `outputs/blind/prep/batch/PROGRESS.md` | 逐步进度记录 | 记录各阶段完成状态 |

---

## 2. 盲测矩阵与运行器设计（`matrix.yaml` + `run_blind_batch.py`）

### 2.1 作业规模与分组（基线共 160 次运行）
- **A 组（静止起步，4 条 × 10 = 40 次）**：`Boreas_freeway`（`boreas-2025-07-18-16-24`）、`Boreas_skyway`（`boreas-2024-12-04-11-45`）、`CountryRoad1`、`ForestRoad1`；配置 `C0` ×3、`IEV2` ×3、`IEV2_noTheta` ×3、`IEV2_cold` ×1。
- **B 组（温启动，2 条 × 12 = 24 次）**：`Highway1`（`configs/ie_v2_blind/Highway1_warm.yaml`）、`InnerCity1`（`configs/ie_v2_blind/InnerCity1_warm.yaml`）；配置 `C0` ×3、`C0_warm` ×3、`IEV2` ×3、`IEV2_noTheta` ×3。
- **C 组（Newer College，10 条 × 9 = 90 次）**：`cloister`、`math-hard`、`math-medium`、`mine-easy`、`mine-medium`、`mine-hard`、`park`、`quad-easy`、`quad-medium`、`quad-hard`，视图约定 `/mnt/nvme/newer_college_view/<seq>/`、传感器配置 `configs/blind/nc_c0.yaml`；默认 `C0`/`IEV2`/`IEV2_noTheta` 各 ×3。预留 `eval_protocol` 与 `warm_cfg` 字段：待 BLIND-B 与盲测预锁确定起步静止 `< 2 s` 序列后，在 `matrix.yaml` 中将对应序列切换为 `eval_protocol: B` 并增加 `C0_warm: 3` 与 `warm_cfg`。
- **D 组（压力测试，1 条 × 6 = 6 次）**：`Suburb1`；配置 `C0` ×3、`IEV2_cold` ×3（仅报告、不纳入通过门）。

### 2.2 覆盖层、调度与校验机制
- **纬度来源**：Odyssey 取 `outputs/paper/blind_inventory/inventory.json` 首个 GNSS 定位点纬度（`CountryRoad1=49.2576`、`ForestRoad1=49.2821`、`Highway1=49.2187`、`InnerCity1=49.2301`、`Suburb1=49.2767`）；Boreas 取 `43.70`；Newer College 取 `51.75`。
- **IMU 参数组**：Odyssey 用 `m300`，Boreas 用 `dmu41`，Newer College 用 `icm20948`；`matrix.yaml` 与 `run_blind_batch.py` 仅引用 `configs/blind/imu_params.yaml`（由 BLIND-C 生成），不硬编码任何数值。
- **传感器底图**：Odyssey 用 `configs/ie_v2/c0_ie.yaml`，Boreas 用 `configs/final/c0_boreas.yaml`，Newer College 用 `configs/blind/nc_c0.yaml`；运行时叠入 `vag/enable=false`、各配置对应 `ie` 段与 `warm_bg` / `cold_start` / `diag_log_file`。
- **交错运行顺序**：按 `rep=1 -> rep=2 -> rep=3` 同批交错（`rep1`: 56 次，`rep2`: 52 次，`rep3`: 52 次），且 `Boreas_freeway`（3224.36 s）在每一轮的**最前面**（索引 `1`、`57`、`109`）。
- **前置校验与健康检查**：
  - 校验冻结二进制 sha256（`677924b5...`）；
  - 校验盲测 PRELOCK sha256（取 `.sha256` 文件**最后一行**首个字段）；未写预锁时默认拒绝实跑（除非显式 `--allow-no-prelock`）；
  - 统一通过 `/project/scripts/common/slot.sh` 调度（默认 `SLOT_MAX=2`）；
  - 批量运行期间**只做 Stage-0 级管线健康检查**（`rc`、`offline`、`pump_timeouts==0`、`eff_rate`、基于 `metadata/lidar_timestamps.txt` 帧数的覆盖率 `>=99.5%`、`trajectory.tum` 与 `ie_diag.csv` 全有限、零 `loop back` 与残留进程），绝不读取 GT 位姿。

---

## 3. 判定脚本设计（`judge_blind.py`）

- **逐序列零容忍判定**：每条 A/B/C 组序列单独与同批 `C0` 比较（B 组与 `<2 s` 起步序列逐指标取 `min(C0, C0_warm)`），禁止跨序列平均掩盖单条失败；任一序列任一硬门失败则总判定为 `FAIL`。
  1. `tilt <= 1.0°`（A 组用全段 `tilt_drift_max_deg`；B 组提供 `--b-tilt-gate {drot_t10,tilt_t5,tilt_full}`，默认 `drot_t10` 即 `t>=10s` `max||Δrot|| <= 1.0°`，与 `PRELOCK_IEV2.md` G4 口径一致，同时在报告中全部列出全段 `tilt_drift_max` 与 `t>=5s` `tilt_t5` 供盲测预锁确认）；
  2. `100 m RPE`：A 组 `<= 1.05 × C0`；B 组及 `<2 s` 起步序列取 `t >= 5 s` 切片，`<= 1.15 × base` 且首段 `0–100 m <= 2.00 × base`；
  3. `XY <= 1.10 × base`（B 组取 `t >= 5 s` 切片，全段同步报告）；
  4. `Z <= 1.00 × base`（B 组取 `t >= 5 s` 切片，全段同步报告）。
- **只报告、不判定**：`IEV2_noTheta`（含假设过门旁证）、`IEV2_cold`（A 组 1 次及 D 组 `Suburb1` 3 次）、`NEES`（`eval` 与 `raw`）、`ŵ_E`（终值模长与 `Ω_E cosφ` 对照）、`100 m |bend_z|`。
- **评测外参**：
  - Odyssey 序列调用 `scripts/odyssey/calib_gt_extrinsic.py --version final`；若 `qualified == false`，严格执行 `experiments/eval-calibration/README.md` 兜底规则（`gt_cal=none`，仅报告外参不变的 4-DoF Z/XY、SE(3) ATE 与原始 RPE，屏蔽校准后局部姿态/倾角门限）；
  - Boreas 沿用 VAG-final 口径（`gt_cal=none` + `gravity_up.txt`）；
  - Newer College 读取 BLIND-B 官方外参（或视图内已对齐参考系）。

---

## 4. 自测结果（全部实测通过）

### 4.1 `run_blind_batch.py --dry-run`
- **作业总数**：`160`（`A=40, B=24, C=90, D=6`；`boreas=20, odyssey=50, newer_college=90`；`C0=51, C0_warm=6, IEV2=48, IEV2_noTheta=48, IEV2_cold=7`；`rep1=56, rep2=52, rep3=52`）。
- **轮次首项**：`rep1` #1、`rep2` #57、`rep3` #109 均为 `Boreas_freeway`。
- **二进制校验**：`match=True`（`677924b5b53ac78db87c568ee9c26d4e10f71d841fe93d6898ce2b5ebc093b3d`）。
- **待其他子任务就绪项**：`prelock`（pending）、`configs/blind/imu_params.yaml`（BLIND-C）、`configs/blind/nc_c0.yaml` 与 `/mnt/nvme/newer_college_view/`（BLIND-B）、`/mnt/sata/datasets/boreas-rt-view/boreas-{2024-12-04-11-45,2025-07-18-16-24}`（BLIND-A）。

### 4.2 `judge_blind.py --selftest-dev`（开发集 `outputs/ie_v2/` 只读复现）
- **测试命令**：`python3 /project/scripts/blind/judge_blind.py --selftest-dev --in-root /project/outputs/ie_v2 --out-dir /project/outputs/blind/prep/batch/selftest_judge`
- **判定结果**：**PASS**（`2/2` 序列通过：`Beltway1_M` 按 A 组口径 PASS，`ParkingGarage1` 按 B 组口径 PASS）。
- **与 `outputs/ie_v2/judge/verdict.json` / `verdict_summary.md` 数值对比**：覆盖全部 9 个序列×配置组（`C0_ie_M`, `IEV2_M`, `IEV2_noTheta_M`, `IEV2_cold_M`, `C0_ie_PG`, `C0_ie_warm_PG`, `IEV2_PG`, `IEV2_noTheta_PG`, `IEV2_cold_PG`）共 23 项汇总指标，**`max_abs_diff = 0.0`，`mismatches = []`（误差为 0）**。
- **关键复现数值**：
  - `Beltway1_M` (`IEV2` vs `C0`): `Z=0.3277 m (0.0447x)`, `XY=0.6100 m (0.9059x)`, `RPE=0.3290 m (0.8783x)`, `tilt_max=0.347°`, `NEES=0.309 (0.359)`, `ŵ_E=11.81°/h`。
  - `ParkingGarage1` (`IEV2` vs `min(C0, C0_warm)`): `Z_t5=0.1187 m (0.4689x vs C0)`, `XY_t5=0.0867 m (0.6563x vs C0_warm)`, `RPE_t5=0.2423 m (0.8172x vs C0)`, `seg0_t5=0.1360 m (0.6430x vs C0)`, `max||Δrot||(t>=10s)=0.0176°`, `NEES=0.621 (0.657) [RLG]`, `ŵ_E=8.38°/h`。
- **附加校验**：`eval_run_inmem`（不读取缓存 `eval.json`/`official_metrics.json` 直接重算）对 `Beltway1_M` 与 `PG1` 与缓存文件逐字段一致；PRELOCK 最后一行 sha 解析与 6 种配置 YAML 叠加（含 `C0_warm`、`IEV2` 温启动、`IEV2_cold`）均单测通过。
