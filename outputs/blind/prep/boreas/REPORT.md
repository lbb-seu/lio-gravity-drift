# BLIND-A 报告：Boreas-RT skyway 与 freeway 数据视图及 Stage 0

- 主机：`9950x`（容器 `lio-lab`，仓库 `/project`）
- 冻结二进制：`/project/ws_iev2/devel/lib/fast_lio/fastlio_mapping`（sha256 `677924b5b53ac78db87c568ee9c26d4e10f71d841fe93d6898ce2b5ebc093b3d`）
- 策略合规：零 GT 精度计算、零 GT 轨迹查看；Stage 0 仅检查管线跑通与数值有限性。

---

## 1. 视图构建（`scripts/boreas/make_view.py`，未改脚本）

- **脚本状态**：直接复用 `scripts/boreas/make_view.py` 现有口径，未作任何修改（无需新建 `make_view_blind.py`）。
- **执行环境说明**：容器 `lio-lab` 内 `/mnt/sata` 为只读挂载（`ro`），无法向 `/mnt/sata/datasets/boreas-rt-view/` 写盘；与 `experiments/boreas-adapter/REPORT.md` 第 5 节复现方式一致，在宿主机 `9950x` 使用 `ws_rko/venv/bin/python -I` 运行 `make_view.py` 写盘，所有后续校验与 Stage 0 冒烟均在容器 `lio-lab` 内执行。
- **外参一致性核对**：两条新序列的 `calib/T_applanix_lidar.txt` 与 `calib/T_applanix_dmu.txt` 均与参考序列 `tunnel`（`boreas-2024-12-04-14-28`）逐字节一致，`fastlio_extrinsic_T = [0.0, 0.0, 0.28]`，`fastlio_extrinsic_R = I_3`。
- **视图路径与文件摘要**（完整文件级 sha256 清单见 `outputs/blind/prep/boreas/views.json`）：
  - `boreas-2024-12-04-11-45`（skyway）：`/mnt/sata/datasets/boreas-rt-view/boreas-2024-12-04-11-45`，6 个文件，总计 `17,229,097` 字节（丢弃 2 帧首尾无 IMU/GT 全覆盖帧：`1733330730809936.bin`、`1733331316498535.bin`）。
  - `boreas-2025-07-18-16-24`（freeway）：`/mnt/sata/datasets/boreas-rt-view/boreas-2025-07-18-16-24`，6 个文件，总计 `103,604,707` 字节（丢弃 1 帧：`1752870301189270.bin`）。

---

## 2. `scripts/boreas/check_view.py` 逐条校验结果

| 校验项 | `skyway` (`boreas-2024-12-04-11-45`) | `freeway` (`boreas-2025-07-18-16-24`) |
|---|---:|---:|
| 结论 | **STAGE0 PASS** | **STAGE0 PASS** |
| LiDAR 帧数 / `dt` 中位数 (min–max) | 5627 / 0.1038 s (0.1030–0.1255 s) | 30999 / 0.1038 s (0.1033–0.1207 s) |
| IMU 样本数 / 最大间隔 | 117165 / 0.0050 s | 713842 / 0.0050 s |
| 静止重力：IMU 比力 vs GT up 中位夹角 | 0.577°（52 样本） | 0.155°（1015 样本） |
| `gyro x` 相关 / 斜率 / GT RMS | 0.9817 / 0.9740 / 1.082°/s | 0.8657 / 0.8509 / 0.763°/s |
| `gyro y` 相关 / 斜率 / GT RMS | 0.9805 / 0.9737 / 1.043°/s | 0.8916 / 0.8750 / 0.791°/s |
| `gyro z` 相关 / 斜率 / GT RMS | 0.9995 / 0.9990 / 4.731°/s | 0.9969 / 0.9941 / 2.212°/s |
| 起步静止（GT 位移判据）/ 静止 `|f|` 均值 | 9.39 s / 9.7968 m/s² | 12.16 s / 9.7885 m/s² |
| 扫描时长 (min–max) / 末点非最晚抽查 | 103.27–113.04 ms / 0/313 | 103.27–114.75 ms / 0/301 |

注：`freeway` 序列路面平直，横滚/俯仰 GT RMS 仅 0.763°/s 与 0.791°/s（车体怠速与路面微振占比较高），`check_view.py` 硬判据针对 `gyro z`（要求相关 `> 0.98`、斜率 `1 ± 0.05`），两条序列均稳健通过。

---

## 3. 与参考视图（tunnel）的一致性核对

| 核对维度 | `tunnel` (`boreas-2024-12-04-14-28`) | `skyway` (`boreas-2024-12-04-11-45`) | `freeway` (`boreas-2025-07-18-16-24`) |
|---|---:|---:|---:|
| LiDAR 有效帧数 / 中位频率 | 2742 / 9.649 Hz | 5627 / 9.638 Hz | 30999 / 9.638 Hz |
| IMU 样本数 / 中位频率 / 最大间隔 | 57077 / 200.003 Hz / 0.0050 s | 117165 / 200.003 Hz / 0.0050 s | 713842 / 200.003 Hz / 0.0050 s |
| LiDAR 与 IMU 时间戳严格单调 | True / True | True / True | True / True |
| IMU 覆盖首帧前余量 / 末帧起点后余量 | 0.0624 s / 0.2047 s | 0.1295 s / 0.2018 s | 0.0965 s / 344.8103 s |
| 全帧 IMU 覆盖（含 120 ms 扫描窗） | True | True | True |
| 前 3 s 静止比力均值 `[fx, fy, fz]` (m/s²) | `[-0.1136, 0.0871, 9.7916]` | `[0.5742, -0.3953, 9.7695]` | `[0.0024, 0.1491, 9.7855]` |
| 前 3 s 静止比力模长 `|f|` (m/s²) / 朝向轴 | 9.7949 / **`+Z`** | 9.7968 / **`+Z`** | 9.7885 / **`+Z`** |
| 起步静止（`inventory.json` 纯 IMU 口径） | 4.75 s | 9.30 s | 12.20 s |
| 起步静止（本核对 1 s 滑窗陀螺 std） | 4.68 s | 9.27 s | 12.35 s |

- **坐标轴约定**：DMU41 原安装为 z-down，`make_view.py` 已通过 `R_ld` 将角速度与比力旋转到 LiDAR 轴向（`+Z` 朝上），三条序列前 3 s 静止比力均朝向 `+Z` 且模长约 `+g`（9.79–9.80 m/s²）。
- **起步静止一致**：`skyway`（`inventory.json` 9.30 s vs `check_view.py` 9.39 s vs 滑窗 9.27 s）与 `freeway`（`inventory.json` 12.20 s vs `check_view.py` 12.16 s vs 滑窗 12.35 s）差异仅来源于参考零点（首帧扫描中点 vs 帧起点，差约 52 ms）及滑动步长，与清单完全相符。

---

## 4. Stage 0 冒烟（离线闭环前 600 帧，不评测）

- **运行配置**：
  - 二进制：`/project/ws_iev2/devel/lib/fast_lio/fastlio_mapping`（`rospack find fast_lio == /project/ws_iev2/src/FAST_LIO`）
  - 配置：`outputs/blind/prep/boreas/_configs/c0_boreas_stage0.yaml`（基于 `configs/final/c0_boreas.yaml`，显式设置 `vag.enable: false`、`ie.enable: false`，`extrinsic_T: [0.0, 0.0, 0.28]`）
  - 执行器：`scripts/offline/run_odyssey_offline.py --algo fastlio2 --imu m300 --offline --pump /project/scripts/offline/bag_pump.py --max-scans 600`，经 `/project/scripts/common/slot.sh`（`SLOT_MAX=2`、`OMP_NUM_THREADS=4`）调度。

| 序列 | ROS 端口 | `rc` | `wall_s` | `eff` | 覆盖率 (`odom/scans`) | `skipped_scans` / `timeouts` | `all_finite` (`tum` / `states.csv` 行数) | 残留进程 |
|---|---:|---:|---:|---:|---:|---:|---|---:|
| `skyway` (`boreas-2024-12-04-11-45`) | 13201 | 0 | 37.36 s | 1.829× | 99.50% (597 / 600) | 1 / 0 | **True** (597 / 597, 无 NaN/Inf) | 0 |
| `freeway` (`boreas-2025-07-18-16-24`) | 13202 | 0 | 42.07 s | 1.707× | 99.50% (597 / 600) | 1 / 0 | **True** (597 / 597, 无 NaN/Inf) | 0 |

---

## 5. 盲测评测入口说明（仅说明，未运行评测）

沿用 VAG-final（`experiments/vag-final-test/REPORT.md`）对 Boreas tunnel 的评测口径：

1. **GT 文件路径**：
   - 原始 Applanix 真值：`/mnt/sata/datasets/boreas-rt/<seq>/applanix/lidar_poses.csv`
   - 视图真值轨迹：`/mnt/sata/datasets/boreas-rt-view/<seq>/refsys/lidar_poses_ref.txt`（Applanix 位姿插值到 `metadata/lidar_timestamps.txt` 帧起点，相对首帧，每行 12 列的 `3×4` 矩阵）
   - 重力上方向向量：`/mnt/sata/datasets/boreas-rt-view/<seq>/refsys/gravity_up.txt`（ENU `+Z` 上方向在首帧坐标系的表达 `R0^T @ [0, 0, 9.81]`）
2. **坐标系与外参口径**：
   - 原始 ENU 位姿旋转定义：`R_enu_lidar = (Rz(heading) Ry(pitch) Rx(roll))^T`；
   - `refsys/lidar_poses_ref.txt` 为相对首帧的 LiDAR 坐标系位姿；评测时由 `eval_odyssey.load_gt_leveled()` 读取 `refsys/gravity_up.txt`，经 `align_vec_to_z(g_world_gt)` 旋正为水平 ENU 系（`+Z` 朝真重力上方向）；
   - `gt_cal = "none"`（即 `dR_cal = None`，与 `scripts/final/eval_final.py` 中 `Boreas_tunnel` 完全一致；不套用 Odyssey 外参标定文件，且沿用不补偿 FAST-LIO2 IMU 原点与 LiDAR 原点间 0.28 m Z 向杆臂的口径）。
3. **评测脚本与函数入口**：
   - **总控参考入口**：`scripts/final/eval_final.py` 中的 `main()`（`Boreas_tunnel` 配置：`data_dir = Path("/mnt/sata/datasets/boreas-rt-view")`，`gt_cal = "none"`，`dR_cal = None`）；
   - **核心 4-DoF Z/XY、SE(3) ATE 与倾角指标**：`scripts/odyssey/eval_odyssey.py` 中的 `load_gt_leveled(seq_dir, gt_fallback_dir)` 与 `eval_run(seq_dir, run_dir, algo="fastlio2", gt_fallback_dir=..., gt_cal="none", out_json=...)`；
   - **官方口径 APE / 100 m RPE / KITTI**：`scripts/final/eval_final.py` 中的 `compute_official_metrics(seq_dir, tum_file, dR_cal=None)`，底层调用 `scripts/step1/official_metrics_ref.py` 中的 `q2R()`、`ape(E, G)`、`rpe(E, G, delta=100.0)`、`kitti(E, G)`；
   - **运动段高频振荡 / Welch 频带占比代理指标**：`scripts/vs1/judge_vs1.py` 中的 `compute_proxy_metrics_moving(run_dir, gt_t, v_gt)`。
