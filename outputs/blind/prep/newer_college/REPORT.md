# Newer College（2021 Multi-Cam）盲测准备报告（Host: 9950x）

> **盲测纪律声明**：本任务严格只读 `/mnt/nvme/newer_college/multi_cam/`，未读取任何 `ground_truth_tum/` 或 `ground_truth_original/` 中的位姿数据，未计算任何 ATE / RPE / Z / XY / 倾角精度指标。

## 1. 离线适配器与序列视图

- **适配器脚本**：`scripts/newer_college/make_view_nc.py`
- **复制运行器与泵**：`scripts/newer_college/run_nc_offline.py`、`scripts/newer_college/nc_bag_pump.py`（分别复制自 `scripts/offline/run_odyssey_offline.py` 与 `scripts/offline/bag_pump.py`，原文件未改动）。
- **视图路径**：`/mnt/nvme/newer_college_view/<seq>/`（全 10 条序列共占用 `56 MB`）。
- **视图格式说明**：
  - 复用 Boreas/Odyssey 视图布局：`metadata/lidar_timestamps.txt`（保序去重并受 IMU 起止覆盖的 LiDAR 帧起始时间戳 `ns`）、`m300/imu.txt`（Odyssey 20 列格式，来源为 `/os_cloud_node/imu`）、`metadata/nc_bags.json`（多 bag 拼接清单、话题名、`/tf_static` 与完整性审计）。
  - **为何复制运行器**：（1）`/mnt/nvme` 剩余空间仅 `49 GB`，而 10 条序列原始点云未压缩展开约 `100 GB`，因此视图不复制点云，由 `nc_bag_pump.py` 在后台预取线程按 `nc_bags.json` 顺序流式读取原始 `.bag`；（2）容器 `lio-lab` 内 `/mnt` 为只读挂载，因此 `make_view_nc.py` 支持 `--tar-stdout` 流式输出到宿主机落盘；（3）原 `run_odyssey_offline.py` 硬编码了 `/ouster/points` 与 `/imu/data`，复制版从 `--config` 动态读取 `lid_topic`/`imu_topic` 并透传给 `nc_bag_pump.py`。
- **多 bag 拼接与对齐检查**：
  - 多 bag 序列 `cloister`（2 bag，衔接间隔 `0.1000 s`）、`math-hard`（2 bag，衔接间隔 `0.0999 s`）、`park`（8 bag，各段衔接间隔 `0.0991–0.1015 s`）均按时间顺序无缝拼接。
  - 全 10 条序列 LiDAR 与 IMU 时间戳均严格单调（`lidar_monotonic=True`, `imu_monotonic=True`），IMU NaN 数为 `0`，采样率均为 `100.0 Hz`（`dt ∈ [0.00998, 0.01004] s`）。
  - 原始 bag 首帧 `scan_start` 早于 `imu_t[0]` 约 `0.024–0.118 s`，沿用 `scripts/boreas/make_view.py` 规则剔除起始 1–2 帧（`cloister` 等 8 条丢 1 帧，`quad-easy`/`quad-medium` 丢 2 帧），保证视图内每帧点云均被 IMU 时间戳完全覆盖。

## 2. 传感器配置、外参与时间单位（`configs/blind/nc_c0.yaml`）

以 `configs/ie_v2/c0_ie.yaml` 为模板，仅修改传感器相关字段（其余 `mapping` 协方差、体素/迭代参数及 `vag.enable=false`、`ie.enable=false` 完全保留）：

| 字段 | 取值 | 来源与依据 |
|---|---|---|
| `common/lid_topic` | `"/os_cloud_node/points"` | `rosbag info`（全 10 条序列）；`header.frame_id = "os_sensor"`，`128x1024` |
| `common/imu_topic` | `"/os_cloud_node/imu"` | `rosbag info`（Ouster 内置 ICM-20948，100 Hz，`header.frame_id = "os_imu"`）；不用 `/alphasense_driver_ros/imu` |
| `common/time_sync_en` | `false` | 沿用 `c0_ie.yaml`（Ouster OS0-128 内部 LiDAR/IMU 共享硬件时钟） |
| `preprocess/lidar_type` | `3` | FAST-LIO2 `OUST64`（`wt_iev2/.../preprocess.cpp:73`） |
| `preprocess/scan_line` | `128` | Ouster OS0-128（bag 实测 `height=128`, `ring ∈ [0, 127]`） |
| `preprocess/timestamp_unit` | `3` | FAST-LIO2 `NS`（`time_unit_scale = 1e-6` ms）；bag 实测 `PointCloud2` 逐点 `t` 字段为 `UINT32`，值域 `[0, ~1.0e8]` ns，与 10 Hz 扫描周期一致 |
| `preprocess/scan_rate` | `10` | Ouster OS0-128 `1024x10` 模式（实测帧间隔 `0.0940–0.1058 s`，中位 `0.100 s`） |
| `preprocess/blind` | `0.3` | Ouster OS0-128 官方数据手册（Rev05 v2.1 `Minimum Range = 0.3 m`；注：Rev8 手册为 `0.0 m` 可配 `0.3/0.5 m`） |
| `mapping/extrinsic_T` | `[-0.006253, 0.011775, -0.007645]` | bag `/tf_static`（`cloister`、`mine-*` 一致）：`os_sensor -> os_imu` 为 `T=[0.006253, -0.011775, 0.007645] m`, `Q=[0,0,0,1]`；因点云发布在 `os_sensor` 系且 FAST-LIO2（`laserMapping.cpp:262`）使用 `p_imu = R * p_lidar + T`，取逆 `T_{os_imu<-os_sensor} = -T_{os_sensor<-os_imu}` |
| `mapping/extrinsic_R` | `I_3`（单位阵） | 同上，bag `/tf_static` 中 `os_sensor -> os_imu` 旋转为 `[0, 0, 0, 1]` |

> 注：`/workspace/algorithms/fastlio2/config/newer-college-transforms.yaml` 中旧版记录 `os_sensor_to_os_imu = [0.014, -0.012, -0.015]` 与实录 bag `/tf_static` 不一致；本配置严格遵照任务要求以 bag `/tf_static` 为准。

## 3. GT 评测口径说明（仅说明，未评测）

1. **`ground_truth_tum` 位姿所在坐标系**：
   - **`Base` 坐标系**：HALO 手持采集平台 3D 打印 NUC 计算机外壳底面中心（X 前、Y 左、Z 上；见 `ori-drs/newer_college_dataset` 2021 Multi-Cam 文档与 `ori-drs/halo_description`）。
   - 注：`cloister`、`park`、`quad-*` 目录下的 `ground_truth_original/gt-nc-*.csv` 带表头 `#sec,nsec,x,y,z,qx,qy,qz,qw`，`ground_truth_tum/*.csv` 为无表头 TUM 格式（含 `math-*` 的 `gt_math_*.csv` 与 `mine-*` 的 `*_gt_state_tum.csv`）。
2. **从 `Base` 到 Ouster LiDAR 坐标系的官方外参**：
   - **`Base` ↔ `os_sensor`（点云发布系）**：来自仓库既有官方标定归档 `/workspace/algorithms/fastlio2/config/newer-college-transforms.yaml`（源自 HuggingFace `ori-drs/newer_college_dataset/2021-ouster-os0-128-alphasense/os_imu_lidar_transforms.yaml`，sha256 `f84daf669b266603e620e0240a2d60478d9301fe7746e719c48667b3e22e50e9`，源自 `ori-drs/halo_description`）：
     - `os_sensor_to_base`（`T_{Base <- os_sensor}`）：`translation = [0.001, 0.000, 0.091] m`，`rotation_xyzw = [0.0, 0.0, 0.0, 1.0]`（即 `p_Base = p_os_sensor + [0.001, 0.000, 0.091]`）。
   - **`os_sensor` ↔ `os_lidar`（LiDAR 光学中心系）**：来自 bag `/tf_static`（`cloister`、`mine-easy`、`mine-medium`、`mine-hard`）：
     - `os_sensor -> os_lidar`（`T_{os_sensor <- os_lidar}`）：`translation = [0.0, 0.0, 0.03618] m`，`rotation_xyzw = [0.0, 0.0, 1.0, 0.0]`（绕 Z 轴 180°）。
   - **组合外参**：
     - `T_{Base <- os_lidar} = T_{Base <- os_sensor} * T_{os_sensor <- os_lidar}`：`translation = [0.001, 0.000, 0.12718] m`，`rotation_xyzw = [0.0, 0.0, 1.0, 0.0]`（即 `T_{os_lidar <- Base}` 平移为 `[0.001, 0.000, -0.12718] m`、绕 Z 轴 180°）。
     - 若将 FAST-LIO2 输出位姿（`os_imu` 系）对齐至 `Base`：`T_{Base <- os_imu} = T_{Base <- os_sensor} * T_{os_sensor <- os_imu}`，平移为 `[0.007253, -0.011775, 0.098645] m`，旋转为 `I_3`。

## 4. 起步静止时长与 ≥ 5 s 静止段分析

- **判据**：沿用 `scripts/paper/blind_inventory.py`（1 s 滑窗、步长 0.05 s，`max_axis std(ω) < 3σ_white` 且 `|‖f̄‖ - g_local| < 0.05 m/s²`），`g_local = 9.8120 m/s²`（Oxford 51.75° N，海拔 65 m）。
- **ICM-20948 手册换算**：
  - 数据手册（TDK InvenSense ICM-20948 DS-000189）陀螺噪声密度 `N_g = 0.015 °/s/√Hz = 2.617994e-4 rad/s/√Hz`。
  - 单边功率谱密度在 Nyquist 带宽 `[0, fs/2]` 积分：`σ_white = N_g × √(fs / 2)`。
  - 全部 10 条序列实测 `fs = 100.0 Hz`，故 `σ_white = 2.617994e-4 × √50 = 0.001851 rad/s`，`3σ_white = 0.005554 rad/s`。
- **实测静止噪声对照**：按 `estimate_quiet_white_noise`（最安静 5 个 1 s 块一阶差分 MAD / √2）得 `σ_emp ∈ [0.008515, 0.025825] rad/s`（受手持微晃影响，为手册白噪声的 4.6–14.0 倍）。
- **结论**：无论采用手册阈值还是实测噪声阈值，**全部 10 条序列起步静止时长均为 `0.00 s`，全程 ≥ 5 s 静止段均为 `0` 个**（手持 rig 全程处于动态或微晃中，无法做静止起步或静止零偏预标定，盲测须使用冷启动/动态初始化）。

## 5. 全序列统计与 Stage 0 冒烟结果（前 300 帧）

冻结二进制 `/project/ws_iev2/devel/lib/fast_lio/fastlio_mapping`（sha256 `677924b5b53ac78db87c568ee9c26d4e10f71d841fe93d6898ce2b5ebc093b3d`），经 `/project/scripts/common/slot.sh`（`SLOT_MAX=2`）运行前 300 帧，**10/10 序列全部通过**（`rc=0`，`timeout=0`，`skipped=1`，无 NaN，时间戳严格单调，未做任何 GT 评测）：

| 序列 | Bag 数 | 视图帧数 (剔除) | 时长 (s) | IMU (Hz) | 起步静止 (手册, s) | ≥5s 段 (手册) | 实测 σ_emp (rad/s) | 起步静止 (实测, s) | Stage0 rc | eff | 覆盖率 (odom/scan) | NaN / 单调 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|
| cloister | 2 | 2787 (1) | 278.59 | 100.0 | 0.00 | 0 | 0.018846 | 0.00 | 0 | 4.981x | 297/300 (0.990) | 无 / 是 |
| math-hard | 2 | 2439 (1) | 243.80 | 100.0 | 0.00 | 0 | 0.020381 | 0.00 | 0 | 4.658x | 297/300 (0.990) | 无 / 是 |
| math-medium | 1 | 1769 (1) | 176.80 | 100.0 | 0.00 | 0 | 0.017170 | 0.00 | 0 | 4.734x | 297/300 (0.990) | 无 / 是 |
| mine-easy | 1 | 1411 (1) | 141.00 | 100.0 | 0.00 | 0 | 0.013541 | 0.00 | 0 | 4.854x | 297/300 (0.990) | 无 / 是 |
| mine-hard | 1 | 1907 (1) | 190.61 | 100.0 | 0.00 | 0 | 0.009911 | 0.00 | 0 | 4.720x | 297/300 (0.990) | 无 / 是 |
| mine-medium | 1 | 1486 (1) | 148.50 | 100.0 | 0.00 | 0 | 0.015774 | 0.00 | 0 | 4.817x | 297/300 (0.990) | 无 / 是 |
| park | 8 | 15721 (1) | 1571.96 | 100.0 | 0.00 | 0 | 0.015356 | 0.00 | 0 | 4.410x | 297/300 (0.990) | 无 / 是 |
| quad-easy | 1 | 1989 (2) | 198.78 | 100.0 | 0.00 | 0 | 0.008515 | 0.00 | 0 | 4.379x | 297/300 (0.990) | 无 / 是 |
| quad-hard | 1 | 1879 (1) | 187.79 | 100.0 | 0.00 | 0 | 0.012843 | 0.00 | 0 | 4.865x | 297/300 (0.990) | 无 / 是 |
| quad-medium | 1 | 1908 (2) | 190.69 | 100.0 | 0.00 | 0 | 0.025825 | 0.00 | 0 | 4.992x | 297/300 (0.990) | 无 / 是 |
