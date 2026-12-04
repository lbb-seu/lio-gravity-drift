# RKO-LIO 开发集冒烟测试报告（Step 2 准备）

日期：2026-12-04
主机：`9950x`（Ubuntu 24.04，30 GiB RAM；RKO-LIO 在宿主机独立 venv 运行，评测在 `lio-lab` 容器运行，全部重型计算均经 `scripts/common/slot.sh` 闸门放行）
数据集范围：仅限开发集 `ParkingGarage1`、`Beltway1`（严格遵守 ADR-0001，不触碰其余 6 条测试序列；不与本仓库 VAG 做结论性比较）。

## 1. 安装环境与版本记录

- **源码位置**：`algorithms/rko-lio/`
- **上游仓库与版本**：`https://github.com/PRBonn/rko_lio`，tag `v0.4.3`，commit `78d1fbb4107954a1ba0c9a386cb5dba7e4750a0f`。
- **运行环境**：`ws_rko/venv`（已被 `.gitignore` 的 `ws_*/` 排除；未在系统 Python 中执行 `pip install`），Python `3.12.3`。
- **关键依赖版本（`ws_rko/venv/bin/pip list`）**：
  - `rko_lio == 0.4.3`（PyPI 官方 `cp312` `manylinux_2_27_x86_64.manylinux_2_28_x86_64` 预编译 wheel）
  - `numpy == 2.5.5`
  - `PyYAML == 6.0.4`
  - `pyquaternion == 0.9.9`
  - `typer == 0.29.3`、`tqdm == 4.70.1`、`pydantic == 2.14.4`、`rich == 15.0.0`
- **网络与编译环境实情说明**：
  1. `lio-lab` 容器为 Ubuntu 20.04（ROS1 Noetic、Python `3.8.10`、CMake `3.16.3`、GCC `9.4.0`），不满足 RKO-LIO `v0.4.3` 的要求（Python `>= 3.11`、CMake `>= 3.22.0`、Eigen3 `>= 3.4`、ROS 封装为 ROS2 `ament_cmake`）。
  2. `9950x` 宿主机与 `lio-lab` 容器均可直连 PyPI（`https://pypi.org/simple/` 返回 HTTP 200），但均无法直连 `github.com`（连接超时；宿主机未配置 HTTP 代理环境变量，`proxy` 容器仅映射 `2222->22/tcp`）。因此 `rko_lio==0.4.3` 预编译 wheel 直接在 `9950x` 宿主机通过 PyPI 安装进 `ws_rko/venv`，`v0.4.3` 源码则在本地控制机克隆后同步至 `algorithms/rko-lio/`。
  3. 宿主机当前未安装 `cmake`/`g++`。`min_beta`、`max_expected_jerk`、`initialization_phase` 等核心消融参数均已通过 Python 接口暴露，后续 Step 2 可直接运行；若后续需修改 RKO-LIO C++ 源码重新编译，则需准备带 CMake `>= 3.22` + C++17/20 编译器 + Python `>= 3.11` 的构建环境。

## 2. 数据适配与参数对齐

- **离线适配脚本**：`scripts/rko/odyssey_rko.py`
  - **点云**：读取 `ouster/<ts_ns>.bin`（`float32` 6 列），过滤非有限值与越界相对时间戳（`0 <= t_rel <= 1.5e8 ns`），构造精确 `int64` 逐点绝对纳秒时间戳 `t_abs_ns = header_ts_ns + round(t_rel)`。
  - **IMU**：读取 `m300/imu.txt`（250 Hz），以精确 `int64` 解析第 0 列纳秒时间戳，角速度取列 `8:11`，加速度取列 `14:17`；因 `m300` 已表达在 Ouster 雷达坐标系下，外参为单位阵（直接调用无外参重载）。
  - **时序对齐**：按 RKO-LIO 官方 `LidarIMUSequencer` 逻辑，在每帧 `register_scan` 前喂入所有 `imu_ts < scan_end_ns` 的 IMU 样本。RKO-LIO 将点云去畸变至 `timestamps.max`（即 `scan_end_ns`），经实测 `scan_end_ns[k]` 与 Odyssey `lidar_timestamps[k+1]` 中位偏差仅 `-0.049 ms`（50 μs），故输出 TUM 轨迹直接使用 `poses_with_timestamps()` 返回的 `scan_end_ns * 1e-9`，无 100 ms 人为延迟。
- **评测适配**：
  - `scripts/odyssey/eval_odyssey.py` 最小改动增加 `--algo rko-lio`（原有 `fastlio2`/`dlio`/`kiss-icp` 行为完全不变）：`initialization_phase=false` 时与 `kiss-icp` 一致按首帧真值调平（`R_g_lvl[0] @ R_e[0].T`），`initialization_phase=true` 时按 `R_level_est = I`（与 `dlio` 一致）。
  - `scripts/rko/official_metrics.py` 复用 `scripts/step1/official_metrics_ref.py` 的指标函数计算首帧对齐 APE、100 m RPE 与 KITTI %。
- **参数设置（不调参，对齐 Odyssey 官方论文）**：
  - 其余参数全部保持 RKO-LIO `v0.4.3` 官方默认值（`LIOConfig` / `LIO::Config`）；
  - 按 Odyssey 论文 Section 4（Kurda et al., arXiv:2512.14428v1：“*For all methods we used the default parameters configuration as a baseline, modifying only the maximum and minimum ranges to 160 m and 3 m, respectively, and enabling scan deskewing as a preprocessing step.*”）将 `max_range` 设为 `160.0`、`min_range` 设为 `3.0`、`deskew=True`。
  - 完整配置：`voxel_size=1.0`、`max_iterations=100`、`convergence_criterion=1e-5`、`max_correspondence_distance=0.5`、`max_num_threads=1`、`double_downsample=True`、`initialization_phase=False`、`max_expected_jerk=3.0`、`min_beta=200.0`。
  - 重力与横滚/俯仰约束相关参数、源码行号与机理说明见 [`docs/design/rko-lio-gravity.md`](../../docs/design/rko-lio-gravity.md)。

## 3. 开发集冒烟测试结果

原始输出目录：`outputs/rko/ParkingGarage1/` 与 `outputs/rko/Beltway1/`（含 `trajectory.tum`、`run_meta.json`、`eval.json`、`official_metrics.json`、`interval_stats.csv`）。

### 3.1 运行性能与资源占用

| 序列 | 里程 (km) | 帧数 / 匹配数 | 丢帧 | IMU 条数 | 墙钟耗时 (s) | 吞吐 (FPS) | ICP 均耗时 (ms) | Deskew 均耗时 (ms) | 峰值 RSS (MiB) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `ParkingGarage1` | 0.598 | 2239 / 2238 | 0 | 56,000 | 95.95 | 23.34 | 2.60 | 2.57 | 107.71 |
| `Beltway1` | 1.764 | 2301 / 2300 | 0 | 57,550 | 136.89 | 16.81 | 9.17 | 1.92 | 99.13 |

> 注：两序列每帧间隔内的 `imu_count` 均为严格 `25/25/25`（min/median/max，250 Hz / 10 Hz）；第 0 帧 `scan_end_ns` 对应 `lidar_timestamps[1]`，最后一帧 `scan_end_ns` 超出最后一帧真值 100 ms，故匹配数为 `N - 1`（覆盖率 `100.0%`）。单进程峰值 RSS 仅约 `100 MiB`，远低于 `8 GiB` 上限。

### 3.2 精度与倾角 / 高程漂移指标

| 指标 | `ParkingGarage1` (0.60 km) | `Beltway1` (1.76 km) |
| --- | ---: | ---: |
| 首帧对齐 APE (m, `official_metrics.py`) | **0.477** | **8.946** |
| 100 m RPE (m, `official_metrics.py`) | **0.297** | **0.666** |
| KITTI 平移误差 (%, `official_metrics.py`) | **0.199** | **0.502** |
| SE(3) ATE RMSE (m) | 0.139 | 1.273 |
| SE(3) Z RMSE (m) | 0.107 | 1.171 |
| 4-DoF XY RMSE (m, `init_pose_gt_level`) | 0.100 | 0.469 |
| 4-DoF Z RMSE (m, `init_pose_gt_level`) | 0.253 | **4.636** |
| 4-DoF Z max / end (m, `init_pose_gt_level`) | 0.481 / -0.005 | 7.751 / **-13.040** |
| `t0` 对齐 Z RMSE / end (m) | 0.456 / -0.005 | 7.034 / **-13.040** |
| 累积倾角漂移 RMS / max / end (deg, `t0` 归零) | 0.577 / 1.132 / 0.446 | 1.303 / 1.803 / **1.766** |
| 终点 Roll / Pitch / Yaw 漂移 (deg) | +0.123 / -0.428 / -0.002 | +0.884 / +1.539 / +0.537 |
| 自身世界系未调平诊断 (`R_level=I`)：倾角起/终 (deg) | 1.732 → 2.153 | 1.423 → **3.119** |
| 自身世界系未调平诊断 (`R_level=I`)：4-DoF Z RMSE / end (m) | 0.344 / -0.092 | 12.553 / -37.170 |
| 离线速度补偿 `m300` 重积分 Z RMSE / end (m) | 0.105 / +0.252 | 0.405 / +1.111 |
| `interval_stats`：`accel_mag_var` 中位数 / 最大值 | 0.0184 / 1.9835 | 0.0641 / 6.9549 |
| `interval_stats`：`beta_eff` 中位数 / 最大值 | 203.69 / 596.71 | 212.82 / 1590.97 |

### 3.3 现象记录与待验证项

1. **与 Odyssey 论文 Table 3 数值的差异（待验证原因）**：Odyssey 论文 Table 3 报告的官方 RKO-LIO 在 `ParkingGarage1` 为 `1.26 / 0.89 / 0.63`（APE / RPE / KITTI），在 `Beltway1` 为 `11.59 / 1.20 / 1.05`；本次复跑 `v0.4.3` 数值偏低（`0.477 / 0.297 / 0.199` 与 `8.946 / 0.666 / 0.502`）。候选原因包括：（a）上游 RKO-LIO `v0.4.0+` 引入了右扰动 ICP（`#163`）、目标函数收敛判据（`#161`）与无逐点 SE(3) exp 去畸变（`#172`）等算法改进，而 Odyssey 论文（2025 年 12 月）运行的是早期版本；（b）时间戳对齐或 `evo` 评测细节差异——上述原因均标为**待验证**。
2. **短开发集 `Beltway1` 上已暴露显著倾角与高程漂移**：在仅 `1.764 km` 的 `Beltway1` 上，RKO-LIO 虽然保持了 `0.469 m` 的 4-DoF XY RMSE，但累积倾角漂移已达 `1.766°`（在自身未调平世界系内从 `1.423°` 漂至 `3.119°`），4-DoF Z 终点误差达 `-13.040 m`（4-DoF Z RMSE `4.636 m`，`t0` Z RMSE `7.034 m`），占 `8.946 m` 首帧对齐 APE 的主导部分；而同一条轨迹上离线 `m300` 速度补偿重力重积分的 Z RMSE 仅 `0.405 m`。
3. **后续 Step 2 机理拆解入口已就绪**：基于 `docs/design/rko-lio-gravity.md` 的代码拆解，后续可在开发集上通过 `--min-beta`（`-1 / 50 / 20 / 5`）、`--max-expected-jerk`、`--initialization-phase` 以及 C++ 侧体加速度 KF 消融，定位 RKO-LIO 重力正则化项在长距离上未能抑制倾角漂移的根因。
