# LIO-SAM 6 轴开环基线评测报告（Odyssey 序列）

- **主机与容器**：`9950x`（容器 `lio-lab`，仓库 `/project`）
- **核心问题**：因子图平滑类 LIO（LIO-SAM）在 Odyssey 长距离序列上，是否也存在倾角与高程漂移？
- **结论先行**：**是，存在显著倾角与高程漂移。** 在 12.05 km 的 `Highway1` 上（严格 6 轴开环），LIO-SAM 相对 GT 倾角漂移最大达到 **`7.111°`**（B 组 `t ≥ 5 s` 口径；全段 `7.135°`），4-DoF 对齐高程 Z RMSE 达 **`93.45 m`**（全段 `94.21 m`），且由于高速长廊道特征稀疏，还伴随着 `46.3°` 航向漂移与 `365.69 m` 的 XY RMSE；在 `Beltway1`（1.76 km）和 `InnerCity1`（1.26 km）上也分别出现 `2.322° / 6.639 m` 与 `3.173° / 8.885 m` 的倾角与高程漂移，与 `FAST-LIO2 (C0)` 处于同一量级，而 `IE-v2` 在 `Highway1` 上将倾角限制在 `0.579°`（均值）/ `0.662°`（rep1）、Z RMSE 压低至 `2.60 m`（均值）/ `2.54 m`（rep1）。

---

## 1. 构建记录

未修改系统包（未使用 `apt` 或 `pip install`），全部第三方库与工作区均源码构建在指定隔离路径：

1. **GTSAM 4.0.3**（源码：`/project/third_party/gtsam`，tag `4.0.3`，commit `6425000`）：
   - 构建参数：`cmake .. -DCMAKE_INSTALL_PREFIX=/project/third_party/install -DCMAKE_BUILD_TYPE=Release -DGTSAM_BUILD_WITH_MARCH_NATIVE=OFF -DGTSAM_USE_SYSTEM_EIGEN=ON -DGTSAM_BUILD_EXAMPLES_ALWAYS=OFF -DGTSAM_BUILD_TESTS=OFF -DGTSAM_BUILD_UNSTABLE=ON -DGTSAM_WITH_TBB=ON`
   - 安装前缀：`/project/third_party/install`（耗时 `46 s`）。
2. **LIO-SAM**（源码：`/project/third_party/LIO-SAM`，commit `0be1fbe`；ROS 工作区：`/project/ws_liosam/src/LIO-SAM` 软链）：
   - `catkin_make -j12`（`CMAKE_PREFIX_PATH=/project/third_party/install:/opt/ros/noetic`）成功构建全部 4 个节点：`lio_sam_imageProjection`、`lio_sam_featureExtraction`、`lio_sam_mapOptmization`、`lio_sam_imuPreintegration`。

---

## 2. 对 LIO-SAM 及数据管线的全部修改

对 `/project/third_party/LIO-SAM` 仅做如下最小修改（未动上游任何已有工作区或配置）：

1. **`CMakeLists.txt`**（L5）：将 `-std=c++11` 改为 `-std=c++14`，以兼容 ROS Noetic / PCL 1.10。
2. **`include/utility.h`**：
   - 将 `#include <opencv/cv.h>` 替换为 `#include <opencv2/core.hpp>` 与 `#include <opencv2/imgproc.hpp>`（L18-19），解决 OpenCV 4 兼容性并避免引入 `opencv2/flann` 与系统 FLANN 1.9 序列化冲突。
   - 新增参数 `use6AxisImu`（默认 `false`，`lio_sam/use6AxisImu`）。
   - 在 `imuConverter()` 中（L270-291）：当 `use6AxisImu == true` 时，跳过读取/旋转 `imu_in.orientation` 及 `< 0.1` 有效四元数检查，直接将输出 `orientation` 置为单位四元数 `(0, 0, 0, 1)`，仅用 `extRot` 旋转原始加速度计与陀螺角速度。
3. **`src/imageProjection.cpp`**：
   - 修复 `timeScanEnd` 计算（L239-245）：Odyssey Ouster 点云按 `ring × col`（128 × 2048）行主序组织，`points.back().time`（约 `0.093 s`）小于扫描真实末时刻（约 `0.100 s`），改为取点云内 `max(pt.time)`。
   - 6 轴静止调平与陀螺初始化（L329-398）：当 `use6AxisImu == true` 时，不再调用 `imuRPY2rosRPY()`；首帧利用 `t <= timeScanCur` 静止段原始加速度均值计算水平初始姿态 `roll0 = atan2(ay, az)`、`pitch0 = atan2(-ax, hypot(ay, az))`、`yaw0 = 0`，后续帧通过原始陀螺 `angular_velocity` 积分更新 `imuRot6Axis`，为 `cloudInfo.imuRollInit/PitchInit/YawInit` 提供去畸变与首帧/次帧初始猜测。
4. **`src/mapOptmization.cpp`**：
   - `transformUpdate()`（L1316）：增加 `imuRPYWeight > 0.0` 保护。
   - `publishOdometry()`（L1669-1671）：上游硬编码了 `double imuWeight = 0.1;` 导致即使 YAML 设 `imuRPYWeight: 0.0`，`lio_sam/mapping/odometry_incremental` 仍会被 10% slerp 拉向 `cloudInfo.imuRollInit/PitchInit`。将其改为受 `imuRPYWeight > 0.0` 控制并使用 `double imuWeight = imuRPYWeight;`，确保 `imuRPYWeight: 0.0` 时彻底切断回拉。
5. **配置与数据接入**（`/project/configs/baselines/liosam/odyssey_liosam.yaml`、`/project/scripts/baselines/liosam/run_liosam_odyssey.py`）：
   - 复用 `/project/scripts/common/scan_io.py` 及 `bag_pump.py` 的 Ouster `PointCloud2` 构造（已含 `ring: uint8` 与 `t: uint32` 纳秒相对时间，与 `OusterPointXYZIRT` 直接对应，无需额外转换节点）。
   - 在 `run_liosam_odyssey.py` 读取 `m300/imu.txt` 时，**物理剥离第 2–5 列四元数**：`Imu.orientation` 强制填 `(0, 0, 0, 1)`、`orientation_covariance[0] = -1.0`，只发送原始陀螺（8–10 列）和加速度计（14–16 列）。
   - 将 `mappingProcessInterval` 由官方 `0.15 s` 设为 `0.0 s`，防止 10 Hz LiDAR（间隔 `0.10 s < 0.15 s`）被隔帧丢弃一半（导致覆盖率仅 50%），使所有扫描均进入建图与里程计输出（实际覆盖率 `99.91%–99.97%`；末 2 帧因 `imageProjection` 固定 `cloudQueue.size() <= 2` 缓冲留在队列末尾）。

---

## 3. 公平性硬要求逐条核对

| 要求 | 核对结果 | 实现与证据 |
| --- | --- | --- |
| 1. 不得使用设备给出的姿态（仅 6 轴陀螺+加计，9 轴权重为 0，静止加计调平） | **通过** | `run_liosam_odyssey.py` 不读取 `m300/imu.txt` 第 2–5 列（强制置单位四元数 + `cov[0]=-1`）；`use6AxisImu: true`、`useImuHeadingInitialization: false`、`imuRPYWeight: 0.0`（且修复 `mapOptmization.cpp:1671` 硬编码 `0.1`）；首帧倾斜角实测与 GT 一致（`Beltway1` `t=0s` 为 `0.071°`，`Highway1` `t=0s` 为 `0.048°`）。 |
| 2. 关闭回环与 GPS 因子（纯开环里程计） | **通过** | `loopClosureEnableFlag: false`，无任何 GPS/NavSat 节点与话题发布，纯 `BetweenFactor` 开环里程计。 |
| 3. 使用 m300 器件 IMU 参数，其余取 LIO-SAM 默认值（不针对结果调参） | **通过** | 据 `outputs/blind/prep/imu_params/REPORT.md` 与 `iev2.yaml`：`imuGyrNoise = sqrt(1.9039e-9) = 4.36337e-5` rad/√s（ARW `0.15 °/√h`）；`imuAccBiasN = sqrt(3.208e-9) = 5.66392e-5` m/s^(5/2)；`imuGyrBiasN = sqrt(1.4e-12) = 1.18322e-6` rad/s^(3/2)（对应未建模地球自转时的水平陀螺偏置随机游走下限 `b_gyr_cov_xy`）；`imuGravity = 9.81`。`imuAccNoise` 因 `REPORT.md` 未单列 M300 VRW，保持 LIO-SAM 官方默认 `3.993957e-3`（注：`c0_ie.yaml` 的 `0.1/0.0001` 为 FAST-LIO2 离散启发式默认，不适用于连续预积分方差）。其余特征/体素/关键帧阈值全部保留 LIO-SAM 官方默认值。 |
| 4. 外参为单位阵（与 FAST-LIO 一致） | **通过** | `extrinsicTrans: [0, 0, 0]`，`extrinsicRot = extrinsicRPY = I_3`。 |

---

## 4. 评测结果与对比

统一复用 `scripts/blind/judge_blind.py`（`associate`、`align_yaw_xyz`、`rpe_100m`、`load_eg_generic`、`load_gt_cache_generic`、`resolve_extrinsic_for_sequence`）与 `outputs/blind/zplot.py` 口径计算（由 `scripts/baselines/liosam/eval_liosam.py` 自动产出）。对照值中，`Beltway1`、`ParkingGarage1` 来自 `outputs/ie_v2/judge/verdict.json`，`Highway1`、`InnerCity1` 来自 `outputs/blind/judge/verdict.json`（同时附上 `Highway1` `rep1` 同脚本重算值以便对齐）。

### 4.1 全序列运行稳定性与覆盖率

| 序列 | 距离 (km) | 发出帧 / 输出位姿 | 覆盖率 | 超时 / 警告 (`vel/bias/feat`) | 耗时 (s) |
| --- | ---: | ---: | ---: | ---: | ---: |
| `Beltway1` | 1.764 | 2301 / 2299 | **99.91%** | 0 / `0/0/0` | 376.69 |
| `Highway1` (`rep1`) | 12.052 | 7032 / 7030 | **99.97%** | 0 / `0/0/0` | 1494.54 |
| `Highway1` (`rep2`) | 12.052 | 7032 / 7030 | **99.97%** | 0 / `0/0/0` | 1464.47 |
| `InnerCity1` | 1.261 | 2948 / 2946 | **99.93%** | 0 / `0/0/0` | 551.97 |
| `ParkingGarage1` | 0.598 | 2239 / 2237 | **99.91%** | 0 / `0/0/0` | 444.46 |

*(注：闭环单帧步进回放下，`Highway1 rep1` 与 `rep2` 轨迹与指标完全一致。)*

### 4.2 精度指标对比表

> 口径说明：`Beltway1` 为 A 组（全段）；`Highway1`、`InnerCity1`、`ParkingGarage1` 为 B 组（主表采用 `t ≥ 5 s` 口径，同时给出全段口径）。

| 序列 | 方法 | 口径 | Z RMSE (m) | XY RMSE (m) | 100 m RPE (m) | `tilt_drift_max` (°) | `tilt_abs_rms` (°) |
| --- | --- | --- | ---: | ---: | ---: | ---: | ---: |
| **Beltway1** | C0 (`C0_ie_M`, 3-rep mean) | A (全段) | 7.331 | 0.673 | 0.3746 | 2.695 | 1.902 |
| **Beltway1** | IE-v2 (`IEV2_M`, 3-rep mean) | A (全段) | 0.328 | 0.610 | 0.3290 | 0.347 | 0.066 |
| **Beltway1** | **LIO-SAM (6-axis open-loop)** | A (全段) | **6.639** | **3.472** | **0.6889** | **2.322** | **1.658** |
| **Highway1** | C0 (FAST-LIO2, 3-rep mean / `rep1`) | B (`t ≥ 5 s`) | 394.826 / 392.878 | 23.267 / 22.910 | 0.4323 / 0.5141 | 17.505 / 17.548 | — / 12.318 |
| **Highway1** | IE-v2 (3-rep mean / `rep1`) | B (`t ≥ 5 s`) | 2.598 / 2.537 | 23.177 / 23.633 | 0.3989 / 0.3102 | 0.579 / 0.662 | — / 0.160 |
| **Highway1** | **LIO-SAM (`rep1`, `rep2` 同值)** | B (`t ≥ 5 s`) | **93.447** | **365.687** | **0.5457** | **7.111** | **5.198** |
| **Highway1** | **LIO-SAM (`rep1`, `rep2` 同值)** | 全段 | 94.209 | 372.690 | 0.5334 | 7.135 | 5.179 |
| **InnerCity1** | C0 (FAST-LIO2, 3-rep mean) | B (`t ≥ 5 s`) | 4.533 | 0.492 | 0.3688 | 3.629 | 1.232 *(全段)* |
| **InnerCity1** | IE-v2 (3-rep mean) | B (`t ≥ 5 s`) | 0.734 | 0.414 | 0.4963 | 1.573 | 0.488 *(全段)* |
| **InnerCity1** | **LIO-SAM (6-axis open-loop)** | B (`t ≥ 5 s`) | **8.885** | **1.565** | **0.3566** | **3.173** | **2.333** |
| **ParkingGarage1** | C0 (`C0_ie_PG`, 3-rep mean) | B (`t ≥ 5 s`) | 0.253 | 0.133 | 0.2965 | 1.174 *(全段)* | 2.609 *(全段)* |
| **ParkingGarage1** | IE-v2 (`IEV2_PG`, 3-rep mean) | B (`t ≥ 5 s`) | 0.119 | 0.087 | 0.2423 | 3.735 *(全段)* | 0.331 *(全段)* |
| **ParkingGarage1** | **LIO-SAM (6-axis open-loop)** | B (`t ≥ 5 s`) | **0.404** | **0.219** | **0.5176** | **1.173** | **2.244** |

### 4.3 Highway1 绝对倾角误差随时间变化曲线（重力对齐后）

摘自 `outputs/baselines/liosam/highway1_tilt_checkpoints.csv`（图见 `highway1_tilt.png` 与 `highway1_z.png`）：

| 时间 `t` (s) | 里程 `d` (km) | C0 `rep1` 绝对倾角 (°) | IE-v2 `rep1` 绝对倾角 (°) | LIO-SAM `rep1/rep2` 绝对倾角 (°) |
| ---: | ---: | ---: | ---: | ---: |
| 0.0–0.4 | 0.000 | 0.021 | 0.022 | **0.048** |
| 5.0 | 0.009 | 0.050 | 0.021 | **0.067** |
| 60.0 | 0.633 | 1.233 | 0.063 | **0.657** |
| 120.0 | 1.949 | 3.464 | 0.099 | **2.460** |
| 240.0 | 4.846 | 8.407 | 0.333 | **4.921** |
| 360.0 | 7.916 | 12.373 | 0.148 | **5.616** |
| 480.0 | 9.969 | 15.005 | 0.034 | **6.206** |
| 600.0 | 11.471 | 17.136 | 0.111 | **6.313** |
| 700.0 | 12.051 | 17.054 | 0.121 | **6.557** |

图件位置：
- 高程对比图：`/project/outputs/baselines/liosam/highway1_z.png`
- 倾角误差曲线图：`/project/outputs/baselines/liosam/highway1_tilt.png`

---

## 5. 结论与机理分析

1. **因子图平滑类 LIO 同样存在显著倾角与高程漂移**：在去掉 9 轴 INS 姿态与 GPS/回环后，LIO-SAM 在长距离开环序列上的表现与滤波类基线 `FAST-LIO2 (C0)` 一致，均遭受严重的高程与倾角漂移：
   - `Highway1`（12.05 km）：倾角漂移峰值 **`7.111°`**（终值 `6.557°`），4-DoF Z RMSE **`93.447 m`**；
   - `Beltway1`（1.76 km）：倾角漂移峰值 **`2.322°`**，4-DoF Z RMSE **`6.639 m`**；
   - `InnerCity1`（1.26 km）：倾角漂移峰值 **`3.173°`**，4-DoF Z RMSE **`8.885 m`**（高于 C0 的 `4.533 m`）。
2. **原因机制**：LIO-SAM 的后台因子图（`mapOptmization.cpp`）仅在关键帧之间添加相对 `BetweenFactor<Pose3>`，并在第 0 帧加弱先验（`1e-2 rad²`），而前端 IMU 预积分（`imuPreintegration.cpp`）每 100 个关键帧重置一次且仅受限于激光里程计输出，未对地球自转或长时加速度计重力方向进行全局紧耦合约束。在长距离低几何约束走廊（如高速路面）中，点云配准的微弱俯仰/横滚与航向误差不断通过相对因子链式累积，导致系统整体发生米级至百米级高程倾偏；而在 `Highway1` 上，松耦合 LOAM 特征退化还额外诱发了 `46.3°` 航向漂移（XY RMSE `365.69 m`），即便其 100 m 局部 RPE 仍保持在 `0.546 m`。
3. **残余风险与说明**：
   - `imuAccNoise` 采用 LIO-SAM 默认值 `3.994e-3`，因 `outputs/blind/prep/imu_params/REPORT.md` 未标定 M300 加计白噪声密度（VRW）；
   - `mappingProcessInterval` 由 `0.15` 改为 `0.0` 以避免 10 Hz 数据被丢弃 50%；
   - 闭环离线泵使 `Highway1` 两次重复运行结果完全确定一致，未暴露真实异步实时调度下的线程竞争差异。
