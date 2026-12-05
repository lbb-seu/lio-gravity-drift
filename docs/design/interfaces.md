# 接口与数据契约

## 通用约定

- **坐标系与单位**：位置单位 `m`，速度 `m/s`，加速度 `m/s^2`，角速度 `rad/s`，评测报告中倾角单位为度（`deg`），时间戳为 Unix 秒（`float64`）。
- **传感器对齐前提（Odyssey）**：已核验 `m300`（250 Hz MEMS）与 `refsys`（200 Hz RLG）均已预变换至 Ouster OS1-128 原点（姿态偏差 `< 0.06°`，平移 `< 0.1 mm`，PPS 硬件同步）。
- **配置文件格式**：ROS YAML 与 Launch 文件，存放在 `configs/`。

## VAG 核心参数契约（`vag_gravity_anchor.hpp`）

主要配置项定义在 `configs/vag/*.yaml` 与 `algorithms/vag-fast-lio2/FAST_LIO/src/laserMapping.cpp`、`algorithms/vag-dlio/direct_lidar_inertial_odometry/src/dlio/odom.cc` 中：

| 参数名（ROS param） | 含义 | 当前实验常用值 / 范围 |
| --- | --- | --- |
| `vag/enable` | 是否启用 VAG 逻辑（`false` 时与基线 FAST-LIO2 结果一致，Step 1 `C1` 已验证） | `true` |
| `vag/lock_gravity` | 初始化后把 `g` 锁定为静态初始化值 `g_init`（协方差置零） | `true`；动态起步会锁错 `g`，待改为延迟锁定 |
| `vag/grav_factor_enable` | 是否在 IESKF 量测中追加 3 行重力方向因子 | `true` |
| `vag/grav_weight_ratio`（λ） | 重力因子信息量与 LiDAR 俯仰/横滚信息量之比 | `0.50`（Step 1 扫描 `{0, 0.02, 0.05, 0.15, 0.50}`，`λ=0` 时仍追加权重 `1e-5` 的极弱行） |
| `vag/vel_comp_enable` | 用滤波器后验位姿差分速度补偿运动加速度（构成延迟闭环，见 E1） | `true` |
| `vag/vel_window` | 中心最小二乘速度斜率滑窗帧数 `W`（非法值钳位至 `[3, 9]` 合法奇数并 `ROS_WARN`；当前仅 `vag-fast-lio2` 实现，`vag-dlio` 未同步） | `5`（合法奇数 `{3, 5, 7, 9}`；E1 扫描全部 4 档） |
| `vag/vel_source`、`vag/vel_exog_file` | **诊断用**：速度来源 `posterior`（默认）或 `exog_csv`（从 CSV 按时间插值体速度，用于切断回路；超出时间范围的帧不做速度补偿）。真值速度 CSV 只作诊断，不属于方法 | `posterior`、空 |
| `vag/extra_delay_scans` | **诊断用**：斜率窗口整体后移的帧数 `d`（窗口 `[N−W−d, N−1−d]`），用于纯延迟实验 | `0`（取值 `0–3`） |
| `vag/diag_log_file` | **诊断用**：逐帧写出 `ready/gate/u_b/a_dyn/v_b_mid/g_meas_mid/w_roll/w_pitch` 的 CSV 路径，空则不写 | 空 |
| `vag/gyro_comp_alpha`、`vag/norm_gate_sigma` | 补偿平滑系数；按 `| ‖g_comp‖ − G |` 的高斯门控 | `0.15`、`0.6 m/s²` |
| `vag/ba_max_norm` | 滤波器 `b_a` 范数硬限幅（`m/s²`）。**注意：重力因子不读取 `b_a`**，该限幅只影响滤波器传播 | `0.05`；Step 1 证实对 Z 漂移贡献约 1% |
| `vag/lock_ba` | 锁定 `b_a = 0` | `false` |
| `vag/auto_bias_enable` | 基于转弯对的在线零偏自标定（Auto-VAG） | 默认关闭；Highway 上不稳定 |

> **已知实现缺口（待修复）**：`prepareScan()` 只对加速度做 `acc_scale` 缩放、对陀螺扣 `b_g`，未扣除 `b_a`；在零偏较大的 IMU 上，`b_a` 会直接转化为倾角误差。

> 完整参数名与默认值以 `configs/vag/vag_v2_lam050.yaml`、`configs/vag/dlio_vag_odyssey.yaml`、`laserMapping.cpp` 中的 `nh.param` 及 `vag_gravity_anchor.hpp` 为准；修改参数语义时同步更新本表。

## 评测指标契约（`scripts/odyssey/eval_odyssey.py`）

每次评测须同时产出以下指标，禁止只挑单一有利指标汇报：

1. **4-DoF 对齐误差（平移 + 航向对齐）**：`Z RMSE (m)`、`Z max / end (m)`、`XY RMSE (m)`——用于直接暴露 SE(3) 对齐会掩盖的长期倾角与高程漂移。
2. **倾角（必须成对报告）**：`tilt_abs_*`（估计重力方向相对真值重力，反映“相对重力是否水平”）与 `tilt_drift_*`（相对首帧累计倾角，反映轨迹相对起点是否整体转动）。两者可给出相反结论，禁止只报其一。
3. **首帧对齐 APE（Origin-aligned APE）**：与 Odyssey 官方口径一致（不做额外对齐，首帧归一），同时报告重力调平系下的 `XY / Z` 分量（`scripts/step1/metrics_step1.py`）。
4. **100 m RPE 与 KITTI%**：连续不重叠 100 m 段平移误差 RMSE（`official_metrics_ref.py::rpe`）与 100–800 m 平均平移误差百分比；含已知真值跳变的段需剔除或单独标注。
5. **SE(3) 对齐 APE**：6-DoF Umeyama/SE(3) 对齐误差（仅作对照展示“为何标准 SE(3) 会掩盖倾角漂移”）。
6. **运行有效性**：`eff_rate`（实时回放实际倍率）、`coverage_pct` 与匹配帧数；降速或丢帧的运行必须标注。
7. **内部状态诊断（FAST-LIO2 `states.csv`）**：重力向量 `g` 偏移角（列 `51..53`，按 `|z| > 8.5` 校验）、加速度计零偏 `b_a` 范数（列 `48..50`）、陀螺零偏 `b_g`（列 `45..47`）。

## 错误与失效语义

- **离线速度补偿重积分只读 `m300`**：`eval_odyssey.py` 中 `reint_*` 指标硬编码读取 `m300/imu.txt`，对 `refsys` 运行时该指标并非 `refsys` 结果（待修复）。
- **数据完整性校验**：若估计轨迹覆盖里程显著低于真值里程（如中途崩溃），评测脚本必须显式标注截断状态，不得与完整跑通序列混入同一均值。

- **RKO-LIO 离线接口（`scripts/rko/odyssey_rko.py`）**：直接读取 Odyssey Ouster `.bin` 点云与 `m300/imu.txt`（精确 `int64` 纳秒时间戳，单位阵外参），按 `scan_end_ns`（`timestamps.max`）输出 TUM 轨迹；`scripts/odyssey/eval_odyssey.py` 已支持 `--algo rko-lio`，详见 [`docs/design/rko-lio-gravity.md`](./rko-lio-gravity.md)。

## 脚本路径参数

`scripts/odyssey/` 的路径均可覆盖，默认值保持原平台路径以便与历史结果对比：

| 脚本 | CLI 参数 | 环境变量 | 默认值 |
| --- | --- | --- | --- |
| `eval_odyssey.py` | `--gt-fallback-dir` | `ODYSSEY_GT_FALLBACK_DIR` | `/workspace/work/paper-odyssey/gt_reconstructed` |
| `run_odyssey_ros.py` | `--config`、`--launch`、`--player` | `ODYSSEY_FASTLIO2_CONFIG`、`ODYSSEY_FASTLIO2_LAUNCH`、`ODYSSEY_DLIO_CONFIG`、`ODYSSEY_DLIO_LAUNCH`、`ODYSSEY_PLAYER_SCRIPT` | `/workspace/work/paper-odyssey/...` |
| `make_gt_from_refsys.py` | 第 3 个位置参数 | `ODYSSEY_GT_FALLBACK_DIR` | 同上 |

## 全局并发闸门（`scripts/common/slot.sh`）

- 用法：`scripts/common/slot.sh <命令> [参数...]`，返回被包装命令的退出码；宿主机与 `lio-lab` 容器内均可用（槽位锁在仓库 `.slots/`）。
- 放行条件：取得空闲槽位（`SLOT_MAX`，默认 6），且 `MemAvailable >= SLOT_MIN_MEM_MIB`（默认 6144）、全机 `fastlio_mapping|dlio_odom_node|rko_lio_node|lio_sam_mapOpt` 进程数 < `SLOT_MAX_PROCS`（默认 8）；不满足时每 10 s 重试。
- 注意：以 Python 进程运行的 RKO-LIO 不计入进程数（单进程约 0.1 GiB），由内存条件约束。

## Boreas-RT 数据契约（2026-12-05 已在 tunnel 上实测）

- 目录：`/mnt/sata/datasets/boreas-rt/<seq>/`，仅含 `lidar/`、`imu/`、`applanix/`、`calib/`；`_lists/` 保存 S3 清单与校验依据，`<seq>/.download_ok` 表示逐文件大小校验通过。
- 雷达：`lidar/<t_us>.bin`，`float32` × 6 每点 `[x, y, z, intensity, ring, dt]`，`dt` 单位秒、相对扫描中点（约 `±51.7 ms`）、帧内已按时间升序；文件名时间戳为扫描中点（微秒）；单帧时长 `103.3–113.8 ms`。
- IMU：`imu/dmu_imu.csv`（DMU41，约 200 Hz，纳秒时间戳，IMU 系角速度与比力）与等间隔重采样的 `dmu_imu_infilled.csv`；`applanix/imu.csv` 为真值系统内部 IMU，禁止用作算法输入。
- 真值：`applanix/<sensor>_poses.csv`，列 `[t, x, y, z, vx, vy, vz, r, p, y, wz, wy, wx]`（`t` 微秒、ENU 位置与速度、传感器系角速度），由 Applanix 后处理解插值到传感器时间戳。
- 外参：`calib/` 下 `T_*.txt`，所有外感受传感器相对 Velodyne 标定。`T_applanix_lidar` 的旋转为纯偏航（roll/pitch 未标定）；DMU 倒装（z 朝下），`T_lidar_dmu = T_applanix_lidar⁻¹ · T_applanix_dmu`，平移 `[0, 0, −0.28]` m。
- 真值欧拉角约定（实测确定）：`R_enu_lidar = (Rz(heading) · Ry(pitch) · Rx(roll))ᵀ`；`angvel_*` 列为 LiDAR 轴向角速度。
- IMU 断档：`dmu_imu.csv` 有最长 `0.3 s` 的断档，`dmu_imu_infilled.csv` 无断档（数值保留 `1e-4`），适配默认使用后者。

### Boreas-RT 视图（`scripts/boreas/make_view.py`）

- 位置：`/mnt/sata/datasets/boreas-rt-view/<seq>/`，Odyssey 目录布局，不复制点云：`metadata/lidar_timestamps.txt`（帧起点 ns）、`metadata/boreas_scans.txt`（帧起点 → 原始 `.bin`）、`metadata/boreas_view.json`（来源、外参、丢弃帧）、`m300/imu.txt`（DMU 旋转到 LiDAR 轴向、原点在 DMU，Odyssey 20 列格式）、`refsys/lidar_poses_ref.txt`（真值插值到帧起点、相对首帧）、`refsys/gravity_up.txt`（首帧系下的 ENU 上方向 × 9.81）。
- 读点云统一经 `scripts/common/scan_io.py::load_scan(seq_dir, ts_ns)`，返回 Odyssey 列布局 `[x, y, z, t_rel_ns(帧起点), intensity, ring]`。
- 算法外参：FAST-LIO2/VAG `extrinsic_R = I`、`extrinsic_T = [0, 0, 0.28]`；RKO-LIO 只传 `extrinsic_lidar2base`（同一平移）。LIO 输出为 IMU 原点位姿，真值为 LiDAR 原点（杆臂影响 Z 毫米级、XY < 3 cm，评测尚未修正）。
