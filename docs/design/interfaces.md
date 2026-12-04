# 接口与数据契约

## 通用约定

- **坐标系与单位**：位置单位 `m`，速度 `m/s`，加速度 `m/s^2`，角速度 `rad/s`，评测报告中倾角单位为度（`deg`），时间戳为 Unix 秒（`float64`）。
- **传感器对齐前提（Odyssey）**：已核验 `m300`（250 Hz MEMS）与 `refsys`（200 Hz RLG）均已预变换至 Ouster OS1-128 原点（姿态偏差 `< 0.06°`，平移 `< 0.1 mm`，PPS 硬件同步）。
- **配置文件格式**：ROS YAML 与 Launch 文件，存放在 `configs/`。

## VAG 核心参数契约（`vag_gravity_anchor.hpp`）

主要配置项定义在 `configs/vag/*.yaml` 与 `algorithms/vag-fast-lio2/FAST_LIO/src/laserMapping.cpp`、`algorithms/vag-dlio/direct_lidar_inertial_odometry/src/dlio/odom.cc` 中：

| 参数名（ROS param） | 含义 | 当前实验常用值 / 范围 |
| --- | --- | --- |
| `vag/enable` / `grav_factor_en` | 是否启用 VAG 在线重力锚定 | `true` / `false`（按配置文件区分） |
| `vag/lambda` / `grav_factor_lambda` | 重力约束权重 | Step 1 计划扫描 `{0.0, 0.02, 0.05, 0.15, 0.50}` |
| `vag/ba_max_norm` | 加速度计零偏范数硬限幅（`m/s^2`） | `0.05`（Odyssey），待在 Step 1 单独消融 |
| `vag/auto_bias_en` | 是否启用基于转弯对的在线加速度计零偏辨识 | 当前在 Highway 存在退化，默认需谨慎关闭待诊断 |

> 具体完整参数名与默认值以 `configs/vag/vag_v2_lam050.yaml`、`configs/vag/dlio_vag_odyssey.yaml` 及 `vag_gravity_anchor.hpp` 源码为准；若 Step 1 改造参数命名，需同步更新本表。

## 评测指标契约（`scripts/odyssey/eval_odyssey.py`）

每次评测须同时产出以下指标，禁止只挑单一有利指标汇报：

1. **4-DoF 对齐误差（平移 + 航向对齐）**：`Z RMSE (m)`、`Z max / end (m)`、`XY RMSE (m)`、`Tilt RMSE / max (deg)`——用于直接暴露 SE(3) 对齐会掩盖的长期倾角与高程漂移。
2. **首帧对齐 APE（Origin-aligned APE）**：固定初始位姿对齐后的 3D ATE RMSE（与 Odyssey 官方口径对齐，同时建议分拆 `XY / Z / 初始航向`）。
3. **100 m RPE（相对位姿误差）**：每 100 m 路段的平移/旋转相对误差——用于检测局部高频噪声注入或前端退化。
4. **SE(3) 对齐 APE**：6-DoF Umeyama/SE(3) 对齐误差（仅作对照展示“为何标准 SE(3) 会掩盖倾角漂移”）。
5. **内部状态诊断（FAST-LIO2 `states.csv`）**：重力向量 `g` 偏移角（列 `51..53`，按 `|z| > 8.5` 校验）、加速度计零偏 `b_a` 范数（列 `48..50`）、陀螺零偏 `b_g`（列 `45..47`）。

## 错误与失效语义

- **脚本路径契约（待统一）**：历史迁入脚本默认指向 `/workspace/work/paper-*`；在统一重构脚本 CLI 参数前，直接从本仓库根目录执行旧脚本可能因路径不存在而失败，需显式传入路径或先完成脚本路径参数化。
- **数据完整性校验**：若估计轨迹覆盖里程显著低于真值里程（如中途崩溃），评测脚本必须显式标注截断状态，不得与完整跑通序列混入同一均值。
