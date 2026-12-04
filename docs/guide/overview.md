# 项目概览

LIO 长距离重力与倾角漂移研究

面向多公里级激光惯性里程计（LIO）的长期倾角与高程漂移机理分析、速度补偿重力锚定（VAG）原型与可复现实验基准。

## 研究目标与目标期刊

- **核心问题**：多公里级无回环驾驶中，纯 LiDAR 里程计（KISS-ICP）与主流 LIO（FAST-LIO2、DLIO，即使搭载导航级 RLG IMU）均出现系统性的 roll/pitch 累积与几十至上千米级高程漂移；标准 SE(3) 对齐评测与短距离数据集会掩盖该现象。
- **研究目标**：
  1. 厘清倾角漂移的产生来源（LiDAR 局部配准误差）与 IMU 未能抑制漂移的耦合机理（`(g, b_a)` 零空间吸收 + 局部地图棘轮效应）。
  2. 设计并验证最小化、可迁移的在线重力锚定机制，在不恶化局部 `100 m RPE` 与短序列精度的前提下，将多公里级高程漂移和长期倾角限制在有界范围内。
  3. 与现有带重力约束的 LIO 基线（如 RKO-LIO）在同一评测协议下进行对照。
- **目标发表载体**：优先面向 **IEEE RA-L**；仅在理论推导、方法突破与完整对照全部成立后再评估更高档期刊。

## 当前实证状态（截至 2026-12-04）

### 已确认的实验事实

- **Odyssey（IJRR 2026）基线复现**：在 8 条序列（`0.60 km ~ 19.46 km`）上，FAST-LIO2、DLIO 与 KISS-ICP 随行驶距离均出现严重 4-DoF 高程漂移（如 `Suburb1` 101 m、`Highway1` 381.7 m、`HighwayTunnel2` 924.3 m），且 `Beltway1` 使用导航级 RLG (`refsys`) 仍漂移 `8.15 m`（`3.01°`）。
- **单锁重力不足**：仅锁定 `g`（`vag_A1_lockg.yaml`）在 `Beltway1` 上 `4-DoF Z` 基本不变（`7.15 m -> 7.16 m`），`b_a` 增大吸收倾角误差。
- **VAG-FAST-LIO2 与 VAG-DLIO 原型大幅压低长期 Z 漂移**：`vag_v2_lam050.yaml` 在盲测长序列 `Highway1` 将 4-DoF Z 从 `381.7 m` 降至 `2.64 m`（首帧对齐 APE `655.7 m -> 57.5 m`，官方 RKO-LIO 为 `518.07 m`）；在 `HighwayTunnel2` 将 4-DoF Z 从 `924.3 m` 降至 `5.95 m`（首帧对齐 APE `1277.1 m -> 556.5 m`，官方 RKO-LIO 为 `590.45 m`，两者基本持平）。
- **已暴露的关键缺陷**：在全部已测 Odyssey 序列上，当前 `vag_v2_lam050.yaml` 导致 `100 m RPE` 相比 FAST-LIO2 基线全面退化（如 `ParkingGarage1` `0.28 -> 0.67`，`Highway1` `0.53 -> 0.91`，`HighwayTunnel2` `0.64 -> 1.49`）；短序列首帧对齐 APE 在 `ParkingGarage1`（`0.40 -> 1.43 m`）与 `InnerCity1`（`12.68 -> 19.43 m`）也变差；`Auto-VAG` 在 `Highway1`/`HighwayTunnel2` 出现明显退化。

### 尚未证实的假设（严格标为待验证）

- `100 m RPE` 退化的根因是否主要是权重 `lambda = 0.5` 偏强，还是存在不可调和的“频域两难”——**待通过开发集单参数扫 `lambda` 实验判定**。
- `ParkingGarage1` 首帧对齐 APE 恶化的误差分解（XY / Z / 初始航向误差占比）——**待验证**（真值已确认该序列前 0.5 s 平均速度仅 `0.14 m/s`，不能归因于动态起步）。
- `Auto-VAG` 在高速公路序列退化的日志级原因（匹配转弯对与在线偏置估计轨迹）——**待验证**。
- 官方 `RKO-LIO` 在统一对齐方式与评测脚本下的实测对比结果——**待复跑验证**。

## 范围、数据与约束

- **开发集 / 测试集划分（ADR-0001）**：
  - 开发集（仅允许在此调参与诊断）：`Beltway1`（1.76 km）、`ParkingGarage1`（0.60 km）。
  - 冻结测试集（最终冻结参数评测）：`Suburb1`、`CountryRoad1`、`ForestRoad1`、`InnerCity1`、`Highway1`、`HighwayTunnel2`。
- **补充案例**：Bunker 实车数据（存在 `7°/s` 陀螺偏置与 20–40 ms 延迟尖峰）仅作为工程异常退化案例，不作为主评测基准。
- **运行环境与资源约束**：宿主机 `9950x`（Ubuntu 24.04，30 GiB 内存，共享环境），算法构建使用 `local/curl-lio-noetic-tools:20261008`，运行使用 `local/lio-lab:noetic`。严禁并行运行多组重型 LIO 任务，启动前检查 `MemAvailable >= 4096 MiB`。
- **业务技术栈**：C++14/17（ROS Noetic / Catkin / Eigen3 / PCL 1.10）、Python 3（评测与数据流回放）、Bash；Node.js 仅用于 VitePress 文档站。

## 文档是设计基线

架构、接口、实验流程、参数契约或设计决策变化时，在同一项工作中同步更新 `docs/`。详细规则见 `.agents/skills/sync-project-design-docs/SKILL.md`。
