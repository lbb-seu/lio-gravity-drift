# 业务流程

本文描述本项目的实验设计与执行流程；日常代码开发与 Git 流程见 [开发流程指南](../development/workflow.md)。投稿目标与关卡判据见 [ADR-0002](../decisions/0002-target-venue-and-gates.md)。

## 已完成阶段

### Step 0：冻结开发集与测试集（ADR-0001）

- 开发集 `Beltway1`、`ParkingGarage1`；冻结测试集为其余 6 条 Odyssey 序列。调参、消融、机理诊断只看开发集。

### Step 1：开发集逐项消融与 λ 扫描（已完成，2026-12-04）

- 10 组配置（`configs/step1/`：`C0_base`、`C1_vagbin_off`、`C2_bacov`、`C3_lockg`、`C4_baclamp`、`L000`–`L050`）× 2 序列 × 3 次重复，报告见 `experiments/step1-lambda-sweep/`。
- 结论：改善约 99% 来自重力因子；扫描范围内无同时兼顾 Z 与 `100 m RPE` 的 `λ`；VAG 程序关闭 VAG 时与基线一致（代码路径无副作用）。

### Step 2 准备：RKO-LIO 复跑与机理拆解（已完成，2026-12-04）

- RKO-LIO `v0.4.3` 离线适配与冒烟：`experiments/rko-smoke/`；机理检验（`min_beta`、`max_expected_jerk` 扫描与 KF 镜像复算）：`experiments/rko-mechanism/`；源码拆解：[RKO-LIO 重力约束拆解](./rko-lio-gravity.md)。
- 分段误差分析工具与结论：`experiments/segment-analysis/`。

## 当前主线：关卡制（ADR-0002）

### 关卡 0：去伪存真与修复硬缺陷（约 2 周）

1. 核查 Odyssey `refsys ↔ Ouster` 约 0.32° 俯仰偏差的来源（开发集已完成：刚性外参俯仰残差约 `0.30–0.40°`，见 `experiments/gt-pitch-offset/`；LiDAR 去地面手眼标定与 Boreas-RT 交叉检验待做）；统一评测口径（`tilt_abs` 与 `tilt_drift` 成对报告、APE 的 XY/Z 分解统一在重力调平系）。
2. 修复 VAG 初始化：延迟锁定 `g`（先在线估计至收敛再锁），在 `ParkingGarage1` 验证首帧 APE 与首段 RPE 恢复。
3. 重力因子扣除 `b_a`，并在开发集注入常值加速度计零偏（如 `±0.1 m/s²`）做敏感性测试。
4. 在测试集已有结果上（只读诊断，不调参）定位 `HighwayTunnel2` RPE 与 XY 退化原因。
5. Boreas-RT 适配与基线跑通：确认调好参数的基线在 Boreas-RT 上确实漂移、VAG 收益可复现（tunnel 适配与冒烟已完成，见 `experiments/boreas-adapter/`；skyway/freeway、Boreas 上的 T1 偏差核查待做）。

### 关卡 1：机理坐实

1. 倾角阶跃响应：注入约 2° 初始俯仰误差，比较 FAST-LIO2（含锁 `g`/限 `b_a`）、RKO-LIO、VAG 的恢复行为；附加“降低 LiDAR 量测权重”对照检验地图棘轮。
2. 同一代码库三路运动补偿对照：重力因子框架不变，运动加速度来源分别取 0、闭环低通（复现 RKO-LIO 机理）、开环 LiDAR 差分（VAG）。
3. FAST-LIO2 漂移过程内部状态遥测（点到面残差、更新前后俯仰修正量、`b_a` 轨迹）。

### 关卡 2：消除副作用

- 以原则性方法（重力仅提供低频倾角锚定、LiDAR 速度退化时降低运动补偿权重等）使 `100 m RPE` 与 XY 不劣于基线（目标 ±5% 以内，隧道不退化），参数只在开发集确定。

### 关卡 3：普适性与理论（决定 T-RO / RA-L）

- 多架构（IEKF：FAST-LIO2；因子图：LIO-SAM 或 GLIM；修复版 RKO-LIO），≥3 个数据集，统一协议的完整基线矩阵；形式化分析（可观性与开环/闭环频域推导）。

### 冻结与最终评测

1. 冻结全部代码与单一套参数。
2. 一次性跑 Odyssey 6 条冻结测试集、Boreas-RT 冻结测试序列与 Newer College 检验，在线 ROS 算法每组重复 3 次报告均值 ± 标准差，确定性算法注明 `deterministic`。

## 基线与对比原则

- 所有方法关闭回环、GNSS 与地图先验，使用同一路原始点云与 6 轴 IMU、同一评测脚本。
- 必须对比：KISS-ICP、FAST-LIO2、DLIO、RKO-LIO（默认 + `initialization_phase=true`）、arXiv 2609.13675 的固定 `g`/`b_a` 与重力方向因子设置、LIO-SAM（关回环）或 GLIM；另加一个“标准重力因子”基线，证明收益来自开环解耦而非“多加了重力因子”。
- 加分项：一个地面约束方法（如 LeGO-LOAM 关回环或地面平面因子），用于坡道/高架“防压平”剖面对比。
- 不进主表：GaRLIO（需 4D 雷达）、GNSS/气压计/地图先验方法，仅在相关工作中讨论。
- 禁止混用官方论文表格数字与自跑数字下结论。

## 异常与恢复

- **ROS 节点未响应 `SIGINT`**：运行器按输出目录标记清理残留 `fastlio_mapping`、`dlio_odom_node`、`roscore`，只结束本任务启动的进程，禁止宽匹配 `pkill -f`。
- **内存低于安全阈值**：`scripts/common/slot.sh` 在 `MemAvailable < 6144 MiB` 时阻塞新任务启动。
- **实时回放降速**：`eff_rate` 明显低于设定倍率或覆盖率下降的运行需标注，必要时重跑。
- **`states.csv` 尾行截断**：评测脚本自动丢弃残缺尾行。
- **DLIO 提前退出**：评测必须报告覆盖时长与帧数占比，截断轨迹不得与完整序列混合平均。
- **真值跳变**：比较 RPE 时剔除或单独标注已知真值跳变段（见项目概览）。

## 验收场景

- **长期漂移控制**：冻结测试集与跨数据集上，4-DoF Z RMSE 与长期 roll/pitch 误差相对未锚定基线降低 1–2 个数量级。
- **局部精度不退化**：`100 m RPE` 与水平 XY 不劣于对应基线（目标 ±5%），首帧对齐 APE 同时报告 XY/Z 分量。
- **可复现性**：指标可由仓库内冻结代码、配置与脚本复现；无内存泄漏或残留进程。
