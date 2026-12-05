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
2. 修复 VAG 初始化：延迟锁定 `g`（先在线估计至收敛再锁），在 `ParkingGarage1` 验证首帧 APE 与首段 RPE 恢复。**若 [ADR-0003（提议）](../decisions/0003-generic-map-insertion-decoupling.md) 被接受，VAG 降为对照方法，本项和第 3 项只为保证对照公平而保留；新方法的观测器会从首个窗口动态估计重力，不依赖静态初始化。**
3. 重力因子扣除 `b_a`，并在开发集注入常值加速度计零偏（如 `±0.1 m/s²`）做敏感性测试。
4. ~~在测试集已有结果上（只读诊断，不调参）定位 `HighwayTunnel2` RPE 与 XY 退化原因。~~ **已完成（2026-12-05）**：原因是 VAG 后验差分速度闭环，导致开阔路段失控，留下永久航向误差。见 `experiments/vag-xy-degradation/REPORT.md`。
5. Boreas-RT 适配与基线跑通：确认调好参数的基线在 Boreas-RT 上确实漂移、VAG 收益可复现（tunnel 适配与冒烟已完成，见 `experiments/boreas-adapter/`；三条序列已全部下载；skyway/freeway 视图与冒烟、Boreas 上的 T1 偏差核查待做）。

### 关卡 1：机理坐实

按 [地图规范漂移设计](./map-gauge-drift.md) 第 5 节的顺序执行，全部只在开发集上进行，每项都事先写明证伪判据：

1. **E1（T2B）**——**基本支持，待进一步检验（2026-12-05，开发集总体支持，W9 roll 例外待解释）**：在 Beltway1 上扫 `W ∈ {3, 5, 7, 9}`（另按预案补测 `W3_L015` 与 `W9` 三次重复）。按事前锁定全局峰口径，W5 `2.15/2.13 Hz`、W7 `1.62/1.56 Hz`、W9 pitch `1.25 Hz`（3/3 重复）按预测下移，W3(L050) 触发 `7.44°` 高增益失稳（全局峰 `0.31 Hz` 失稳包络；事后振铃带 `3.34/3.44 Hz`，降增益 `W3_L015` 全局峰 `3.07/2.66 Hz`），7/8 轴-窗口主峰随 W 迁移，证伪判据未触发；**例外与补充排查**：W9 roll 全局峰在 3/3 次重复中均停在 `2.21 Hz`，roll 严格单调不成立；针对该例外与 `2.27 Hz` 次峰的补充排查在 Beltway1 上已证伪外生窄带源（`H_body`/`H_alias`/`H_speed`），剩余候选解释为 `H_denom`（`C0_base` 分母 roll 谱谷 `0.481`）与 `H_loop`（`W9` 延迟闭环第二旁瓣叠加宽带杠杆臂穿透，`W9_L015` 缩放 `0.116`），证据见 `experiments/e1-window/REPORT.md` 与 `experiments/e1-roll-mode/REPORT.md`。
2. **E2（T1 第 1 条）**：把单帧点云拆成子集分别配准，检验共模项 `b > 0`。离线完成。
3. **E3（T1 第 2、3 条）**：比较漂移律的预测值与实测值，并做 `max_range`/`voxel_size` 消融、`Q_g = 0` 与 `Q_g > 0` 对照。
4. **E4（T3）**：在已有 `states.csv` 和原始 IMU 上离线运行规范不变观测器，检验不变性和 `b_eff` 的可观性（注入零偏、按航向变化 `Δψ` 分组）。
5. 原计划的"倾角阶跃响应"和"三路运动补偿对照"合并进 E5 和 E1/T2A：T2A 的定量检验直接复用 `experiments/rko-mechanism/` 已有的扫描数据。

### 关卡 2：方法验证与副作用

- **E5（M/T4）**：在 FAST-LIO2 和 RKO-LIO 上接入入图钩子，测量以下各项：2° 俯仰阶跃响应、新点入图率 η、地图点到面距离分布、`100 m RPE`、XY、去航向 XY。目标是竖直方向的收益量级与 VAG 相当，而 `100 m RPE` 和 XY 的变化在 ±5% 以内。参数只在开发集确定；若方法需要的参数是物理量，则由传感器规格或开发集局部标定得到。
- 若 η 太小导致入图修正无效，按设计文档的备选方案改为低频、弱权重的倾角先验，并同步更新 ADR-0003。

### 关卡 3：普适性与理论（决定 T-RO / RA-L）

- 用同一份外挂模块接入多种架构：FAST-LIO2、RKO-LIO、DLIO、KISS-ICP，以及 LIO-SAM 或 GLIM 作为因子图对照。在 ≥3 个数据集上用统一协议跑出完整的基线矩阵。
- 理论部分：P1、T1–T4 的完整证明，以及每条预测对应的实验证据。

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
