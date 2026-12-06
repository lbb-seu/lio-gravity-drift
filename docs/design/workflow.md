# 业务流程

本文描述本项目的实验设计与执行流程；日常代码开发与 Git 流程见 [开发流程指南](../development/workflow.md)。投稿目标与关卡判据见 [ADR-0002](../decisions/0002-target-venue-and-gates.md)。

## 已完成阶段

### Step 0：冻结开发集与测试集（ADR-0001）

- 开发集 `Beltway1`、`ParkingGarage1`；冻结测试集为其余 6 条 Odyssey 序列。调参、消融、机理诊断只看开发集。

### Step 1：开发集逐项消融与 λ 扫描（已完成，2026-12-04）

- 10 组配置（`configs/step1/`：`C0_base`、`C1_vagbin_off`、`C2_bacov`、`C3_lockg`、`C4_baclamp`、`L000`–`L050`）× 2 序列 × 3 次重复，报告见 `experiments/step1-lambda-sweep/`。
- 结论：改善约 99% 来自重力因子；按冻结外参（final，见 `experiments/eval-calibration/README.md`）修正后，`Beltway1` 上存在同时压低 Z 且 `100 m RPE` 不劣于 / 略优于基线的 `λ`（`L002–L050` 的 RPE 为 `0.353–0.365 m`，`C0_base` 为 `0.380 ± 0.001 m`；3 次重复配对差：`L002 − C0_base = −0.016 ± 0.001 m`、`L005 − C0_base = −0.027 ± 0.003 m`、`L015 − C0_base = −0.022 ± 0.000 m`、`L050 − C0_base = −0.022 ± 0.005 m`，见 `outputs/eval_fix/reeval_final_by_config.json`、`outputs/eval_fix/reeval_final_summary.csv`）；`ParkingGarage1` 按独立序列外参修正后 `C0_base` 为 `0.310 m`、`L002–L050` 为 `0.361–0.722 m`，但 PG1 竖直与倾角类指标受真值姿态不一致影响只报告、不下结论；VAG 程序关闭 VAG 时与基线一致（代码路径无副作用）。

> **修订（2026-12-06，评测外参口径）**：原结论（未修正真值）称“扫描范围内无同时兼顾 Z 与 `100 m RPE` 的 `λ`”（未修正口径 `Beltway1` RPE `0.577 → 0.632–0.690 m`）；按冻结外参（final，见 `experiments/eval-calibration/README.md`）修正后，`Beltway1` 上 `L002–L050` 为 `0.353–0.365 m`，不劣于 / 略优于 `C0_base`（`0.380 ± 0.001 m`，如 `L050 − C0_base = −0.022 ± 0.005 m`，3 次重复，来源 `outputs/eval_fix/reeval_final_by_config.json`、`reeval_final_summary.csv`），`ParkingGarage1` 为 `C0_base` `0.310 m`、`L002–L050` `0.361–0.722 m`（竖直与倾角类指标因真值姿态不一致只报告、不下结论）。原因：未修正真值缺失 `ΔR_eval`，引入局部 RPE 伪影。

### Step 2 准备：RKO-LIO 复跑与机理拆解（已完成，2026-12-04）

- RKO-LIO `v0.4.3` 离线适配与冒烟：`experiments/rko-smoke/`；机理检验（`min_beta`、`max_expected_jerk` 扫描与 KF 镜像复算）：`experiments/rko-mechanism/`；源码拆解：[RKO-LIO 重力约束拆解](./rko-lio-gravity.md)。
- 分段误差分析工具与结论：`experiments/segment-analysis/`。

## 当前主线：关卡制（ADR-0002）

### 关卡 0：去伪存真与修复硬缺陷（约 2 周）

1. ~~核查 Odyssey `refsys ↔ Ouster` 约 0.32° 俯仰偏差的来源并统一评测口径。~~ **已完成并封箱（2026-12-06，final 方案 B）**：评测外参已冻结为 `ΔR_eval(seq) = R_rig(Ouster←m300，偏航 +0.38°) · R_seq(m300←pose，陀螺手眼)`（全程零 LIO 依赖、按序列标定：`Beltway1` `+0.04/−0.32/+0.23°`、`ParkingGarage1` `+0.05/−0.32/+0.30°`，两条序列均过资格门；见 `experiments/eval-calibration/README.md`、`configs/eval/odyssey_rig_ouster_m300.json`、`configs/eval/odyssey_gt_cal.json` 与 [接口与数据契约](./interfaces.md#评测外参口径)），之后不再修改，测试集只运行一次。评测脚本默认启用 `--gt-cal odyssey`，开发集已按 final 口径全量重评测并一致性核验（`outputs/eval_fix/reeval_final_by_config.json`、`outputs/eval_fix/reeval_final_summary.csv`、`outputs/eval_fix/reeval_final_consistency_check.json`）；`tilt_abs` 与 `tilt_drift` 成对报告、APE 的 XY/Z 分解统一在重力调平系；PG1 竖直与倾角类指标因真值姿态不一致只报告、不下结论。**关卡 0 第 1 项已封箱，下一步是 M-lite**（Boreas-RT 交叉检验待做）。
2. 修复 VAG 初始化：延迟锁定 `g`（先在线估计至收敛再锁），在 `ParkingGarage1` 验证首帧 APE 与首段 RPE 恢复。**若 [ADR-0003（提议）](../decisions/0003-generic-map-insertion-decoupling.md) 被接受，VAG 降为对照方法，本项和第 3 项只为保证对照公平而保留；新方法的观测器会从首个窗口动态估计重力，不依赖静态初始化。**
3. 重力因子扣除 `b_a`，并在开发集注入常值加速度计零偏（如 `±0.1 m/s²`）做敏感性测试。
4. ~~在测试集已有结果上（只读诊断，不调参）定位 `HighwayTunnel2` RPE 与 XY 退化原因。~~ **已完成（2026-12-05）**：原因是 VAG 后验差分速度闭环，导致开阔路段失控，留下永久航向误差。见 `experiments/vag-xy-degradation/REPORT.md`。
5. Boreas-RT 适配与基线跑通：确认调好参数的基线在 Boreas-RT 上确实漂移、VAG 收益可复现（tunnel 适配与冒烟已完成，见 `experiments/boreas-adapter/`；三条序列已全部下载；skyway/freeway 视图与冒烟、Boreas 上的 T1 偏差核查待做）。

> **修订（2026-12-06，评测外参口径）**：原结论（未修正真值）未对 Odyssey 真值施加外参修正；按冻结外参（final，见 `experiments/eval-calibration/README.md`）修正后，关卡 0 第 1 项已封箱，各脚本默认启用 `--gt-cal odyssey`（方案 B 按序列标定），开发集全量重评测与一致性核验已完成（`outputs/eval_fix/reeval_final_by_config.json`、`outputs/eval_fix/reeval_final_summary.csv`、`outputs/eval_fix/reeval_final_consistency_check.json`），下一步推进 M-lite。原因：未修正外参在 RPE、`tilt_abs`、`tilt_drift` 与 `APE_t0` 上引入系统偏差。

### 关卡 1：机理坐实

按 [地图规范漂移设计](./map-gauge-drift.md) 第 5 节的顺序执行，全部只在开发集上进行，每项都事先写明证伪判据：

1. **E1（T2B）**——**E1-v2 加固后：闭环延迟机制获决定性支持，另有约 2.2 Hz 开环漏入成分（2026-12-05，`experiments/e1-v2/REPORT.md`）**。**E1-v2 加固（2026-12-05，`experiments/e1-v2/REPORT.md`，判据事前锁定）**：按锁定规则判定为**混合**。纯延迟实验（`W=5`，后移 `d=1,2,3` 帧）的全局峰 `2.07/2.11 → 1.56/1.52 → 1.29/1.25 → 1.13/1.09 Hz` 逐级下移，纯开环整形无法解释，**为闭环延迟机制提供决定性证据**；关速度补偿无峰，真值速度与 `v_C0` 开环带内功率比 `1.13`。用 `v_C0` 切断回路后 W5 带内功率降为 `1/4.9`、`1/4.3`（95% CI 下限约 2），但 W7/W9 只有 `2.4/3.7`、`1.6/2.0` 倍，PG1 同样未达 4 倍：开环下存在一个与 W 无关的约 `2.1–2.2 Hz` 成分（E1 中 W9 roll 停在 `2.21 Hz` 即由此造成）。事后分析表明它来自窗口斜率估计跟不上 2 Hz 量级的加速度（跟踪比例 `0.07–0.43`），漏入重力观测；双 IMU 检验已确认激励是**刚体车身运动**：`m300` 与 `refsys` 的角速度在该频段相干度约 `1.0`，两者加速度之差 99% 可由刚体杠杆臂 `ω̇×r + ω×(ω×r)` 解释，两条序列独立拟合的杠杆臂一致（`r ≈ (1.17, −0.38, 0.98) m`，`m300` 约高 1 m、前 1.2 m），`m300` 水平加速度在该频段的功率因此是 `refsys` 的 `3.7–13` 倍；不是 IMU 安装振动（`experiments/e1-v2/src22_imu_numbers.json`）。此前 `H_denom`/`H_loop` 的候选解释由此更新。 原 E1：在 Beltway1 上扫 `W ∈ {3, 5, 7, 9}`（另按预案补测 `W3_L015` 与 `W9` 三次重复）。按事前锁定全局峰口径，W5 `2.15/2.13 Hz`、W7 `1.62/1.56 Hz`、W9 pitch `1.25 Hz`（3/3 重复）按预测下移，W3(L050) 触发 `7.44°` 高增益失稳（全局峰 `0.31 Hz` 失稳包络；事后振铃带 `3.34/3.44 Hz`，降增益 `W3_L015` 全局峰 `3.07/2.66 Hz`），7/8 轴-窗口主峰随 W 迁移，证伪判据未触发；**例外与补充排查**：W9 roll 全局峰在 3/3 次重复中均停在 `2.21 Hz`，roll 严格单调不成立；针对该例外与 `2.27 Hz` 次峰的补充排查在 Beltway1 上已证伪外生窄带源（`H_body`/`H_alias`/`H_speed`），剩余候选解释为 `H_denom`（`C0_base` 分母 roll 谱谷 `0.481`）与 `H_loop`（`W9` 延迟闭环第二旁瓣叠加宽带杠杆臂穿透，`W9_L015` 缩放 `0.116`），证据见 `experiments/e1-window/REPORT.md` 与 `experiments/e1-roll-mode/REPORT.md`。
2. **E2（T1 第 1 条）**：**已完成（2026-12-05）**。T1 第 1 条修正为 T1′（慢变共模 × 时间累积），PG1 因真值慢变姿态误差作废，见 `experiments/e2-common-mode/REPORT.md`。之后若要复用真值作姿态参照，先做静止段调平与"真值 − 陀螺"残差核查。
   - **已预注册**（用户同意，2026-12-05）：最终评测时，按 `experiments/e2-common-mode/prelock/PREREG_TEST.md` 对冻结测试集一次性复验 T1′。每条序列先过真值资格门，再判定。
   - **对 E3 的影响**：漂移律的参数改由 `σ_β`、`τ_β` 标定。
3. **E3（T1 第 2、3 条）**：**已完成（2026-12-05）**。
   - 地图棘轮递推可以免参数地复现倾角漂移，漂移以弹道项为主。
   - 常值闭式不成立。
   - 仅修正重力状态治标不治本。
   - 见 `experiments/e3-drift-law/REPORT.md`；E3+ 补强已完成；E3-A、E3-D 已并入测试集预注册（`prelock/PREREG_TEST_E3.md`）。
4. **E4（T3）**：**已完成，锁定判定为 FAIL（2026-12-06）**。在已有 `states.csv` 与原始 IMU 上离线运行观测器的结果表明：T3 核心观测有效，但外层随机游走滤波器失配。
5. 原计划的"倾角阶跃响应"和"三路运动补偿对照"合并进 E5 和 E1/T2A：T2A 的定量检验直接复用 `experiments/rko-mechanism/` 已有的扫描数据。

### 关卡 2：方法验证与副作用

- **E5-A（真值神谕诊断，已完成，2026-12-06）**：在 FAST-LIO2 上接入入图钩子并用真值神谕驱动，表明钩子能有效拉平地图；按冻结外参（final）重评后，`Beltway1` 全段 `100 m RPE` 从未修正口径的 `Z0 0.575 m → A_MAP 0.689 m / A_FULL 0.778 m` 修正为 `Z0 0.374 m → A_MAP 0.390 m / A_FULL 0.390 m`（`+4.2%`，位于 5% 局部精度阈值内；阶跃注入 `A_MAP_STEP_NOTR` 为 `0.450 m`，未修正 `0.825 m`，见 `outputs/eval_fix/reeval_final_by_config.json`），证实旧升高主要为外参伪影、钩子不伤局部精度；`ParkingGarage1` `Z0 0.307 m`、`A_MAP 0.299 m`、`A_FULL 0.361 m`（竖直与倾角类指标因真值姿态不一致只报告、不下结论）。
- **三方会审决定（2026-12-06）**：论文定位转为以机理分析为主；方法采用 **M-lite**（开机调平 + T3 观测核 + `δ = (Δs / L_0) θ̂`，删除 MAP 融合与信赖域；ADR-0003 待更新）。
- **下一步**：在 FAST-LIO2 上实现并评测无神谕的 M-lite，按相同口径验证竖直漂移、`100 m RPE`、XY 与去航向 XY。参数只在开发集确定；若方法需要的参数是物理量，则由传感器规格或开发集局部标定得到。

> **修订（2026-12-06，评测外参口径）**：原结论（未修正真值）下 E5-A 出现明显 `100 m RPE` 升高（`Beltway1` `Z0 0.575 m → A_MAP 0.689 m / A_FULL 0.778 m / A_MAP_STEP_NOTR 0.825 m`）；按冻结外参（final，见 `experiments/eval-calibration/README.md`）修正后，`Beltway1` 为 `Z0 0.374 m → A_MAP 0.390 m / A_FULL 0.390 m`（`+4.2%`，局部精度不受伤，`A_MAP_STEP_NOTR 0.450 m`，来源 `outputs/eval_fix/reeval_final_by_config.json`），`ParkingGarage1` 为 `Z0 0.307 m / A_MAP 0.299 m / A_FULL 0.361 m`（竖直与倾角类指标只报告、不下结论）；结合 E4 锁定 FAIL（核心观测有效、外层滤波器失配）与三方会审，方法简化为 M-lite。原因：未修正真值缺失 `ΔR_eval`；原外层滤波器与 MAP/信赖域为失效点。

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
