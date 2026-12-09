# 项目概览

LIO 长距离重力与倾角漂移研究

面向多公里级激光惯性里程计（LIO）的长期倾角与高程漂移机理分析、速度补偿重力锚定（VAG）原型与可复现实验基准。

> **项目状态：已收尾（2026-12-09）**——重力补偿 / 地图倾角研究线已停止，本地工作树、构建目录与非归档大产物已清理，完整结论与归档规则见 [ADR-0005：项目收尾与研究结论汇总](../decisions/0005-project-closure.md)。

## 研究目标与目标期刊

- **核心问题**：多公里级无回环驾驶中，纯 LiDAR 里程计（KISS-ICP）与主流 LIO（FAST-LIO2、DLIO、RKO-LIO，即使搭载导航级 RLG IMU）均出现系统性的 roll/pitch 累积与几十至上千米级高程漂移；标准 SE(3) 对齐评测与 100 m RPE 会掩盖该现象。
- **核心论点（工作表述，2026-12-05 更新，待 E1–E5 实验坐实）**：重力本可以锚定 roll/pitch，但增量式 scan-to-map LIO 把地图当作零不确定度的绝对参照，连本该可观的 2 维重力子空间也锁在了逐渐倾斜的地图上（"可观性饥饿"，地图棘轮由此而来）。现有的重力约束之所以失效，是因为它们用 LIO 自身的后验状态去构造观测：RKO-LIO 的体加速度 KF 把倾角误差当作运动吸收掉（已实证），VAG 的后验差分速度形成延迟闭环、引发共振（E1-v2 纯延迟实验给出决定性证据；另有约 2.2 Hz 的开环漏入成分，见 `experiments/e1-v2/REPORT.md`）。**早期"LiDAR 位姿差分速度是开环来源"的说法有误**：VAG 差分用的是滤波器后验位姿，属于闭环。理论框架与方法见 [地图规范漂移设计](../design/map-gauge-drift.md)。
- **研究目标**（按 [ADR-0003（提议）](../decisions/0003-generic-map-insertion-decoupling.md) 更新）：
  1. 用开发集上可证伪的实验坐实上述机理（T1–T2：共模信息高估、棘轮漂移律、两类内生失效）。
  2. 提出一个通用方法，所有 LIO 只需两个钩子即可接入：外挂一个规范不变的重力观测器，把"入图位姿"与"配准位姿"解耦，在线让地图本身与重力保持一致。目标是竖直方向（Z、roll/pitch）漂移降低 1–2 个数量级，同时 `100 m RPE`、水平 XY 与航向都不劣于基线。VAG 降为对照方法。
  3. 在至少 2–3 个数据集、4 类 LIO 架构与各类重力约束基线上统一评测。
- **目标发表载体**：按 [ADR-0002](../decisions/0002-target-venue-and-gates.md) 的关卡制推进——按 T-RO 标准打磨，根据关卡结果最终选择 **T-RO** 或 **RA-L**（或“纯会议 → T-RO”）。注意：已发表的 RA-L 不能再扩展投 T-RO。

## 当前实证状态（截至 2026-12-06）

### 已确认的实验事实

- **Odyssey 基线复现**：8 条序列（`0.60 ~ 19.46 km`）上 FAST-LIO2、DLIO、KISS-ICP 均出现严重 4-DoF 高程漂移（如 `Highway1` 381.7 m、`HighwayTunnel2` 924.3 m）；`Beltway1` 使用导航级 RLG（`refsys`）仍漂移 `8.15 m`。
- **逐项消融（Step 1，开发集，3 次重复，`experiments/step1-lambda-sweep/`）**：零偏随机游走 `b_acc_cov 1e-4→1e-6`、锁 `g`、`ba_max_norm=0.05` 三项合计对 Z 漂移的贡献约 1%（`Beltway1` 4-DoF Z `7.12 → 7.04 m`）；约 99% 的改善来自重力观测因子（`λ=0.5`：`0.95 m`）。因此 FAST-LIO2 的漂移**不能**归因于 `(g, b_a)` 零空间吸收。
- **λ 扫描**：按冻结外参（final，见 `experiments/eval-calibration/README.md`）修正后，`Beltway1` 上存在同时压低 Z 且 `100 m RPE` 不劣于 / 略优于基线的取值：`L002–L050` 的 `100 m RPE` 为 `0.353–0.365 m`（`C0_base` 为 `0.380 ± 0.001 m`；3 次重复配对差：`L002 − C0_base = −0.016 ± 0.001 m`、`L005 − C0_base = −0.027 ± 0.003 m`、`L015 − C0_base = −0.022 ± 0.000 m`、`L050 − C0_base = −0.022 ± 0.005 m`，变化 `−7.2%` 至 `−4.1%`，见 `outputs/eval_fix/reeval_final_by_config.json`、`outputs/eval_fix/reeval_final_summary.csv`）；`ParkingGarage1` 按独立序列外参修正后 `C0_base` 为 `0.310 m`、`L002–L050` 为 `0.361–0.722 m`，但 PG1 竖直与倾角类指标受真值姿态不一致影响只报告、不下结论。
- **冻结参数盲测（`experiments/highway-blind/`）**：`Highway1` 4-DoF Z `381.7 → 2.64 m`（首帧 APE `655.7 → 57.5 m`，官方 RKO-LIO `518 m`）；`HighwayTunnel2` 4-DoF Z `924.3 → 5.95 m`（首帧 APE `1277 → 556 m`，官方 RKO-LIO `590 m`，基本持平，剩余误差几乎全在水平方向）。
- **RKO-LIO 机理（`experiments/rko-mechanism/`）**：默认参数下体加速度 KF 用漂移姿态 `R_est` 构造观测，`Beltway1` 上吸收 91.5% 的低频倾角误差，约束开/关几乎无差别；冻结 KF 后 `ParkingGarage1` 螺旋坡道 RPE 恶化约 2.2 倍（未修正口径为 2.5 倍，见 `outputs/eval_fix/rerun_final/rko/summary.csv`）。
- **`ParkingGarage1` 首帧 APE 退化根因**：起步即在加速（0.5 s 时 `0.29 m/s`，2 s 时 `0.99 m/s`），静态初始化的 `g_init` 偏离真值 2.44° 并被 `lock_gravity` 锁死，整个世界系倾斜；退化集中在首个 100 m。**更正**：早期“前 0.5 s 平均速度仅 0.14 m/s，不能归因于动态起步”的判断有误（低速 ≠ 零加速度）。
- **已知副作用（必须修复）**：未修正评测外参口径下观察到的全序列 `100 m RPE` 升高是外参伪影与闭环代价的叠加（按 final 外参修正后 `Beltway1` 上 `L002–L050` 均不劣于 / 略优于基线，见 `outputs/eval_fix/reeval_final_by_config.json`）；`HighwayTunnel2` 出隧道后的开阔段失控是真实退化（水平 XY `119.5 → 140.7 m`，4-DoF 仅位置口径不受外参影响）；`ParkingGarage1` 动态起步初始化锁错 `g` 导致的首段退化不变。
- **VAG 水平 XY 变差的机理（2026-12-05，`experiments/vag-xy-degradation/`）**：
  - **闭环来源**：重力观测用滤波器后验位置差分出的速度来补偿运动，构成闭环。
  - **开发集上的振铃**（Beltway1）：λ=0.5 时，横滚/俯仰更新量在 2.1 Hz 出现谱峰，1.5–3 Hz 频段占比从 30–34% 升到 56–67%；每帧姿态更新量 `0.013° → 0.086°`；有效特征减少 11%。
  - **开阔路段的失控**：Boreas tunnel 上为 14.4°，`HighwayTunnel2` 上为 18.2°。
  - **用 GT 速度重算**：重力观测误差中位数约 0.9°。说明重力锚定本身成立，问题出在观测的构造方式。
  - **XY 损失主要来自航向**：把航向误差去掉后重新积分（去航向反事实），`HighwayTunnel2` 上 VAG 的 XY 为 `12.7 m`，FL2 为 `114 m`；Boreas 上分别为 `0.67 m` 和 `0.19 m`。
- **原版 FAST-LIO2 的地图系重力会过度自信（已证实）**：重力状态没有过程噪声，`σ_g` 坍缩到 `0.011°`，在线 g 的误差却停在 `1.70°`（Beltway1），单自由度近似的 NEES 约 `2.3×10⁴`。用这个在线 g 只调平输出时，Beltway1 的 Z 从 `7.15` 降到 `5.89 m`，ParkingGarage1 从 `0.45` 降到 `0.15 m`。这一条只作为诊断依据，因为只调平输出不能修正地图。

> **修订（2026-12-06，评测外参口径）**：原结论（未修正真值）称“λ 扫描范围内无兼顾 Z 与 `100 m RPE` 的取值（`Beltway1` RPE `0.577 → 0.632–0.690 m`）”且“VAG 在全部 Odyssey 序列上恶化 `100 m RPE`（如 `HighwayTunnel2` `0.64 → 1.49 m`）”；按冻结外参（final，见 `experiments/eval-calibration/README.md`）修正后，`Beltway1` 上 `L002–L050` 的 `100 m RPE` 为 `0.353–0.365 m`，不劣于 / 略优于 `C0_base`（`0.380 ± 0.001 m`，如 `L050 − C0_base = −0.022 ± 0.005 m`，3 次重复，来源 `outputs/eval_fix/reeval_final_by_config.json`、`reeval_final_summary.csv`）；`ParkingGarage1` 为 `C0_base` `0.310 m`、`L002–L050` `0.361–0.722 m`（竖直与倾角类指标因真值姿态不一致只报告、不下结论）；`HighwayTunnel2` 开阔段失控与 `ParkingGarage1` 首段退化结论不变。原因：未修正真值缺失 `ΔR_eval`（`Beltway1` `+0.04/−0.32/+0.23°`、`PG1` `+0.05/−0.32/+0.30°`），在直道每 100 m 引入竖直与横向 RPE 伪影，且基线漂移恰好部分抵消该伪影。

### 已核实的实现与评测事实

- **VAG 重力因子未扣除 `b_a`**：`vag_gravity_anchor.hpp::prepareScan()` 只做 `acc_scale` 与 `b_g` 补偿，未减去滤波器 `b_a`。因此 `ba_max_norm` 不影响重力因子；在零偏较大的 IMU 上，直道中 `b_a` 与倾角耦合（`0.1 m/s² ≈ 0.58°`）会直接进入姿态。待修复与验证。
- **倾角口径必须成对报告**：同一次运行 `tilt_abs`（相对重力）与 `tilt_drift`（相对首帧）可以给出相反结论（按冻结外参 final 修正后，`ParkingGarage1` 上 VAG `L050` 为 `0.39° / 2.68°`、基线 `C0_base` 为 `2.60° / 0.40°`，PG1 倾角类指标受真值姿态不一致影响只报告、不下结论；`Beltway1` 上 `C0_base` 为 `1.88° / 1.90°`、`L050` 为 `0.16° / 0.18°`，见 `outputs/eval_fix/reeval_final_by_config.json`）。早期报告只引用 `tilt_abs`，夸大了 VAG 的倾角改善。
- **Odyssey 真值外参偏差（已封箱为 final 方案 B，2026-12-06）**：零里程计独立标定采用方案 B：`ΔR_eval(seq) = R_rig(Ouster←m300，偏航 +0.38°) · R_seq(m300←pose，陀螺手眼)`，全程不依赖里程计、按序列标定并过资格门（`Beltway1` 合成 RPY `+0.04 / −0.32 / +0.23°`，`ParkingGarage1` `+0.05 / −0.32 / +0.30°`，均 PASS，已封箱，见 `experiments/eval-calibration/README.md`）。光束圆锥畸变约 `−0.1°`，与距离无关，不是主因。评测脚本默认启用 `--gt-cal odyssey`（读取冻结 `configs/eval/odyssey_gt_cal.json`），开发集已全量重评测（`outputs/eval_fix/reeval_final_by_config.json`、`reeval_final_summary.csv`、`reeval_final_consistency_check.json`）；PG1 竖直与倾角类指标因真值姿态不一致只报告、不下结论。**此外，Odyssey 官方 RPE 很可能每 100 m 含约 `0.4 m` 外参偏航伪影**（来自未补偿的 Ouster↔refsys 安装偏航与俯仰）。详见 [接口与数据契约](../design/interfaces.md#评测外参口径)。
- **LIO 主配置 `extrinsic_R = I` 与敏感性对照（2026-12-06）**：LIO 配置 `extrinsic_R = I` 符合 Odyssey 官方约定（官方未提供 `m300↔Ouster` 外参），零里程计实测安装偏航约 `0.38°`。敏感性对照（`outputs/sens_extrinsic/summary.json`，12 次运行）显示，改正外参后 `C0` 的 Z/ATE 变化 `< 1.5%`；`Beltway1` 的 4-DoF XY 约 `+12%`（`+0.07 m`）；`L050` 的 Z `−17%`；`L050` 相对 `C0` 的定性结论不变。主配置保持 `I`，论文中给出敏感性表。
- **真值异常**：`Beltway1` `refsys/lidar_poses_ref.txt` 第 438→439 帧（0-based）有 `dz = -1.085 m` 单帧跳变；`ParkingGarage1` 第 485→486 帧有 `-0.205 m` 跳变。比较 RPE 时须剔除或单独标注。**更正（E2，2026-12-05）**：这两处不是单帧跳变，而是此后**持续保留**的位置阶跃，Beltway1 第 438 帧超出量为 `[−0.19, −0.27, −1.05] m`，PG1 第 485 帧为 `[0.07, 0.00, −0.25] m`，没有伴随旋转阶跃。用真值拼地图前必须先修复。
- **`ParkingGarage1` 真值有约 0.1° 的慢变姿态误差（E2 v6，2026-12-05）**：E2 的共模与"真值 − refsys 陀螺"残差强相关（−0.5 至 −0.78）；静止段用加速度计调平，各次停车之间也漂了约 0.1°。因此 PG1 上一切用真值比较倾角或姿态的结论都要打折；Z 指标是否受影响待验证。Beltway1 未发现此问题。

> **修订（2026-12-06，评测外参口径）**：原结论（未修正真值）称“主表仍用官方原始真值”，且 `ParkingGarage1` 倾角示例为 VAG `0.48° / 2.40°`、基线 `2.59° / 0.47°`；按冻结外参（final，见 `experiments/eval-calibration/README.md`）修正后，`--gt-cal odyssey` 为默认口径并已封箱，开发集全量重评测得 `ParkingGarage1` 上 VAG `L050` `0.39° / 2.68°`、基线 `C0_base` `2.60° / 0.40°`（因真值姿态不一致只报告、不下结论），`Beltway1` 上 `C0_base` `1.88° / 1.90°`、`L050` `0.16° / 0.18°`（来源 `outputs/eval_fix/reeval_final_by_config.json`）。原因：未修正口径在 RPE、`tilt_abs`、`tilt_drift` 与 `APE_t0` 上引入系统偏差。

### 尚未证实的假设（待验证）

- **T2B 延迟微分共振（E1-v2 更新，2026-12-05）**：**E1-v2 加固（2026-12-05，`experiments/e1-v2/REPORT.md`，判据事前锁定）**：按锁定规则判定为**混合**。纯延迟实验（`W=5`，后移 `d=1,2,3` 帧）的全局峰 `2.07/2.11 → 1.56/1.52 → 1.29/1.25 → 1.13/1.09 Hz` 逐级下移，纯开环整形无法解释，**为闭环延迟机制提供决定性证据**；关速度补偿无峰，真值速度与 `v_C0` 开环带内功率比 `1.13`。用 `v_C0` 切断回路后 W5 带内功率降为 `1/4.9`、`1/4.3`（95% CI 下限约 2），但 W7/W9 只有 `2.4/3.7`、`1.6/2.0` 倍，PG1 同样未达 4 倍：开环下存在一个与 W 无关的约 `2.1–2.2 Hz` 成分（E1 中 W9 roll 停在 `2.21 Hz` 即由此造成）。事后分析表明它来自窗口斜率估计跟不上 2 Hz 量级的加速度（跟踪比例 `0.07–0.43`），漏入重力观测；双 IMU 检验已确认激励是**刚体车身运动**：`m300` 与 `refsys` 的角速度在该频段相干度约 `1.0`，两者加速度之差 99% 可由刚体杠杆臂 `ω̇×r + ω×(ω×r)` 解释，两条序列独立拟合的杠杆臂一致（`r ≈ (1.17, −0.38, 0.98) m`，`m300` 约高 1 m、前 1.2 m），`m300` 水平加速度在该频段的功率因此是 `refsys` 的 `3.7–13` 倍；不是 IMU 安装振动（`experiments/e1-v2/src22_imu_numbers.json`）。此前 `H_denom`/`H_loop` 的候选解释由此更新。 以下为原 E1 记录：E1 扫 VAG 滑窗 `W ∈ {3, 5, 7, 9}`，**开发集总体支持（W9 roll 例外，待解释）**。按事前锁定全局峰口径，W5 `2.15/2.13 Hz`、W7 `1.62/1.56 Hz`、W9 pitch `1.25 Hz`（3/3 重复）按预测迁移，W3(L050) 触发 `7.44°` 失稳、全局峰落在 `0.31 Hz` 失稳包络（事后振铃带 `3.34/3.44 Hz`，降增益 `W3_L015` 全局峰 `3.07/2.66 Hz`），7/8 轴-窗口主峰随 W 迁移，证伪判据未触发；**例外与补充排查**：W9 roll 全局峰在 3/3 次重复中均停在 `2.21 Hz`，roll 严格单调不成立；E1 补充排查已在事前锁定判据下在 Beltway1 上证伪外生窄带假设（`H_body`/`H_alias`/`H_speed`），剩余候选解释为 `H_denom`（`C0_base` 分母 roll 谱谷 `0.481`）与 `H_loop`（`W9` 延迟闭环第二旁瓣叠加宽带杠杆臂穿透），`W=7/9`（含 `W9_L015`）仍使 `100 m RPE` 与 XY 劣化。见 `experiments/e1-window/REPORT.md` 与 `experiments/e1-roll-mode/REPORT.md`。
- **地图规范漂移理论 T1、T3–T4 与入图解耦方法 M**（[设计](../design/map-gauge-drift.md)）：T2B 的闭环延迟机制经 E1-v2 获决定性支持，约 2.2 Hz 开环漏入成分已查明来自车身角运动经杠杆臂放大的加速度，E2 修正了 T1 第 1 条：`𝒪(N)` 的系数小，成立的是"慢变全帧共模 × 时间累积"（T1′），属 Beltway1 单序列证据。E3 表明：给定在线年龄核，地图棘轮递推不拟合任何参数即可复现倾角漂移，漂移以机体系常值偏差的弹道累积为主；常值闭式不成立；仅修正重力状态无效。以上均为 Beltway1 单序列证据，锥形畸变注入暴露出递推漏掉了闭环增益。其余命题待 E4–E5 证实或证伪；最大的风险是新点入图率 η 太小，入图修正拉不动 LIO。
- **`HighwayTunnel2` XY 退化**：已诊断，原因是上述 VAG 闭环失控加上永久航向误差。原先"隧道纵向退化"的推测不成立：隧道内部是稳定的，失控发生在出隧道后的开阔路段。仍待核实的是 Neon 给出的杠杆臂 `L_eff` 临界值与航向误差的逐项分解。
- **我们复跑的 RKO-LIO 指标优于 Odyssey 官方表 2–3 倍**（版本、参数或评测口径差异）——待查清，在此之前不得混用官方表数字与自跑数字下结论。

## 当前实证状态增补（2026-12-07 至 2026-12-08）

- **IE-v2 盲测 FAIL（1/6）**：见 `experiments/blind/REPORT.md`。
  - 高程大幅改善：Highway1 的 Z 从 394.8 m 降到 2.60 m，CountryRoad1 从 67.6 m 降到 1.22 m。
  - 但 InnerCity1 的 100 m RPE、CountryRoad1 的 XY、ForestRoad1 的 RPE、Boreas 两条序列的倾角，都没有通过门限。
  - 盲测后的数据重新划分见 [ADR-0004](../decisions/0004-post-blind-data-split.md)：留出数据仅剩 `HighwayTunnel2` 与 Boreas tunnel。
- **停车漂移的根因已查明**（`experiments/ie-v3/`）：协方差杠杆（环 1）与写入/匹配系不一致（环 2）叠加，账本闭合误差 0.0009%。修法 C2、F1、F2、F4a、F4b 均被排除。
- **因子图同样漂移**（`experiments/baselines-liosam/`）：6 轴开环 LIO-SAM 在 Highway1 上 Z 93 m、倾角 7.1°。只换估计框架不能消除倾角漂移。
- **方向（已停止，2026-12-09）**：显式考虑地图倾角的地图管理方向（[地图规范漂移设计 §7](../design/map-gauge-drift.md)）随项目收尾停止；Carbon 的 ATMM 原型是负结果，Claude 的倾角链方案未执行。总结见 [ADR-0005](../decisions/0005-project-closure.md)。

## 范围、数据与约束

- **数据集与划分（ADR-0001、ADR-0002；IE-v2 盲测后由 [ADR-0004](../decisions/0004-post-blind-data-split.md) 部分替代，留出数据仅剩 `HighwayTunnel2` 与 Boreas tunnel）**：
  - Odyssey 开发集（仅允许在此调参与诊断）：`Beltway1`（1.76 km）、`ParkingGarage1`（0.60 km）。
  - Odyssey 冻结测试集：`Suburb1`、`CountryRoad1`、`ForestRoad1`、`InnerCity1`、`Highway1`、`HighwayTunnel2`。
  - **Boreas-RT（第二数据集，跨数据集冻结测试）**：tunnel、skyway、freeway 三条序列已全部下载并逐文件校验（2026-12-05，共 148 GB）；tunnel 适配与冒烟已通过（冻结参数：三个基线 2 km 高程终点误差 `−12 ~ −21 m`，VAG 4-DoF Z RMSE `5.3 → 1.4 m`，但水平 XY `1.24 → 2.58 m` 变差，机理见 `experiments/vag-xy-degradation/`，单次、待正式评测），见 `experiments/boreas-adapter/` 与 [环境与启动](../development/getting-started.md#boreas-rt-数据)。
  - **Newer College**：仅作非车载“不造成伤害”检验（`quad-hard`、`stairs`），不作主评测。
  - **Bunker 实车**：存在 `7°/s` 陀螺偏置与 20–40 ms 延迟尖峰，仅作工程异常案例。
- **运行环境与资源约束**：宿主机 `9950x`（Ubuntu 24.04，30 GiB 内存，共享环境），编译镜像 `local/curl-lio-noetic-tools:20261008`，运行容器 `lio-lab`。允许并行：每个重型任务经 `scripts/common/slot.sh` 全局闸门启动（`MemAvailable >= 6144 MiB`、全机 LIO 进程数上限），实时回放单批并行上限 `P = 4`（2026-12-05 实测 `P = 10` 使全机 `load1` 达 31.8、8/10 路丢帧，已作废重跑），并校验 `eff_rate`。
- **业务技术栈**：C++14/17（ROS Noetic / Catkin / Eigen3 / PCL 1.10）、Python 3（评测与回放；RKO-LIO 使用宿主机 Python 3.12 venv）、Bash；Node.js 仅用于 VitePress 文档站。

## 文档是设计基线

架构、接口、实验流程、参数契约或设计决策变化时，在同一项工作中同步更新 `docs/`。详细规则见 `.agents/skills/sync-project-design-docs/SKILL.md`。
