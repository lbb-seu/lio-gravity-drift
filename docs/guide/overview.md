# 项目概览

LIO 长距离重力与倾角漂移研究

面向多公里级激光惯性里程计（LIO）的长期倾角与高程漂移机理分析、速度补偿重力锚定（VAG）原型与可复现实验基准。

## 研究目标与目标期刊

- **核心问题**：多公里级无回环驾驶中，纯 LiDAR 里程计（KISS-ICP）与主流 LIO（FAST-LIO2、DLIO、RKO-LIO，即使搭载导航级 RLG IMU）均出现系统性的 roll/pitch 累积与几十至上千米级高程漂移；标准 SE(3) 对齐评测与 100 m RPE 会掩盖该现象。
- **核心论点（工作表述，2026-12-05 更新，待 E1–E5 实验坐实）**：重力本可以锚定 roll/pitch，但增量式 scan-to-map LIO 把地图当作零不确定度的绝对参照，连本该可观的 2 维重力子空间也锁在了逐渐倾斜的地图上（"可观性饥饿"，地图棘轮由此而来）。现有的重力约束之所以失效，是因为它们用 LIO 自身的后验状态去构造观测：RKO-LIO 的体加速度 KF 把倾角误差当作运动吸收掉（已实证），VAG 的后验差分速度形成延迟闭环、引发共振（T2B 经 E1 开发集基本支持，W9 roll 例外已排除外生窄带源，剩余候选解释为 `H_denom`/`H_loop`，见 `experiments/e1-roll-mode/REPORT.md`）。**早期"LiDAR 位姿差分速度是开环来源"的说法有误**：VAG 差分用的是滤波器后验位姿，属于闭环。理论框架与方法见 [地图规范漂移设计](../design/map-gauge-drift.md)。
- **研究目标**（按 [ADR-0003（提议）](../decisions/0003-generic-map-insertion-decoupling.md) 更新）：
  1. 用开发集上可证伪的实验坐实上述机理（T1–T2：共模信息高估、棘轮漂移律、两类内生失效）。
  2. 提出一个通用方法，所有 LIO 只需两个钩子即可接入：外挂一个规范不变的重力观测器，把"入图位姿"与"配准位姿"解耦，在线让地图本身与重力保持一致。目标是竖直方向（Z、roll/pitch）漂移降低 1–2 个数量级，同时 `100 m RPE`、水平 XY 与航向都不劣于基线。VAG 降为对照方法。
  3. 在至少 2–3 个数据集、4 类 LIO 架构与各类重力约束基线上统一评测。
- **目标发表载体**：按 [ADR-0002](../decisions/0002-target-venue-and-gates.md) 的关卡制推进——按 T-RO 标准打磨，根据关卡结果最终选择 **T-RO** 或 **RA-L**（或“纯会议 → T-RO”）。注意：已发表的 RA-L 不能再扩展投 T-RO。

## 当前实证状态（截至 2026-12-05）

### 已确认的实验事实

- **Odyssey 基线复现**：8 条序列（`0.60 ~ 19.46 km`）上 FAST-LIO2、DLIO、KISS-ICP 均出现严重 4-DoF 高程漂移（如 `Highway1` 381.7 m、`HighwayTunnel2` 924.3 m）；`Beltway1` 使用导航级 RLG（`refsys`）仍漂移 `8.15 m`。
- **逐项消融（Step 1，开发集，3 次重复，`experiments/step1-lambda-sweep/`）**：零偏随机游走 `b_acc_cov 1e-4→1e-6`、锁 `g`、`ba_max_norm=0.05` 三项合计对 Z 漂移的贡献约 1%（`Beltway1` 4-DoF Z `7.12 → 7.04 m`）；约 99% 的改善来自重力观测因子（`λ=0.5`：`0.95 m`）。因此 FAST-LIO2 的漂移**不能**归因于 `(g, b_a)` 零空间吸收。
- **λ 扫描**：`λ ∈ {0, 0.02, 0.05, 0.15, 0.50}` 中不存在同时压低 Z 且 `100 m RPE` 不劣于基线的取值（`Beltway1` RPE `0.577 → 0.63~0.69`）。
- **冻结参数盲测（`experiments/highway-blind/`）**：`Highway1` 4-DoF Z `381.7 → 2.64 m`（首帧 APE `655.7 → 57.5 m`，官方 RKO-LIO `518 m`）；`HighwayTunnel2` 4-DoF Z `924.3 → 5.95 m`（首帧 APE `1277 → 556 m`，官方 RKO-LIO `590 m`，基本持平，剩余误差几乎全在水平方向）。
- **RKO-LIO 机理（`experiments/rko-mechanism/`）**：默认参数下体加速度 KF 用漂移姿态 `R_est` 构造观测，`Beltway1` 上吸收 91.5% 的低频倾角误差，约束开/关几乎无差别；冻结 KF 后 `ParkingGarage1` 螺旋坡道 RPE 恶化 2.5 倍。
- **`ParkingGarage1` 首帧 APE 退化根因**：起步即在加速（0.5 s 时 `0.29 m/s`，2 s 时 `0.99 m/s`），静态初始化的 `g_init` 偏离真值 2.44° 并被 `lock_gravity` 锁死，整个世界系倾斜；退化集中在首个 100 m。**更正**：早期“前 0.5 s 平均速度仅 0.14 m/s，不能归因于动态起步”的判断有误（低速 ≠ 零加速度）。
- **已知副作用（必须修复）**：`100 m RPE` 在全部 Odyssey 序列退化（如 `HighwayTunnel2` `0.64 → 1.49`）；`HighwayTunnel2` 水平 XY `119.5 → 140.7 m`；初始化锁错 `g`。
- **VAG 水平 XY 变差的机理（2026-12-05，`experiments/vag-xy-degradation/`）**：
  - **闭环来源**：重力观测用滤波器后验位置差分出的速度来补偿运动，构成闭环。
  - **开发集上的振铃**（Beltway1）：λ=0.5 时，横滚/俯仰更新量在 2.1 Hz 出现谱峰，1.5–3 Hz 频段占比从 30–34% 升到 56–67%；每帧姿态更新量 `0.013° → 0.086°`；有效特征减少 11%。
  - **开阔路段的失控**：Boreas tunnel 上为 14.4°，`HighwayTunnel2` 上为 18.2°。
  - **用 GT 速度重算**：重力观测误差中位数约 0.9°。说明重力锚定本身成立，问题出在观测的构造方式。
  - **XY 损失主要来自航向**：把航向误差去掉后重新积分（去航向反事实），`HighwayTunnel2` 上 VAG 的 XY 为 `12.7 m`，FL2 为 `114 m`；Boreas 上分别为 `0.67 m` 和 `0.19 m`。
- **原版 FAST-LIO2 的地图系重力会过度自信（已证实）**：重力状态没有过程噪声，`σ_g` 坍缩到 `0.011°`，在线 g 的误差却停在 `1.70°`（Beltway1），单自由度近似的 NEES 约 `2.3×10⁴`。用这个在线 g 只调平输出时，Beltway1 的 Z 从 `7.15` 降到 `5.89 m`，ParkingGarage1 从 `0.45` 降到 `0.15 m`。这一条只作为诊断依据，因为只调平输出不能修正地图。

### 已核实的实现与评测事实

- **VAG 重力因子未扣除 `b_a`**：`vag_gravity_anchor.hpp::prepareScan()` 只做 `acc_scale` 与 `b_g` 补偿，未减去滤波器 `b_a`。因此 `ba_max_norm` 不影响重力因子；在零偏较大的 IMU 上，直道中 `b_a` 与倾角耦合（`0.1 m/s² ≈ 0.58°`）会直接进入姿态。待修复与验证。
- **倾角口径必须成对报告**：同一次运行 `tilt_abs`（相对重力）与 `tilt_drift`（相对首帧）可以给出相反结论（`ParkingGarage1`：VAG `0.48° / 2.40°`，基线 `2.59° / 0.47°`）。早期报告只引用 `tilt_abs`，夸大了 VAG 的倾角改善。
- **Odyssey 真值俯仰偏差（开发集已证实，2026-12-05）**：零里程计三路独立检验（单帧地面法向 vs 真值速度、`m300`/`refsys` 静止比力、陀螺旋转轴手眼标定）一致表明，真值机体系（`refsys`）相对 Ouster/`m300` 系存在约 `0.30–0.40°` 的刚性俯仰偏差（Ouster 侧低头），滚转 `≤ 0.1°`：`Beltway1` `0.33° / 0.31° / 0.30°`，`ParkingGarage1` `0.35°`（中位数，地面检验置信区间较宽）/ `0.40° / 0.36°`。光束圆锥畸变约 `−0.1°`，与距离无关，不是主因。直道上每 100 m 竖直约 `0.58 m` 的偏差，解释了 `Beltway1` 上“基线下沉漂移抵消偏差、VAG 锁住倾角后偏差显形”的现象；**其余序列上 RPE 退化中偏差与真实退化各占多少待分别核算**。主表仍用官方原始真值，见 `experiments/gt-pitch-offset/REPORT.md`。
- **真值异常**：`Beltway1` `refsys/lidar_poses_ref.txt` 第 438→439 帧（0-based）有 `dz = -1.085 m` 单帧跳变；`ParkingGarage1` 第 485→486 帧有 `-0.205 m` 跳变。比较 RPE 时须剔除或单独标注。

### 尚未证实的假设（待验证）

- **T2B 延迟微分共振（基本支持，待进一步检验，2026-12-05，开发集 `Beltway1`）**：E1 扫 VAG 滑窗 `W ∈ {3, 5, 7, 9}`，**开发集总体支持（W9 roll 例外，待解释）**。按事前锁定全局峰口径，W5 `2.15/2.13 Hz`、W7 `1.62/1.56 Hz`、W9 pitch `1.25 Hz`（3/3 重复）按预测迁移，W3(L050) 触发 `7.44°` 失稳、全局峰落在 `0.31 Hz` 失稳包络（事后振铃带 `3.34/3.44 Hz`，降增益 `W3_L015` 全局峰 `3.07/2.66 Hz`），7/8 轴-窗口主峰随 W 迁移，证伪判据未触发；**例外与补充排查**：W9 roll 全局峰在 3/3 次重复中均停在 `2.21 Hz`，roll 严格单调不成立；E1 补充排查已在事前锁定判据下在 Beltway1 上证伪外生窄带假设（`H_body`/`H_alias`/`H_speed`），剩余候选解释为 `H_denom`（`C0_base` 分母 roll 谱谷 `0.481`）与 `H_loop`（`W9` 延迟闭环第二旁瓣叠加宽带杠杆臂穿透），`W=7/9`（含 `W9_L015`）仍使 `100 m RPE` 与 XY 劣化。见 `experiments/e1-window/REPORT.md` 与 `experiments/e1-roll-mode/REPORT.md`。
- **地图规范漂移理论 T1、T3–T4 与入图解耦方法 M**（[设计](../design/map-gauge-drift.md)）：T2B 经 E1 开发集基本支持（W9 roll 例外在 Beltway1 上已证伪外生窄带源，候选解释 `H_denom`/`H_loop`），其余命题待开发集实验 E2–E5 证实或证伪；最大的风险是新点入图率 η 太小，入图修正拉不动 LIO。
- **`HighwayTunnel2` XY 退化**：已诊断，原因是上述 VAG 闭环失控加上永久航向误差。原先"隧道纵向退化"的推测不成立：隧道内部是稳定的，失控发生在出隧道后的开阔路段。仍待核实的是 Neon 给出的杠杆臂 `L_eff` 临界值与航向误差的逐项分解。
- **我们复跑的 RKO-LIO 指标优于 Odyssey 官方表 2–3 倍**（版本、参数或评测口径差异）——待查清，在此之前不得混用官方表数字与自跑数字下结论。

## 范围、数据与约束

- **数据集与划分（ADR-0001、ADR-0002）**：
  - Odyssey 开发集（仅允许在此调参与诊断）：`Beltway1`（1.76 km）、`ParkingGarage1`（0.60 km）。
  - Odyssey 冻结测试集：`Suburb1`、`CountryRoad1`、`ForestRoad1`、`InnerCity1`、`Highway1`、`HighwayTunnel2`。
  - **Boreas-RT（第二数据集，跨数据集冻结测试）**：tunnel、skyway、freeway 三条序列已全部下载并逐文件校验（2026-12-05，共 148 GB）；tunnel 适配与冒烟已通过（冻结参数：三个基线 2 km 高程终点误差 `−12 ~ −21 m`，VAG 4-DoF Z RMSE `5.3 → 1.4 m`，但水平 XY `1.24 → 2.58 m` 变差，机理见 `experiments/vag-xy-degradation/`，单次、待正式评测），见 `experiments/boreas-adapter/` 与 [环境与启动](../development/getting-started.md#boreas-rt-数据)。
  - **Newer College**：仅作非车载“不造成伤害”检验（`quad-hard`、`stairs`），不作主评测。
  - **Bunker 实车**：存在 `7°/s` 陀螺偏置与 20–40 ms 延迟尖峰，仅作工程异常案例。
- **运行环境与资源约束**：宿主机 `9950x`（Ubuntu 24.04，30 GiB 内存，共享环境），编译镜像 `local/curl-lio-noetic-tools:20261008`，运行容器 `lio-lab`。允许并行：每个重型任务经 `scripts/common/slot.sh` 全局闸门启动（`MemAvailable >= 6144 MiB`、全机 LIO 进程数上限），实时回放单批并行上限 `P = 4`，并校验 `eff_rate`。
- **业务技术栈**：C++14/17（ROS Noetic / Catkin / Eigen3 / PCL 1.10）、Python 3（评测与回放；RKO-LIO 使用宿主机 Python 3.12 venv）、Bash；Node.js 仅用于 VitePress 文档站。

## 文档是设计基线

架构、接口、实验流程、参数契约或设计决策变化时，在同一项工作中同步更新 `docs/`。详细规则见 `.agents/skills/sync-project-design-docs/SKILL.md`。
