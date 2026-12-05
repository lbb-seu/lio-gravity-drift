# 深度调研：VAG 倾角锚定的"根本性"解法（中文回答；只读，不写仓库文件，不跑 LIO）

用户原话："你和neon再深度搜索一下，看看有没有什么根本性质的解决方案，我不喜欢打补丁"。
Claude 在独立做同一调研，结论会交叉比对；请独立推理，并做文献/开源实现的检索（可用网络搜索）。

## 已核实的诊断（Claude 复算过）
- VAG = FAST-LIO2 IESKF 里每帧追加 3 行 S² 重力伪观测：u_meas = normalize(f_b − (dv_b + ω×v_b))，其中 v_b 来自**滤波器自身后验位置的帧间差分**，dv_b 为 5 帧中心斜率，再经 α=0.15 互补滤波；权重 ∝ sqrt(λ·LiDAR 俯仰/横滚信息·gate)，gate 只看 |‖g_raw‖−G|；lock_gravity。
- 结果：观测与状态强相关 → 闭环正反馈。Beltway1 上横滚/俯仰更新量在 ~2.1 Hz 出现共振峰（1.5–3 Hz 能量占比 34%→66%，C0→λ0.5），每帧姿态更新 0.013°→0.086°，有效特征 −11%；开阔路段偶发 14–18° 失控（Boreas 123–133 s；HT2 510–540、690–840 s）。
- 离线用 GT 速度重算 u_meas，误差稳定 ~1°；用后验速度则先于状态倾角发散 → "重力锚"思想本身成立，坏在观测构造。
- XY 损失主要经由永久航向误差：去航向反事实 HT2 VAG 12.7 m vs FL2 114 m；Boreas 0.67 vs 0.19 m。
- 背景：FAST-LIO2 倾角漂移的成因被认为是"地图棘轮"：scan-to-map 残差把姿态拉向（已倾斜的）全局地图，地图无不确定度、信息量远大于 IMU 加速度计对倾角的弱约束；直线/隧道中水平 b_a 与倾角不可分。VAG 在长序列把高程漂移压低 1–2 个数量级，这个收益必须保住。

## 仓库与数据（只读）
`ssh 9950x`；仓库 `/home/lbb/container_home/lio-gravity-drift`（先读 AGENTS.md、docs/guide/overview.md、docs/design/*、experiments/ASSESSMENT_20261204.md 及已有 IVAG 设想文档若有）。源码 `algorithms/vag-fast-lio2/FAST_LIO/{include/vag_gravity_anchor.hpp,src/laserMapping.cpp,src/IMU_Processing.hpp,include/use-ikfom.hpp}`。轻量 python：`/home/lbb/container_home/lio-gravity-drift/ws_rko/venv/bin/python`。禁止启动 LIO/回放/slot.sh，禁止写仓库。

## 要回答（不要补丁式答案：门控阈值、降 α、降 λ、限幅都算补丁，可作为对照但不能当主方案）
1. **问题的本质表述**：从估计理论（一致性、观测与状态相关、信息重复使用、可观性/不可观子空间、地图作为无不确定度的"绝对"观测）给出倾角漂移和 VAG 失稳的统一根因。哪些自由度在什么运动下可观？
2. **文献与开源检索**：凡是在 LIO/VIO 中处理重力/倾角一致性的方法——例如随机克隆/MSCKF 式 LiDAR-惯性（LIC-Fusion 等）、固定滞后平滑/因子图+IMU 预积分（LIO-SAM、iG-LIO、DLIO 几何观测器、FAST-LIVO2、Traj-LO、CT-ICP、RKO-LIO 等）、地图不确定性/子图相对表示、First-Estimate Jacobian/不变 EKF（InEKF）对可观性的保持、重力对齐地图/重力因子、轮速/非完整约束——各自如何避免"倾斜地图把状态带偏"，以及有无公开的长距离高程/倾角漂移评测。给出处（论文名/年份/会议、仓库）。标明哪些是你确认过的，哪些是记忆待核实。
3. **候选根本方案（2–4 个）**：每个给出数学形式（状态、观测、雅可比、为什么从结构上消除闭环/重复用信息）、对 Z 漂移收益的预期、在本代码库（FAST-LIO2 IESKF + ikd-Tree）里的改动面和工作量、风险、与 T-RO 叙事的契合度（"新方法"而非"调参"）。
4. **推荐**：选一个主方案并说明理由；给出只在开发集（Beltway1、ParkingGarage1）上可证伪的验收判据（可用：横滚/俯仰更新的 2 Hz 频带占比、每帧姿态更新量、有效特征数、tilt_drift、4-DoF Z/XY、去航向 XY）。
请把"已证实/推测/待核实"分级。
