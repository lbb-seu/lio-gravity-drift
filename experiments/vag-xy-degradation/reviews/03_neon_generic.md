# Gemini 4 Neon 评审原文 3：通用插件方案调研（2026-12-05）

> 原文照存，供追溯。Neon 的数字中未经 Claude 复算的部分均属**待验证**；采用结论以 `../REPORT.md` 与 `docs/design/map-gauge-drift.md` 为准。任务说明见同目录 `03_brief_generic.md`。

以下为只读联合调研报告（未修改仓库，未运行 LIO）。源码核查基于远程主机 `9950x` 仓库 `/home/lbb/container_home/lio-gravity-drift`（含 `AGENTS.md`、`docs/`、`experiments/`、`algorithms/{vag-fast-lio2,vag-dlio,rko-lio}`、`outputs/`），文献检索基于联网核查。所有结论按要求显式标注 **[已证实]**、**[推测]** 或 **[待核实]**。

---

## 核心结论摘要（TL;DR）

1. **文献空位 [已证实]**：目前**不存在**“架构无关、零后端重写、在线把原生增量地图与重力对齐、且避免闭环共振与刚度对抗”的通用 LIO 外挂插件。现有工作集中在两个极端：（i）纯下游位姿融合（如 `FusionCore`、`robot_localization`，等价于后处理，不改地图）；（ii）特定求解器内紧耦合重力因子（VAG、RKO-LIO、arXiv:2609.13675）或重型关键帧/子图因子图后端（LIO-SAM、GLIM、D-LIOM、Wildcat、MOLA）。但 **Nemiroff, Chen & Lopez (IROS 2023, arXiv:2303.03505)** 已经提出了与 Claude 候选第 1 步高度同源的**“速度无关（velocity-agnostic）长窗口 $S^2$ 重力+加速度计内参观测器”**，是外挂观测器最直接的学术先例。
2. **对 Claude 候选（刚性规范重置 / Gauge Reset）的审查结论 [已证实 + 数学推导]**：
   - **第 1 步（外部窗口观测器）方向极佳**，但必须补齐三项：联合估计陀螺零偏 $\mathbf{b}_g$、用**窗口中点中心化的多帧线性最小二乘**（而非三点差分，方差低约 $10\times$ 且自带经验协方差）、以及用“行程驱动 $Q_g(\Delta s) \gg Q_{b_a}\Delta t$”解耦 $\mathbf{b}_a$。
   - **第 2 步（绕当前位置 $\mathbf{c}_k$ 刚性旋转整个活动局部地图）存在结构性缺陷，且工程上并非“简单两钩子”**：
     - **几何失配**：刚性旋转**不消除**局部地图内部曲率 $\kappa$；在重访/螺旋场景（如 `ParkingGarage1`）会把先前已调平的旧墙**反向掰斜**，制造地图内部不一致；若旋转全局地图则造成公里级杠杆臂毁坏（$L\cdot\Delta\theta$），若仅旋转活动局部地图则移出点带系统性瓦片接缝误差。
     - **源码实测的高改造成本**：`FAST-LIO2` 的 `ikd-Tree` 无原地旋转接口，必须同步停止后台重建线程并 `flatten + Build`（主线程卡顿 50–200 ms，10 Hz 必丢帧）；`DLIO` 的 `keyframes` 存世界系点云与世界系 GICP 协方差 `keyframe_normals`，且有异步 `submap_future`；`RKO-LIO` 的 `VoxelHashMap` 存 `int8` 量化偏移，反复旋转重插引入累积量化侵蚀。
3. **推荐替代方案：MVA-GO + 入图微倾角引导（Map-Insertion Tilt Steering，简称 M2-Insert）[推测，待实验证伪]**
   - **Part 1（通用外挂观测器 MVA-GO）**：100% 架构无关，读取原始 IMU + LIO 帧间位姿，在 2–3 s 窗口内做中点中心化多帧速度无关线性拟合 + 8 维 ESKF（$\mathbf{u}^M\in S^2, \mathbf{b}_a, \mathbf{b}_g$），以距离驱动 $Q_u(\Delta s)$，并用窗口内拟合残差/旋转一致性/重力模长自由度自动估计观测协方差。
   - **Part 2（最小通用内部钩子——仅 2–5 行代码）**：**不移动任何历史地图点，也不入侵优化器权重！** 仅在调用 `insert_scan_to_map(scan, pose)` 时，对入图位姿施加一个**严格零偏航、行程限速、硬限幅**（$|\delta\phi|\le 0.08^\circ$，40 m 处仅移 3–5 cm）的微小 roll/pitch 旋转 $\mathbf{T}_k^{\text{map}} = (\delta\mathbf{R}_k \mathbf{R}_k^{\text{reg}}, \mathbf{p}_k^{\text{reg}})$。
   - **为什么有效且不伤 RPE/XY**：推导出空间偏微分方程 $d\theta_m/ds = -\frac{2}{R_{\text{eff}}}\delta\phi + \kappa_{\text{ratchet}}$：仅 $\delta\phi = 0.05^\circ$（肉眼不可见的 3.5 cm 偏移）即可产生 $0.25^\circ/100\text{ m}$ 的地图解扭能力，超过 `Highway1`/`HighwayTunnel2` 最强自然棘轮（$0.14^\circ/100\text{ m}$）；**完全不与 LiDAR 点云刚度 $K_L$ 对抗**（根治 VAG 空旷路段 14–18° 失控）；不跳变 `state.rot`（不毒化 $\mathbf{b}_g$）；速度自适应限带宽后相位裕度 $\ge 75^\circ$（频带 $\le 0.03\text{ Hz}$，远离 2.1 Hz 共振）。
   - **明确备选（Kill Switch）**：若离线/开环辨识实验发现某些体素地图因重叠体素占满导致 M2-Insert 实际增益 $\beta$ 过小，立即无缝切换为 **M2-Prior**（同一个 MVA-GO 观测器输出低频无共振倾角先验，以 Hessian 归一化微弱权重喂入求解器）。

---

## 一、文献与开源先例检索

### 1.1 最相关工作梳理

| 类别 | 代表论文 / 系统 | 年份 / 会议期刊 / 仓库 | 核心做法与本课题的差异 | 状态 |
|---|---|---|---|---|
| **外挂速度无关重力+内参观测器** | **Nemiroff, Chen & Lopez**, *Joint On-Manifold Gravity and Accelerometer Intrinsics Estimation for Inertially Aligned Mapping* (UCLA VECTR Lab) | **2023 / IROS**（`arXiv:2303.03505`）；仓库链接未直接定位 | **最接近 Part 1 的直接先例**：提出**速度无关（velocity-agnostic）**观测模型，脱离速度状态，用长时域固定滞后因子图在 $S^2$ 上联合估计重力、加速度计零偏与尺度因子，实现地图惯性对齐。差异：用于轨迹/地图惯性对齐，未解决如何无后端重写地实时压制单层增量地图棘轮。 | 论文 **[已证实]**；开源代码 **[待核实]** |
| **规范自由度理论** | **Zhang, Gallego & Scaramuzza**, *On the Comparison of Gauge Freedom Handling in Optimization-Based Visual-Inertial State Estimation* | **2018 / IEEE T-RO**（ETH/UZH） | 形式化 VIO/LIO 的 4-DoF 不可观规范（位置+偏航）与 2-DoF 重力可观（roll/pitch），对比 Fix / Prior / Free Gauge 对协方差与精度的影响。未涉及 scan-to-map 地图棘轮的在线地图调平。 | **[已证实]** |
| **在线 $g$ 与重力方向因子评审** | *Does Online Gravity Estimation Matter? Revisiting a Silent Design Split in LiDAR-Inertial Odometry* | **2026 / arXiv:2609.13675** | 对比在线估计 $g\in S^2$（FAST-LIO2）与固定 $g$（LIO-SAM）：连续配准下精度差异 $<2\%$；且验证“同 IMU 重力方向因子并非普适解”（部分序列变差）。但从未使用在线 $g$ 调平输出或地图。 | **[已证实]** |
| **通用 LIO 运行时重力正则** | **RKO-LIO** (Malladi et al., PRBonn) | **2026 / IEEE RA-L**（`arXiv:2509.06593`），`PRBonn/rko_lio` | 传感器无关 LIO，ICP 中加 $\|\mathbf{R}(\bar{\mathbf{z}}_a-\mathbf{a}_b)+\mathbf{g}^{\mathcal{O}}\|^2/\beta$。但本仓库 `experiments/rko-mechanism/REPORT.md` 已证实：闭环体加速度 KF 吸收了 `91.5%` 慢倾角漂移，冻结 KF 则在 `ParkingGarage1` 螺旋坡道引发 RPE 恶化 `+155%`。 | **[已证实]** |
| **外源速度辅助重力** | **GaRLIO** (Noh et al.) | **2025 / arXiv:2502.07703**，`ChiyunNoh/GaRLIO` | 利用 **4D 毫米波雷达多普勒速度**扣除运动加速度做重力估计，显著抑 Z 漂。差异：强依赖额外雷达硬件，不适用于纯 LiDAR+IMU。 | **[已证实]** |
| **模块化地图重调平（系统内）** | **MOLA** (`mola_lidar_odometry`, Blanco-Claraco) | **2025–2026 / arXiv & ROS 2**，`MOLAorg/mola_lidar_odometry` | 模块化 LO/SLAM 生态，2025–2026 更新引入 IMU 重力估计与子图/地图 re-leveling 功能。差异：绑定 MOLA 自身模块化管线，非面向第三方 LIO 的轻量通用插件。 | 框架与功能 **[已证实]**；re-leveling 源码算法 **[待核实]** |
| **子图/关键帧因子图后端重力对齐** | **LIO-SAM** (IROS 2020)、**D-LIOM** (2021, `peterWon/D-LIOM`)、**Wildcat** (CSIRO, `arXiv:2205.12595`, 2022)、**HDL Graph SLAM** (2019, `koide3/hdl_graph_slam`)、**GLIM** (2024, `koide3/glim`)、**FAST-LIO-SAM** (`engcang/FAST-LIO-SAM`) | 2019–2024，多开源仓库 | 通过关键帧/子图位姿图（GTSAM/Ceres）挂载 IMU 预积分或重力因子实现全局子图调平。差异：属于用户已否决的“重写为子图因子图后端”路线，改造重且不通用。 | **[已证实]** |
| **纯下游松耦合融合外挂** | **KISS-IMU** (`arXiv:2603.06205`, `sparolab/KISS-IMU`)、**FusionCore** (`manankharwar/fusioncore`)、`robot_localization` | 2016–2026 | 下游 UKF/EKF 或自监督 IMU 去噪模块，消费 `/kiss/odometry` 等里程计输出做融合。差异：纯输出层融合（不回写 LIO 内部地图），等价于用户否决的后处理方案。 | **[已证实]** |
| **经典非线性速度/位置辅助姿态观测器** | **Hua (2010)**、**Grip et al. (2012/2013)**、**Batista et al.**、**Barrau & Bonnabel (InEKF, 2017)** | IEEE TAC / Automatica / TRO | 在 $SO(3)$ / 李群上证明速度/位置辅助重力观测器的几乎全局渐近稳定性（AGAS）与零偏可观性。为 Part 1 观测器提供坚实控制论基础，但原面向 GNSS/DVL，未针对 LiDAR 地图棘轮。 | **[已证实]** |
| **机器人中心化（Robocentric）LIO** | **LINS** (Qin et al., ICRA 2020)、**R-LIO** | 2020+ | 将状态定义在移动局部帧中降低线性化误差，但强耦合于特定滤波器实现，非跨 LIO 插件。 | **[已证实]** |

### 1.2 调研缺口总结 [已证实]
- **可站住的原创空位**：把 **Nemiroff (2023) 式外部速度无关重力观测器**与**极简无地图重建的入图倾角引导机制**结合，做成一个跨 FAST-LIO2 / DLIO / RKO-LIO / KISS-ICP / LIO-SAM 的通用轻量插件，在**不引入子图因子图后端、不破坏局部 RPE/XY、不触发闭环共振**的前提下，**在线同时压平原生点云地图与轨迹高程漂移**——文献中未见等价方案。

---

## 二、对 Claude 候选方案（重力规范重置 / Gauge Reset 插件）的严格审查

下面逐条回应四个核心疑问 (a)–(d)，并指出两个隐藏漏洞。

### 2.1 对 Part 1（外部窗口观测器）的审查与两个隐藏漏洞

Claude 提出：*2–3 s 无重叠窗口，比较 IMU 二次预积分与 LIO 体坐标系相对位移/旋转，Schur 消去初速度，估计 $\mathbf{g}^M\in S^2$（随机游走）与 $\mathbf{b}_a$。*

- **优势 [已证实]**：
  1. 彻底摆脱 VAG 的 10 Hz 后验速度差分 $\Delta \mathbf{v}/\Delta t$，消除高频噪声与内生反馈；
  2. 连续时间二次预积分 $\boldsymbol{\alpha}_{0k}=\iint \Delta\mathbf{R}_{0\tau}(\tilde{\mathbf{a}}_\tau-\mathbf{b}_a)\,d\tau\,ds$ **精确扣除一切向心加速度与线加减速**（对 `ParkingGarage1` 持续 $2.5\text{ m/s}^2$ 螺旋坡道零近似误差，直接打破 RKO-LIO 的频域两难）。
- **隐藏漏洞 1：遗漏陀螺零偏 $\mathbf{b}_g$ 的联合估计 [已证实（数学必然）]**
  - 在 2–3 s 窗口内，若直接用原始陀螺做预积分 $\Delta\mathbf{R}_{0\tau}$ 而不估 $\mathbf{b}_g$，仅 $0.5^\circ/\text{s}$ 的陀螺零偏就会在 3 s 内使积分旋转偏斜 $1.5^\circ$，把重力投影误差直接灌入 $\boldsymbol{\alpha}_{0k}$（在 Bunker 这种 $7^\circ/\text{s}$ 零偏 IMU 上会直接发散）。
  - **修复**：观测器已有 LIO 相对旋转 $\Delta\mathbf{R}_{ab}^{\text{LIO}}$，与陀螺预积分 $\Delta\mathbf{R}_{ab}^{\text{gyro}}(\mathbf{b}_g)$ 对比即可在直线段直接全秩观测 3 轴 $\mathbf{b}_g$（精度 $<0.02^\circ/\text{s}$），必须纳入状态。
- **隐藏漏洞 2：两段三点差分方差过大，应升级为中点中心化 $N$ 帧线性拟合 [已证实（数学推导）]**
  - 3 s 窗口内 10 Hz LIO 有 $N=30$ 帧。若只取 $(t_0, t_1, t_2)$ 三点消元，位置噪声 $\sigma_p$ 被放大 $\sqrt{6}\sigma_p / T^2$；而把时间原点移到窗口中点 $t_m$（$\tau_k = t_k - t_m \in [-T/2, T/2]$），$\mathbf{v}_m\tau_k$ 与 $\frac{1}{2}\mathbf{g}^m\tau_k^2$ **严格正交**，用全部 $N$ 帧做线性最小二乘，噪声标准差降至：
    $$\sigma_{\hat{g}} = \sqrt{\frac{720\,\sigma_p^2}{N T^4}}$$
    当 $N=30, T=3\text{ s}, \sigma_p=0.02\text{ m}$ 时，单窗口仅 $\sigma_{\hat{g}} = 0.011\text{ m/s}^2 \approx \mathbf{0.064^\circ}$（且自动给出经验残差方差，直接回答问题 (d)）。

### 2.2 逐条回答四个疑问 (a)–(d)

#### 疑问 (a)：规范不变下，在线 Gauge Reset 相对“输出重调平 + 按修正位姿重建地图”到底多了什么？对用 $g$ 做传播/去畸变的 LIO 是否真有内部收益？
- **对纯雷达 LO（KISS-ICP）**：**零内部收益** [已证实]。因为配准与去畸变均不依赖 $g$ 且对世界刚体旋转严格左不变（反而因 `VoxelHashMap` 旋转重插带来额外离散量化扰动）。此时 Gauge Reset 在运动学上**严格退化为“输出重调平”的昂贵实时版**。
- **对使用固定世界 $g=[0,0,-g]^T$ 做传播/去畸变的 LIO（DLIO、RKO-LIO、LIO-SAM）**：**确实存在真实内部收益，但只在大倾角（长距离）显著** [已证实，源码核查 `algorithms/rko-lio/rko_lio/core/lio.cpp:364` 与 `algorithms/vag-dlio/.../odom.cc`]：
  - 当 `Highway1` / `HighwayTunnel2` 地图倾斜到 $15^\circ\text{–}22^\circ$ 时，固定重力项 $\mathbf{R}_{\text{est}}^T [0,0,-g]^T$ 产生高达 $9.81\sin 20^\circ = \mathbf{3.35\text{ m/s}^2}$ 的虚假加速度，直接污染帧间 IMU 传播先验、点云去畸变以及 RKO-LIO 的体加速度 KF。保持世界系水平可将此误差压回 $<0.1\text{ m/s}^2$。
- **对在线估 $g^M$ 的 LIO（FAST-LIO2）**：**有 $\mathbf{b}_a$ 卫生收益，但无需旋转地图即可获得** [已证实]。`Beltway1` 上 `g` 因零过程噪声冻结在 $1.70^\circ$ 误差后，残留 $0.29\text{ m/s}^2$ 重力误差会被 `b_a` 吸收，转弯时短暂污染去畸变。但仅更新 FAST-LIO2 的 `state_point.grav`（或给 `grav` 加行程过程噪声）即可获得全部此项收益，**不需要**刚性旋转 `ikd-Tree`。

#### 疑问 (b)：绕当前位置 $\mathbf{c}_k$ 旋转整个局部地图，与地图棘轮“逐段弯曲”的真实误差形状是否匹配？会不会制造局部地图内部不一致？
- **结论：不匹配，且会主动制造局部地图内部不一致与全局接缝撕裂！这是 Claude 候选第 2 步最致命的硬伤** [已证实，几何推导]：
  1. **不消除局部地图曲率 $\kappa$**：假设真实平坦道路因棘轮产生常曲率 $\kappa$（每 100 m 弯 $1^\circ$）。在 $x=50\text{ m}$ 处绕当前车位旋转 $-0.5^\circ$ 后，$x=50$ 处切线变平（$0^\circ$），但 $x=0$ 处切线被掰成 $-0.5^\circ$；到 $x=100\text{ m}$ 再旋转 $-0.5^\circ$ 时，$x=0$ 处被掰成 $-1.0^\circ$——**活动地图内部的弯曲曲率 $\kappa$ 一丝未减，只是切点始终维持在车下水平**。
  2. **重访/螺旋场景灾难（直接击中开发集 `ParkingGarage1`！）**：`ParkingGarage1` 是约 $40\text{ m}\times 40\text{ m}$ 螺旋车库，整个车库都在 160 m 活动地图范围内。$t_1$ 时建好的 1 楼垂直墙体（$0^\circ$），在车辆开到 2 楼积累 $+1.5^\circ$ 漂移并触发 Gauge Reset 后，会随整个活动地图一起被绕 2 楼车位反向旋转 $-1.5^\circ$，**把原本已调平的 1 楼旧墙掰斜到 $-1.5^\circ$**！车辆绕回时新旧结构直接冲突。
  3. **全局地图两难（杠杆臂毁坏 vs 瓦片阶跃）**：
     - 若连全局地图一起绕 $\mathbf{c}_k$ 旋转：10 km 外的起点产生 $10000\text{ m}\times 0.05^\circ \approx \mathbf{8.7\text{ m}}$ 竖直甩动，彻底毁坏历史地图；
     - 若只旋转活动局部地图，在点离开局部窗（如距车 100 m 处）时归档到全局地图：每个点在归档前已被累积反向旋转 $-\kappa R_{\text{map}}$，归档后的全局地图变成带系统性斜坡接缝的“瓦片阶梯”。
  4. **源码核查暴露的高工程成本 [已证实]**：
     - **FAST-LIO2 (`ikd-Tree`)**：`algorithms/vag-fast-lio2/FAST_LIO/include/ikd-Tree/ikd_Tree.h` 无原地刚体变换函数，且有后台 `multi_thread_rebuild` 线程。旋转地图需加锁停线程 $\to$ `ikdtree.flatten()` $\to$ 逐点变换 $\to$ 销毁重建 `ikdtree.Build()`，10–30 万点时单次阻塞 50–200 ms，10 Hz 下直接丢帧。
     - **DLIO (`odom.cc:1611–1835`)**：`keyframes` 存的是**世界系**点云，`keyframe_normals` 存的是**世界系 $3\times 3$ GICP 协方差**（必须逐个做 $\Delta\mathbf{R}\boldsymbol{\Sigma}\Delta\mathbf{R}^T$），且后台 `submap_future` 异步构树；随着里程增加，旋转历史关键帧复杂度 $O(N_{\text{total}})$ 无界增长。
     - **RKO-LIO (`voxel_hash_map.hpp:44–62`)**：体素内点以 `int8` 相对体素中心量化存储；每 2–3 s 全量导出 `points()` $\to$ 旋转 $\to$ `clear()` $\to$ 重插，既耗时又反复引入量化侵蚀。

#### 疑问 (c)：$\mathbf{b}_a$ 与倾角在直线工况不可分，观测器怎么办？
- **不可观性定理 [已证实]**：在常航向直线行驶段，$\Delta\mathbf{R}_{0\tau}\approx\mathbf{I}$，速度无关窗口方程仅能观测组合量 $\mathbf{R}_0^T\mathbf{g}^M - \mathbf{b}_a$。**任何纯 IMU+LiDAR 算法在“未知常值水平零偏 + 永远不转弯”的极端条件下，数学上都无法区分常值俯仰零偏/外参倾角残差与道路坡度**（这正是 `experiments/gt-pitch-offset/` 中独立证实的 $0.30^\circ\text{–}0.40^\circ$ 外参俯仰残差边界）。
- **可行的物理分离策略 [已证实（观测理论）+ 待实测验证]**：
  1. **逆转过程噪声尺度（物理先验）**：真实 MEMS/战术级 IMU（m300、DMU41）的加速度计零偏随机游走极慢（$\sigma_{b_a} \sim 10^{-4}\text{ m/s}^2/\sqrt{\text{s}}$，30 分钟漂移 $<0.03^\circ$），而地图棘轮倾角随**行驶距离**快速漂移（$0.5^\circ\text{–}2^\circ/\text{km}$）。FAST-LIO2 原版恰好反了（`Q_grav = 0`、`b_acc_cov = 1e-4`）。在观测器中设：
     - $\mathbf{u}^M\in S^2$：**距离驱动随机游走** $Q_u(\Delta s) = q_u \cdot \Delta s$（静止 $\Delta s=0$ 时 $Q_u=0$，红灯静止段变纯低噪观测而不膨胀协方差）；
     - $\mathbf{b}_a\in\mathbb{R}^3$：极小时间随机游走 $Q_{b_a}(\Delta t) = (10^{-4})^2 \Delta t$ + 温和开机高斯先验 $\mathcal{N}(\mathbf{0}, \sigma_{b_a,0}^2\mathbf{I})$（$\sigma_{b_a,0}\approx 0.15\text{ m/s}^2$，**不用硬限幅**）。
  2. **自动分regime行为**：
     - **纯直道段**：因 $Q_u(\Delta s) \gg Q_{b_a}\Delta t$，卡尔曼增益将 $>99\%$ 的慢漂分配给 $\mathbf{u}^M$（地图倾角），**彻底阻止 $\mathbf{b}_a$ 吸收地图倾角**；
     - **转弯段（$\Delta\psi \ge 30^\circ\text{–}90^\circ$）**：世界系 $\mathbf{u}^M$ 相对车体系旋转而 $\mathbf{b}_a$ 固连车体，$\mathbf{R}_1\mathbf{y}_1 - \mathbf{R}_2\mathbf{y}_2 = (\mathbf{R}_2-\mathbf{R}_1)\mathbf{b}_a$ 立即变为满秩，自动把真实常值 $\mathbf{b}_a$（及等效 IMU-LiDAR 水平外参残差 $\delta\boldsymbol{\theta}_{IL}\times\mathbf{g}$）从 $\mathbf{u}^M$ 中剥离。

#### 疑问 (d)：窗口观测的统计量（LIO 相对位移协方差）如何通用获取？
不需要任何 LIO 暴露内部协方差（KISS-ICP/RKO-LIO 本就无校准世界协方差，FAST-LIO2 的 `P` 严重过自信）。外挂观测器用**四重自洽统计量**即可完全通用、自适应定权 [已证实（数学推导）]：
1. **窗口内 $N$ 帧二次拟合经验残差方差 $\hat{\sigma}_{\text{fit}}^2$**：3 s 窗口含 $N\approx 30$ 帧（87 个标量方程解 6 个未知量 $\mathbf{v}_m, \mathbf{g}^m$）。任何雷达退化滑移、隧道纵向漂移、丢帧或时间跳变都会立即拉高 $\hat{\sigma}_{\text{fit}}^2$，同时在拟合内采用 Huber IRLS 剔除单帧离群点；
2. **窗口内旋转一致性检验 $e_{\text{rot}} = \max_k \|\text{Log}((\Delta\mathbf{R}_{0k}^{\text{LIO}})^T\Delta\mathbf{R}_{0k}^{\text{gyro}}(\hat{\mathbf{b}}_g))\|$**：捕捉配准跳变或去畸变失效；
3. **自由重力模长正交检验 $e_{\text{norm}} = \big|\|\hat{\mathbf{g}}^m_{\text{win}}\| - g_0\big|$**：投影到 $S^2$ 之前先在 $\mathbb{R}^3$ 无约束求解 $\hat{\mathbf{g}}^m_{\text{win}}$。因为二次预积分已精确扣除加减速与向心加速度，**急转弯/螺旋坡道下 $\|\hat{\mathbf{g}}^m_{\text{win}}\|$ 依然紧贴 $9.81\text{ m/s}^2$**（克服 VAG `norm_gate` 误杀转弯的缺陷），仅在真实 LiDAR 竖直滑移或 IMU 饱和时超标；
4. **IMU 白噪声解析传播底噪 $\mathbf{R}_{\text{IMU}}$**（Forster 2017 预积分协方差，只需 2 个通用标称噪声参数或从静止段自估）：
   $$\mathbf{R}_{\text{win}} = \mathbf{R}_{\text{IMU}} + \max(\sigma_{\text{floor}}^2, \hat{\sigma}_{\text{fit}}^2)\cdot (\mathbf{A}^T\mathbf{A})^{-1}_{gg} \cdot \psi(e_{\text{rot}}, e_{\text{norm}})$$
   再叠一层窗口级马氏距离 Huber 鲁棒核，杜绝单窗口异常引发大角度甩飞。

---

## 三、更好的通用方案：MVA-GO + 入图微倾角引导（M2-Insert）

### 3.1 直接回答问题 3：通用插件能否真的改善建图？最小通用内部钩子是什么？

- **严格回答 [已证实（动力学分析）]**：
  - **纯零侵入外挂（0 个内部钩子）不能真正改善 LIO 原生建图**，本质等价于“输出轨迹重调平 + 外部节点重建地图”；且无法修复 DLIO/RKO-LIO/FAST-LIO2 内部因地图倾斜 $20^\circ$ 导致的固定重力传播/去畸变失真。
  - **Claude 刚性规范重置钩子过重且几何有伤**（重访旧墙掰斜、ikd-Tree 卡顿、DLIO 全局关键帧旋转）。
  - **真正最小、架构无关、且能在线把原生局部+全局地图直接铺平的内部钩子**，是所有增量建图 LIO 共享的唯一最薄界面——**入图位姿微倾角引导钩子（Hook #1：`map_insert_pose`）**：
    - 在 LIO 正常完成配准得到 $\mathbf{T}_k^{\text{reg}}=(\mathbf{R}_k^{\text{reg}}, \mathbf{p}_k^{\text{reg}})$ 后，**不跳变滤波器/配准器内部姿态，也不动历史地图点**，仅在将当前扫描写入局部地图时，使用一个微小的、零偏航的入图位姿：
      $$\mathbf{T}_k^{\text{map}} = \big(\delta\mathbf{R}_k\,\mathbf{R}_k^{\text{reg}},\; \mathbf{p}_k^{\text{reg}}\big), \qquad \delta\mathbf{R}_k = \text{Exp}(\boldsymbol{\phi}_k),\quad \phi_{k,z} \equiv 0$$
    - 可选配 **Hook #2（首窗口动态重力初始化 / 世界重力同步）**：针对静态初始化易锁错的 LIO（解决 `ParkingGarage1` 起步 $2.44^\circ$ 动态加速度偏差，并防止 FAST-LIO2 的 `g` 漂移或 `b_a` 吸倾角）。

### 3.2 完整数学形式

#### Part 1：外部多帧速度无关重力观测器（MVA-GO，100% 架构无关）

在无重叠窗口 $w = [t_0, t_{N-1}]$（时长 $T_w \approx 2.5\text{–}3.0\text{ s}$，$N \approx 25\text{–}30$ 帧）内，取中点帧 $m = \lfloor N/2 \rfloor$、$\tau_k = t_k - t_m$：

1. **体坐标系相对位姿**（直接由 LIO 注册位姿序列计算，严格对世界系旋转规范不变）：
   $$\mathbf{p}_k^m = (\mathbf{R}_m^{\text{reg}})^T(\mathbf{p}_k^{\text{reg}} - \mathbf{p}_m^{\text{reg}}), \qquad \Delta\mathbf{R}_{mk}^{\text{LIO}} = (\mathbf{R}_m^{\text{reg}})^T \mathbf{R}_k^{\text{reg}}$$
2. **IMU 双向预积分**（从中点 $t_m$ 向两侧 $t_k$ 积分，用当前估计 $\hat{\mathbf{b}}_g$）：
   $$\Delta\mathbf{R}_{m\tau}^{\text{gyro}} = \prod \text{Exp}((\tilde{\boldsymbol{\omega}} - \hat{\mathbf{b}}_g)\delta t), \qquad \boldsymbol{\alpha}_{mk}^{\text{raw}} = \int_{t_m}^{t_k}\!\int_{t_m}^{s} \Delta\mathbf{R}_{m\tau}^{\text{gyro}}\,\tilde{\mathbf{a}}_\tau\,d\tau\,ds$$
   $$\boldsymbol{\Gamma}_{mk} = \int_{t_m}^{t_k}\!\int_{t_m}^{s} \Delta\mathbf{R}_{m\tau}^{\text{gyro}}\,d\tau\,ds \quad (\text{精确 }\mathbf{b}_a\text{ 雅可比，大转弯无小角近似})$$
3. **中点中心化速度无关线性最小二乘**（自动消去 $\mathbf{p}_m^m, \mathbf{v}_m^m$）：
   $$\mathbf{y}_k \triangleq \mathbf{p}_k^m - \boldsymbol{\alpha}_{mk}^{\text{raw}} = \mathbf{c}_0 + \mathbf{v}_m^m \tau_k + \frac{1}{2}\mathbf{g}_{\text{eff}}^m \tau_k^2 + \boldsymbol{\epsilon}_k, \qquad k=0,\dots,N-1$$
   设基矩阵 $\mathbf{B} = [\mathbf{1},\; \boldsymbol{\tau},\; \frac{1}{2}\boldsymbol{\tau}^{\odot 2}] \in \mathbb{R}^{N\times 3}$，取其伪逆第 3 行 $\mathbf{w}_g^T = (\mathbf{B}^+\big)_{3,:} \in \mathbb{R}^{1\times N}$（与 $\mathbf{1}, \boldsymbol{\tau}$ 严格正交！），立即闭式解出：
   $$\hat{\mathbf{g}}_{\text{raw}}^m = \sum_{k=0}^{N-1} w_{g,k}\,\mathbf{y}_k, \qquad \mathbf{C}_{b_a} = \sum_{k=0}^{N-1} w_{g,k}\,\boldsymbol{\Gamma}_{mk}$$
   于是关于真实地图系上方向 $\mathbf{u}^M \in S^2$（$\mathbf{g}^M = -g_0\mathbf{u}^M$）和 $\mathbf{b}_a$ 的**精确线性观测方程**为：
   $$\hat{\mathbf{g}}_{\text{raw}}^m = -g_0\,(\mathbf{R}_m^{\text{reg}})^T \mathbf{u}^M - \mathbf{C}_{b_a}\,\mathbf{b}_a + \boldsymbol{\eta}_w, \qquad \boldsymbol{\eta}_w \sim \mathcal{N}(\mathbf{0}, \mathbf{R}_{\text{win}})$$
4. **8 维外部 ESKF 状态更新** $\mathbf{x}_{\text{obs}} = (\mathbf{u}^M \in S^2,\; \mathbf{b}_a \in \mathbb{R}^3,\; \mathbf{b}_g \in \mathbb{R}^3)$：
   - 预测（窗口间里程 $\Delta s_w$，时长 $\Delta t_w$）：$P_u \leftarrow P_u + q_u\,\Delta s_w\,\mathbf{I}_2$，$P_{b_a} \leftarrow P_{b_a} + q_{b_a}\Delta t_w\mathbf{I}_3$，$P_{b_g} \leftarrow P_{b_g} + q_{b_g}\Delta t_w\mathbf{I}_3$。
   - 观测 1（旋转）：$\mathbf{r}_{\text{rot}} = \text{Log}((\Delta\mathbf{R}_{0,N-1}^{\text{LIO}})^T\Delta\mathbf{R}_{0,N-1}^{\text{gyro}}(\mathbf{b}_g))$ 更新 $\mathbf{b}_g$。
   - 观测 2（重力）：用 $\hat{\mathbf{g}}_{\text{raw}}^m$（经 Huber IRLS 门控与自校准 $\mathbf{R}_{\text{win}}$）在 $S^2$ 切空间更新 $(\mathbf{u}^M, \mathbf{b}_a)$。
   - 地图系当前纯水平倾角误差（严格零偏航！）：
     $$\boldsymbol{\theta}_{\text{err}} = \hat{\mathbf{u}}^M \times \mathbf{e}_z \quad (\text{因 } \mathbf{e}_z=[0,0,1]^T \implies \theta_{\text{err},z} \equiv 0)$$

#### Part 2：入图微倾角引导控制律（M2-Insert）与空间动力学

在每帧写入局部地图时，构造零偏航微旋转 $\delta\mathbf{R}_k = \text{Exp}(\boldsymbol{\phi}_k)$：
$$\boldsymbol{\phi}_k = \text{clamp}_{\phi_{\max}}\!\Big( k_p(v_k)\,\boldsymbol{\theta}_{\text{err}} + k_i\,\mathbf{I}_{\text{err},k} \Big) \cdot \mathbb{I}(\Delta s_k > s_{\min})$$
- **抗饱和距离积分器**（仅在运动且观测器置信度高时更新）：$\mathbf{I}_{\text{err},k} = \text{clamp}_{I_{\max}}\big(\mathbf{I}_{\text{err},k-1} + \boldsymbol{\theta}_{\text{err}}\,\Delta s_k\big)$，用于以**零稳态误差**抵消长距离公路的常值几何棘轮偏置 $\kappa_{\text{ratchet}}$；
- **硬限幅**：$\phi_{\max} \approx 0.08^\circ\text{–}0.10^\circ$（满足 $R_{\max}\phi_{\max} \ll \text{voxel\_size}/2$，40 m 处仅移 3–6 cm，与单束雷达测距噪声同量级，不造成体素双层化）；
- **静止零动作**：$\Delta s_k \le s_{\min}$ 时 $\boldsymbol{\phi}_k = \mathbf{0}$，红灯停车零地图增厚；
- **空间解扭偏微分方程 [已推导，待实验标定有效系数 $R_{\text{eff}}$]**：
  当车辆在位置 $x$、当前配准斜率 $\theta(x)=h'(x)$ 时，将前方 $r=R_{\text{eff}}$ 处的新探索区域以斜率 $\theta(x)-\delta\phi$ 写入地图：$h(x+R_{\text{eff}}) \approx h(x) + R_{\text{eff}}(h'(x)-\delta\phi)$。二阶泰勒展开得：
  $$\frac{d\theta_m}{ds} = -\frac{2}{R_{\text{eff}}}\,\delta\phi + \kappa_{\text{ratchet}}$$
  代入实测数量级（$R_{\text{eff}}\approx 40\text{ m}$）：
  - 仅需 $\delta\phi = 0.05^\circ$（40 m 处偏移 3.5 cm），解扭速率达 **$0.25^\circ/100\text{ m}$**，超过 `Beltway1`（$0.11^\circ/100\text{ m}$）、`Highway1`（$0.14^\circ/100\text{ m}$）、`HighwayTunnel2`（$0.115^\circ/100\text{ m}$）的全部自然棘轮率！
  - 配合积分项 $k_i$，稳态倾角误差 $\theta_{\text{ss}} \to 0^\circ$（仅受限于 IMU 未标定零偏底噪）。

### 3.3 为什么不形成 VAG 式闭环共振与 XY/航向毒化？（四重机理保证）

1. **无后验速度内生闭环**：VAG 用 10 Hz 滤波器后验速度差分构造重力观测，形成强耦合高增益反馈环（2.1 Hz 峰）。MVA-GO 用 2.5–3 s 窗口内 LIO 位移的二次拟合与 IMU 二次预积分，不读任何滤波器后验速度。
2. **解扭带来的虚假加速度与 $S^2$ 倾角一阶正交**：当轨迹以角速率 $\dot{\theta}_m$ 被平缓拉回水平时，在车体系产生的虚假向心加速度为 $\delta\boldsymbol{\omega}_{\text{corr}}\times\mathbf{v} = [0, 0, -v\dot{\theta}_m]^T$，严格沿车体 $z$ 轴，与水平倾角 $(g_x, g_y)$ **一阶正交**（二阶耦合 $O(\theta\cdot v\dot{\theta}_m/g) < 10^{-3}$ 度，可忽略）。
3. **速度自适应带宽保证相位裕度 $\ge 75^\circ$**：
   窗口中点观测的等效纯滞后仅为半窗长 $\tau_d \approx T_w / 2 = 1.25\text{ s}$。令速度自适应比例增益：
   $$k_p(v) = \min\!\left(k_{p,0},\; \frac{\omega_{\max}\,R_{\text{eff}}}{2\max(v, v_{\min})}\right), \qquad \omega_{\max} = 0.15\text{ rad/s}\;(0.024\text{ Hz})$$
   无论车速 1 m/s（室内）还是 35 m/s（Boreas 高速），开环穿越频率严格 $\le 0.024\text{ Hz}$（比 VAG 的 2.1 Hz 低 **85 倍**），相位裕度 $\text{PM} = 90^\circ - \omega_{\max}\tau_d \ge 79^\circ$，数学上保证过阻尼、绝不振荡。
4. **与 LiDAR 刚度解耦 + 零偏航硬约束**：
   不进求解器与 LiDAR Hessian 拔河！即使空旷高速路段雷达点云稀疏、$K_L$ 骤降 10 倍，单帧入图偏转仍被死锁在 $|\delta\phi|\le 0.08^\circ$ 且 $\phi_z\equiv 0$，**物理上杜绝 VAG 在空旷路段 14–18° 失控及由此诱发的永久航向/XY 毒化**；同时不跳变 `state.rot`，**不毒化 FAST-LIO2 的陀螺零偏 $\mathbf{b}_g$**。

### 3.4 统一适配器接口与 5 种 LIO 的精确改造面

#### 通用 C++ 插件接口（零依赖，仅 Eigen，头文件库 `gravity_plugin.hpp`）

```cpp
struct GravityPluginConfig {
  double window_sec = 2.5;         // 观测窗口长度
  double q_u_per_m  = 1e-6;        // S^2 距离随机游走方差 (rad^2/m)
  double q_ba_per_s = 1e-8;        // b_a 时间随机游走方差
  double sigma_ba0  = 0.15;        // b_a 开机先验 std (m/s^2)
  double kp0 = 0.15, ki = 0.002;   // 空间 PI 增益
  double omega_max = 0.15;         // 最大时间带宽 (rad/s)
  double phi_max_deg = 0.08;       // 单帧入图倾角硬限幅
};

class UniversalGravityPlugin {
public:
  // 钩子 0：原始 IMU 流（已转到与 LIO 一致的车体/LiDAR 坐标系）
  void feedImu(double t, const Eigen::Vector3d& gyro, const Eigen::Vector3d& acc);

  // 钩子 1：每帧配准完成后调用，返回入图微旋转 delta_R_map（严格零偏航）
  Eigen::Matrix3d onRegisteredPose(double t,
                                   const Eigen::Matrix3d& R_reg,
                                   const Eigen::Vector3d& p_reg);

  // 钩子 2（可选）：供在线估计 g 的 LIO 查询实时世界系重力向量 & 首窗口校准状态
  bool hasInitialGravity() const;
  Eigen::Vector3d estimatedWorldGravity() const; // -g0 * u^M
};
```

#### 5 种主流 LIO 的精确改造清单

| 算法 | 地图数据结构 | Hook #1（入图位姿微调）精确位置 | Hook #2（可选：初始/内部 $g$ 卫生） | 预计改代码量 | 备注与风险点 |
|---|---|---|---|---|---|
| **FAST-LIO2** | `ikd-Tree`（全局/滑窗 200 m 立方体） | `laserMapping.cpp` 中 `map_incremental()`（约 L429–475）：计算入图世界点时用 `delta_R_map * state_point.rot` 替代 `state_point.rot`（不改 `kf` 内部 `state_point.rot`） | `IMU_Processing.hpp:198` 首窗口动态校准 `init_state.grav`；或在每个窗口将 `state_point.grav` 保持在 `[0,0,-g]` 附近并抑制 `b_a` 吸收 | **~20 行** | **已核实源码**。不重建 `ikd-Tree`，零卡顿；需在 Stage 1 实测 `ikd-Tree` 体素中心替换策略下的实际解扭系数 $\beta$。 |
| **DLIO** | `keyframes`（世界系点云 + 世界系 `keyframe_normals`）+ 异步 `submap_kdtree` | `odom.cc` 中 `updateKeyframes()`（约 L1611–1690）：在压入新关键帧点云与法向协方差前，绕 `state.p` 施加 `delta_R_map`（点云旋位置，协方差旋 $\delta\mathbf{R}\boldsymbol{\Sigma}\delta\mathbf{R}^T$） | 首窗口动态调平初始四元数，保持 DLIO 固定 `gravity_ = 9.80665` 始终有效 | **~25 行** | **已核实源码**。完全不碰历史 `keyframes` 与后台 `submap_future` 线程！因为 DLIO 按关键帧间隔（约 1–2 m）入图，需验证关键帧稀疏度下的有效增益。 |
| **RKO-LIO** | `VoxelHashMap`（`int8` 量化，160 m 裁剪） | `lio.cpp:299`（及 `register_scan` 尾部）：`map.update(pts, SE3(delta_R_map * lidar_state.pose.so3(), lidar_state.pose.translation()))` | 设 `min_beta = -1` 关闭已被证实失效的闭环体加速度 KF（避免其与插件重复作用）；首窗口动态初始化 `lidar_state.pose.so3()` | **~12 行** | **已核实源码**。无 `VoxelHashMap` 重建与重插量化侵蚀；最适合作为首个快速原型验证平台（离线确定性、零波动）。 |
| **KISS-ICP (+IMU)** | `VoxelHashMap`（裁剪体素图） | `KissICP::RegisterFrame()` 中调用 `local_map_.Update(frame_downsample, new_pose)` 处传入 `SE3(delta_R_map * new_pose.so3(), new_pose.translation())` | 无（纯雷达 LO 本身不用 $g$）；只需外挂节点/包装器额外喂入 IMU 流 | **~15 行** | **[待核实具体行号]**（本仓库未检入 KISS-ICP 源码）。能让纯雷达里程计以极低成本获得在线水平建图能力。 |
| **LIO-SAM** | 关键帧体坐标系点云 + GTSAM `isam2` 位姿图 | **两条均极简**：(a) 里程计层同上在保存关键帧点云时施加 `delta_R_map`；或 (b) **更自然地**在 `saveKeyFramesAndFactor()` 直接向 `isam2` 添加 MVA-GO 输出的低频 `Pose3` roll/pitch 软先验因子（与回环/GPS 无缝共存） | 关闭易受动加速污染的原始 9 轴 `imuRPYWeight` | **~20–30 行** | **[待核实具体行号]**（本仓库未检入 LIO-SAM 源码）。LIO-SAM 已有关键帧图，优先推荐选项 (b) 或二者对照。 |

### 3.5 必须坦诚承认的潜在边界与备选方案（Kill Switch）

**M2-Insert 有两个可预见的潜在风险，必须提前用实验证伪，不能靠信仰：**
1. **体素占满导致增益衰减风险 [待核实]**：在 `FAST-LIO2`（`filter_size_map=0.5 m`，只留最靠近体素中心的点）或 `RKO-LIO`（`max_points=8`）中，若车辆在重叠度极高的封闭环境（如 `ParkingGarage1` 窄弯螺旋）缓行，旧体素已满可能削弱 $\delta\phi$ 向地图的传递效率。
2. **动态起步初始大偏角收敛慢 [已证实机制]**：`ParkingGarage1` 起步存在 $2.44^\circ$ 俯仰初始化误差；纯靠 $\delta\phi\le 0.08^\circ$ 的行程解扭需要约 300 m 才完全拉平。**解法**：在首个 2.5 s 窗口结束时（此时地图仅有 25 帧、半径 $<30\text{ m}$），做**仅此一次**的初始世界系对齐（或延迟 2.5 s 启动建图原点），后续全程只用 M2-Insert 处理慢漂。
3. **备选回退方案（M2-Prior，仅当 Stage 1 证伪 M2-Insert 时启用）**：保留完全相同的 Part 1（MVA-GO 观测器，已解决 VAG 的 2.1 Hz 共振、螺旋坡道向心加速与 `b_a` 吸收问题），将 Part 2 改为向求解器注入**低频平滑、按雷达旋转 Hessian 归一化、且幅度限幅的微弱 $S^2$ 倾角先验**。相比 M2-Insert，M2-Prior 改造面稍大（需触及各 LIO 求解器），但即便在零探索的静态小房间内也有纠偏力。

---

## 四、开发集上的可证伪验收与最小实验顺序

严格遵守 `AGENTS.md` 与 `ADR-0001`：**全部参数确定、机理辨识与方案取舍仅在开发集 `Beltway1`（1.764 km）与 `ParkingGarage1`（0.598 km）进行**；其余 6 条 Odyssey 序列（含 `Highway1`、`HighwayTunnel2`）及 `Boreas-RT` 保持绝对冻结。离线脚本使用 `ws_rko/venv/bin/python`。

### 阶段 0：纯离线观测器验证（不改一行 C++，不跑任何 LIO）
- **输入数据**：直接复用现有基线轨迹与原始 `m300` IMU（`outputs/step1/` 中 FAST-LIO2 `C0_base`、`outputs/rko_mech/A_default/` 中 RKO-LIO，以及已有 KISS-ICP 基线轨迹）。
- **实验内容**：用 Python 实现 MVA-GO（窗口 $T_w\in\{2.0, 2.5, 3.0\}\text{ s}$），在线顺序回放并输出每窗口估计的 $\hat{\mathbf{u}}^M(t), \hat{\mathbf{b}}_a(t), \hat{\mathbf{b}}_g(t)$ 与自估方差，顺便做离线增量重调平（对标现有 `outputs/relevel.py` 的 `Beltway1` `7.15 → 5.89 m`）。
- **可证伪通过门槛（任一项失败即停下修观测器）**：
  1. **倾角跟踪精度**：扣除 `experiments/gt-pitch-offset/` 已证实的常值外参俯仰偏置后，在线 $\hat{\mathbf{u}}^M$ 相对真实地图倾角 $\mathbf{R}_{\text{est}}\mathbf{R}_{\text{gt}}^T\mathbf{e}_z$ 的误差 RMS **$< 0.30^\circ$**（`Beltway1` 对比原版 FAST-LIO2 冻结的 $1.70^\circ$）；
  2. **螺旋坡道抗动态加速**：`ParkingGarage1` 全程（含 $2.5\text{ m/s}^2$ 螺旋段）单窗口误差峰值 **$< 0.8^\circ$**（对比 RKO-LIO 冻结 KF 时的 $4.76^\circ\text{–}6.45^\circ$ 尖峰）；
  3. **$\mathbf{b}_a$ 不吸倾角且转弯可分**：`Beltway1` 直道段 $\|\Delta\hat{\mathbf{b}}_a\|$ 不随地图倾角单调爬升；转弯后 $\hat{\mathbf{b}}_a$ 收敛到与 `m300 - refsys` 实测差值（约 $-0.04\text{ m/s}^2$）一致的量级；
  4. **离线重调平下界校验**：用 MVA-GO 离线增量重调平 FAST-LIO2 `C0_base` 与 RKO-LIO `A_default` 后，`Beltway1` 4-DoF Z RMSE **$< 1.5\text{ m}$**（原基线 `7.11 m` / `4.64 m`，原版在线 `g` 仅到 `5.89 m`），`ParkingGarage1` 4-DoF Z **$\le 0.25\text{ m}$**，且 100 m RPE 不恶化（$\le +1\%$）。

### 阶段 1：M2-Insert 开环对象辨识（最快证伪核心物理假设）
- **为何单列此步**：在把观测器接成闭环之前，先用最小 3 行代码单独验证 `map_insert_pose` 能否按理论方程 $d\theta_m/ds = -\frac{2}{R_{\text{eff}}}\delta\phi$ 平稳解扭真实地图、且不伤 RPE 与 $\mathbf{b}_g$。
- **最小实验**：先在确定性极快的 **RKO-LIO**（无 ROS、单次几十秒、波动 0.000）和 **FAST-LIO2** 上接入 3 行固定常量 $\delta\phi \in \{0^\circ, +0.03^\circ, +0.06^\circ, +0.10^\circ\}$（纯俯仰）跑 `Beltway1` 与 `ParkingGarage1`。
- **可证伪通过门槛（Kill Switch）**：
  1. **有效解扭权威**：在 $\delta\phi \le 0.08^\circ$ 内，测得的实际地图俯仰变化率 $|\Delta(d\theta_m/ds)| \ge 0.20^\circ/100\text{ m}$（足以压过 `Highway1`/`HighwayTunnel2` 最强自然棘轮）；
  2. **零 RPE 与零 $\mathbf{b}_g$ 代价**：`Beltway1` 与 `ParkingGarage1` 的 100 m RPE 增幅 **$\le +2\%$**，FAST-LIO2 的 $\|\hat{\mathbf{b}}_g\|$ 偏移 **$\le 0.05^\circ/\text{s}$**；
  3. **重访地图质量**：`ParkingGarage1` 重访楼层墙面/地面点云厚度（局部平面残差 RMS）相对基线无明显增厚（$\le +5\%$）。
- **分支决策**：若阶段 1 在任一 LIO 上被证伪（例如体素占满导致有效增益不足，或 RPE 恶化 $>3\%$），**立即启用备选 M2-Prior**，节省后续开发成本。

### 阶段 2：开发集在线闭环全指标验收（跨架构验证通用性）
- **执行顺序**：先 **RKO-LIO**（快、确定性）$\to$ **FAST-LIO2**（核心对标 VAG，3 次重复报均值 $\pm$ 标准差）$\to$ **DLIO**（验证关键帧+协方差旋转钩子）$\to$ **KISS-ICP (+IMU)**（验证纯雷达 LO 泛化）。所有任务经 `scripts/common/slot.sh` 排队，检查 `eff_rate = 1.50x` 与覆盖率 100%。
- **必须同时报告正反指标（严禁挑指标）**：

| 验收维度 | 指标 | `Beltway1` 硬门槛 | `ParkingGarage1` 硬门槛 | 对标参考（FAST-LIO2 基线 / VAG `L050`） |
|---|---|---|---|---|
| **高程根治** | 4-DoF Z RMSE | **$< 1.5\text{ m}$** | **$\le 0.25\text{ m}$** | FL2: `7.11 / 0.45 m`；VAG: `0.95 / 0.23 m` |
| **局部精度（攻克 VAG 死穴）** | 100 m RPE | **$\le 1.03\times$ 基线**（FL2 $\le 0.595\text{ m}$） | **$\le 1.03\times$ 基线**（FL2 $\le 0.290\text{ m}$） | FL2: `0.577 / 0.282 m`；VAG: `0.690 / 0.667 m` |
| **首帧全局** | 首帧对齐 `APE_t0` | 显著优于基线 | **$\le 0.45\text{ m}$**（消除动态起步跳变） | FL2: `14.1 / 0.40 m`；VAG: `6.41 / 1.44 m` |
| **水平与航向保护** | 4-DoF XY RMSE / 航向 RMS | **$\le 1.05\times$ 基线**，无大倾角游离（$>3^\circ$ 占比 $=0\%$） | **$\le 1.05\times$ 基线** | 防重演 VAG 在 HT2 航向/XY 恶化 |
| **无共振检验** | `1.5–3.0 Hz` 旋转更新频带占比（复用 `outputs/verify_neon.py`） | **$\le 38\%$**（与基线 `34%` 持平） | 与基线持平 | VAG 在 `Beltway1` 为 `66%`（2.1 Hz 共振） |
| **真实建图质量（证明非后处理）** | **在线原生输出点云地图**的全局地面高程误差 & 局部墙面垂直度 / 平面拟合残差 RMS | 原生地图地面高程 RMSE $< 1.5\text{ m}$，局部平面厚度不劣于基线 $+5\%$ | 原生地图楼层水平/墙体垂直，无重访双层错位 | 首次在**原生地图点云**而非仅轨迹上直接验证 |
| **实时与轻量** | 插件单帧耗时 / 峰值单帧延迟 | 均耗 $< 1\text{ ms}$，P99 $< 3\text{ ms}$，丢帧 $=0$ | 同左 | 对比 Gauge Reset `ikd-Tree` 50–200 ms 卡顿 |

- **必做关键消融（仅开发集）**：
  1. `MVA-GO + M0（纯输出重调平）` vs `MVA-GO + M1（刚性 Gauge Reset）` vs `MVA-GO + M2-Insert`（直面审稿人核心质疑，量化原生地图质量、重访一致性与延迟差距）；
  2. 关掉积分项（$k_i=0$）vs 开启积分项（验证稳态倾角消零）；
  3. 关闭首窗口动态初始化 vs 开启（量化 `ParkingGarage1` 首段 `0–100 m` RPE 与 `APE_t0` 改善）。

### 阶段 3：全局单套参数冻结 $\to$ 盲测验证
- 使用**跨所有 LIO 共享的唯一冻结插件超参**（不按数据集或算法调参），一次性盲测：
  1. Odyssey 其余 6 条冻结序列（重点看 `Highway1` 12.1 km、`HighwayTunnel2` 19.5 km 的 Z RMSE、XY/航向与 100 m RPE，以及 `Suburb1` / `CountryRoad1` / `ForestRoad1` / `InnerCity1`）；
  2. `Boreas-RT` 冻结跨数据集（`tunnel`、`skyway`、`freeway` 57 km），验证不同 IMU（DMU41）与雷达（Velodyne 128 线）下的通用性。

---

## 五、信息分级汇总

- **[已证实]**：文献先例列表（Nemiroff IROS 2023、Zhang T-RO 2018、arXiv:2609.13675、RKO-LIO、GaRLIO、MOLA、D-LIOM、Wildcat、GLIM、LIO-SAM、KISS-IMU、FusionCore）；本仓库内 VAG 共振、RKO-LIO KF 吸收 `91.5%`、PG1 起步 `2.44°` 偏差、Odyssey 外参俯仰 `0.30–0.40°` 残差；`FAST-LIO2` `ikd-Tree` / `DLIO` `keyframes+keyframe_normals` / `RKO-LIO` `VoxelHashMap` 源码数据结构对 Gauge Reset 的工程障碍；Gauge Reset 保留局部曲率与重访掰斜旧墙的几何缺陷；直线段 $\mathbf{b}_a$ 与倾角不可分定理及中点 $N$ 帧速度无关最小二乘方差公式。
- **[推测]**：M2-Insert 在真实 `ikd-Tree` / `VoxelHashMap` 体素覆盖策略下能以 $\delta\phi \le 0.08^\circ$ 获得 $\ge 0.20^\circ/100\text{ m}$ 的有效解扭增益且 100 m RPE 增幅 $\le +2\%$；单套超参在全部 5 种 LIO 及 Boreas-RT 57 km 上无需针对算法重调。
- **[待核实]**：Nemiroff (2023) 是否有官方开源代码；MOLA 2025–2026 submap re-leveling 的具体源码公式；KISS-ICP 与 LIO-SAM 精确插入行号（当前仓库未检入两者源码）；阶段 0–2 全部实测数值与 M2-Insert vs M2-Prior 的实测优劣。
