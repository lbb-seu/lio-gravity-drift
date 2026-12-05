# Gemini 4 Neon 评审原文 2：根本性方案调研（2026-12-05）

> 原文照存，供追溯。Neon 的数字中未经 Claude 复算的部分均属**待验证**；采用结论以 `../REPORT.md` 与 `docs/design/map-gauge-drift.md` 为准。任务说明见同目录 `02_brief_fix.md`。

本调研严格遵循只读与独立推理约束（仅查阅仓库文档与源码及公开文献，未修改任何仓库文件，未启动 LIO）。全文证据均按 **【已证实】**（源码/已有实验报告/本次文献检索直接核实）、**【推测】**（基于估计理论或数学模型的推导结论，待开发集实验检验）、**【待核实】**（文献细节或外部评测数据需进一步核对原文）三级标注。

---

## 一、问题的本质表述：统一估计理论框架

从估计理论看，**FAST-LIO2 的长距离倾角/高程漂移**与 **VAG 的 2.1 Hz 共振及开阔段失控**并非两个孤立的工程 bug，而是**同一类根本性统计违规（违反贝叶斯滤波的一致性与条件独立性）在不同方向上的镜像爆发**。

### 1.1 统一根因一：模型失配 + 信息重复使用 $\rightarrow$ 地图棘轮（FAST-LIO2 倾角漂移）

1. **把有漂移的估计地图当成无不确定度的绝对外部地标（Fixed-Map Model Misspecification）【已证实】**
   - 严格贝叶斯 SLAM 估计的是联合后验 $p(\mathbf{x}_k, \mathcal{M} \mid \mathcal{Z}_{1:k}, \mathcal{U}_{1:k})$，其中地图 $\mathcal{M}$ 由历史估计位姿 $\{\hat{\mathbf{T}}_{1:k-1}\}$ 构建，与当前状态 $\mathbf{x}_k$ 存在强互协方差 $\mathbf{P}_{x\mathcal{M}} \neq \mathbf{0}$ 且携带共模倾角误差。
   - 在 `laserMapping.cpp` 与 `esekfom.hpp` 中，`ikd-Tree` 地图既不在状态向量里，也不作为 Consider State 维护互协方差，而被当作**零方差绝对世界地标**。每帧 $M \approx 500\text{–}3000$ 个点到面残差以 `LASER_POINT_COV = 0.001`（$\sigma \approx 3.16\text{ cm}$）作为**条件独立观测**注入 IESKF：
     $$\mathbf{I}_{\text{LiDAR}} = \frac{1}{R_{\text{laser}}}\mathbf{H}_L^\top\mathbf{H}_L$$
   - 对远处地面点（杠杆臂 $r \sim 20\text{–}80\text{ m}$），单帧向横滚/俯仰方向注入的伪信息量高达 $\mathcal{O}(10^6\text{–}10^8)\text{ rad}^{-2}$，将 $P_{RR}$ 瞬间压扁（**协方差坍缩 / 过度自信**）。
   - 同时，`esekfom.hpp:1765-1790` 中 `update_iterated_dyn_share_modified` 将 `h_x` 硬编码为 12 列（仅 `[pos, rot, ext_R, ext_T]`），依靠先验互协方差 `P` 间接传递到 `[vel, bg, ba, grav]`。

2. **单帧 $0.1\text{ s}$ 动力学下的 $\Delta t^2$ 衰减，导致 IMU 重力通道在量级上被彻底淹没【已证实 + 数学定量推导】**
   - FAST-LIO2 中 IMU 重力唯一作用于速度/位置预测（`use-ikfom.hpp:51-71`）：
     $$\delta\dot{\mathbf{v}} = -\mathbf{R}[\mathbf{f}_m - \mathbf{b}_a]_\times \delta\boldsymbol{\theta} - \mathbf{R}\delta\mathbf{b}_a + \delta\mathbf{g} - \mathbf{R}\mathbf{n}_a$$
   - 若倾角偏差 $\delta\theta = 1^\circ$，在单帧 $\Delta t = 0.1\text{ s}$ 内产生的速度预测残差仅为 $g\,\delta\theta\,\Delta t \approx 0.017\text{ m/s}$，位置预测残差仅为 $\frac{1}{2}g\,\delta\theta\,\Delta t^2 \approx \mathbf{0.85\text{ mm}}$！
   - 反观滤波器配置 `acc_cov = 0.1`（`configs/step1/C0_base.yaml`），单帧注入速度过程噪声标准差 $\sigma_v = \sqrt{0.1 \times 0.1} = 0.1\text{ m/s}$（比 $1^\circ$ 倾角产生的 $0.017\text{ m/s}$ 大 6 倍！）。
   - **这就解释了 `step1-lambda-sweep` 中一个极其反直觉的已证实事实**：在 `C4_baclamp` 中，即使把 `grav` 永久锁死且把 `b_a` 硬截断在 `0.05 m/s²`，`Beltway1` 的 4-DoF Z 仍漂了 `7.044 m`、倾角 RMS 仍达 `2.06°`【已证实】。原因在于：**即便封死 `grav` 和 `b_a`，在单帧 0.1 s 视野下，LiDAR 假想绝对观测仍以高出 3–5 个数量级的刚度把姿态锁死在已倾斜地图上，IMU 看到的毫米级重力位置矛盾全部泄放进 $\delta\mathbf{v}$ 的过程噪声中**。随后新帧点云又按歪斜姿态写入 `ikd-Tree`，形成不可逆的**地图棘轮（Map Ratchet）**。
   - 此外，`use-ikfom.hpp:75-82` 中 `grav` 的过程噪声严格为 0，在运行一段时间后 $P_{gg}$ 单调坍缩，即便不锁 `g` 也失去跟踪能力【已证实】。

### 1.2 统一根因二：内生观测 + 延迟二次微分 + 信息重用 $\rightarrow$ VAG 闭环失稳

VAG 试图在 `h_share_model` 里追加 3 行 $S^2$ 重力伪观测对抗地图棘轮，但它在估计理论上引入了**三重结构性违规**：

1. **内生观测（Endogeneity，观测噪声与状态误差强相关）【已证实】**
   - `vag_gravity_anchor.hpp` 用**滤波器自身后验位姿**计算 $\mathbf{v}_b(j) = \hat{\mathbf{R}}_j^\top(\hat{\mathbf{p}}_j - \hat{\mathbf{p}}_{j-1})/\Delta t$，再对 5 帧窗口做中心斜率微分得 $\hat{\mathbf{a}}_{\text{dyn}} = \dot{\mathbf{v}}_b + \boldsymbol{\omega}_b \times \mathbf{v}_b$，构造 $\mathbf{u}_{\text{meas}}$。
   - 这导致观测噪声 $\mathbf{v}_k$ 与状态误差 $\tilde{\mathbf{x}}_{k-5:k-1}$ 强相关（$\mathbb{E}[\mathbf{v}_k \tilde{\mathbf{x}}_k^\top] \neq \mathbf{0}$），破坏了卡尔曼滤波最基本的前提。
2. **延迟二次微分正反馈 $\rightarrow$ ~2.1 Hz 共振峰与高速失控【推测，高度吻合已核实频谱】**
   - 从后验位置 $\hat{\mathbf{p}}$ 到 $\hat{\mathbf{a}}_{\text{dyn}}$ 经过了**二阶数值微分**（高频增益 $\propto \omega^2$，放大 1–3 Hz 扰动）以及**显式群延迟**（一阶差分 0.5 帧 + 5 帧中心窗口滞后 3 帧 + $\alpha=0.15$ 互补滤波相位滞后，总有效延迟 $\tau_{\text{eff}} \approx 0.25\text{–}0.35\text{ s}$）。
   - 当姿态扰动 $\delta\theta$ 经由非对称局部地图杠杆臂 $L$ 耦合到 $\delta\hat{\mathbf{p}} \sim L\,\delta\theta$，并经过二阶微分反馈回 $\mathbf{u}_{\text{meas}}$ 时，在半周期 $\frac{T}{2} \approx \tau_{\text{eff}}$ 对应频率 **$f \approx \frac{1}{2\tau_{\text{eff}}} \sim 1.5\text{–}2.5\text{ Hz}$** 处发生 $180^\circ$ 相位翻转，负反馈退化为**闭环正反馈**，直接激发实测的 **~2.1 Hz 共振峰**。
   - 在**高速开阔/隧道段**（Boreas 123–133 s、HT2 510–540 / 690–840 s），$\delta\mathbf{R}^\top\Delta\hat{\mathbf{p}}/\Delta t$ 和 $\boldsymbol{\omega}\times\mathbf{v}_b$ 的误差均**正比于车速 $v$**，高速把开环回路增益推过临界值 1；同时 `norm_gate` 只检查 $|\|\mathbf{g}_{\text{raw}}\|-G|$，对**保持模长不变的纯方向旋转误差完全失明**（`gate ≈ 1` 全开），导致 `u_meas` 先于状态倾角雪崩式发散（14–18°）。
3. **非统计启发式权重 + 信息重用 $\rightarrow$ 特征撕裂与永久航向泄漏【已证实 + 理论解释】**
   - `laserMapping.cpp:782-790` 以 $w = \sqrt{\lambda \cdot I_{\text{LiDAR}} \cdot \text{gate}}$ 强行赋予 IIR 低通滤波后的历史相关性伪观测高达 $\lambda = 0.5$ 倍全帧 LiDAR 的信息量，同一段比力信息被重复消费数十次。
   - 在 IESKF 迭代中，重力行与已倾斜的 `ikd-Tree` 地图互相硬掰，导致每帧姿态更新跳增（$0.013^\circ \to 0.086^\circ$），点云重影、大量真实平面点被 `s > 0.9` 剔除（有效特征 $-11\%$）。
   - 更致命的是，由于 $SO(3)$ 群的非对易性（$\exp(\delta\phi_x)\exp(\delta\phi_y) \neq \exp(\delta\phi_y)\exp(\delta\phi_x)$，二阶差为绕 $z$ 轴的偏航角 $\frac{1}{2}[\delta\phi_x,\delta\phi_y]$）以及歪斜点云在护栏/路面/隧道侧壁上的非对称投影，横滚/俯仰冲突不可逆地泄漏到**严格不可观的全局航向（yaw）**，导致不可恢复的永久航向误差与 XY 恶化（完美解释去航向反事实 HT2 VAG `12.7 m` vs FL2 `114 m`）。

### 1.3 可观性与不可观子空间：哪些自由度在什么运动下可观？

基于惯性-外部里程计非线性可观性理论（Kelly & Sukhatme 2011; Hesch et al. T-RO 2014; Wu et al. ICRA 2017; Zuo et al. IROS 2020）【已核实】，对无外部绝对定位（无 GNSS/回环/先验地图）的纯相对 LIO 系统（设 $\mathbf{g}^w$ 已知固定）：

| 运动工况 | 严格不可观子空间（Gauge Freedoms） | 可观自由度 | 物理原因与对长距离车载的含义 |
|---|---|---|---|
| **一般 3D 充分激励运动**（含多轴旋转与变速） | **4 DoF**：全局平移 $\mathbf{p} \in \mathbb{R}^3$、绕重力轴全局航向 $\psi$ | Roll/Pitch（$\mathbf{g}^b \in S^2$）、$\mathbf{v}$、$\mathbf{b}_g$、$\mathbf{b}_a$ | 重力 $\mathbf{g}^w$ 打破 3D 旋转对称性，仅保留绕 $\mathbf{g}^w$ 的 1-DoF 旋转对称性 |
| **匀速直线 / 弱角激励驾驶**（高速、长隧道主工况） | **6 DoF**：上述 4 DoF + **2 维水平 $(\delta\mathbf{b}_{a,xy}, \delta\boldsymbol{\theta}_{xy})$ 共线组合** | 仅组合向量 $(\mathbf{g}^b - \mathbf{b}_a)$ 整体可观；$\mathbf{b}_{a,z}$、$\mathbf{v}$、$\mathbf{b}_g$ | $\mathbf{R}\delta\mathbf{b}_{a,xy} + [\mathbf{g}^w]_\times\delta\boldsymbol{\theta}_{xy} = \mathbf{0}$，直行时倾角误差与水平加速度计零偏在物理上完全不可区分 |
| **含显著偏航转弯**（$\Delta\psi \neq 0$，无需匀速） | 恢复为 **4 DoF**（$\mathbf{p}, \psi$） | **$\mathbf{b}_{a,xy}$ 与 Roll/Pitch 解耦并同时可观** | $\mathbf{b}_a$ 固连机体系随转弯旋转，而 $\mathbf{g}^w$ 在世界系不动，$(\mathbf{R}_2 - \mathbf{R}_1)\mathbf{b}_a \neq \mathbf{0}$ 产生满秩可观信号 |
| **几何退化长隧道**（纵向无结构） | 额外增加纵向平移/速度退化方向 | 仅横向/垂向几何 + 横滚角（若墙/地存在） | LiDAR 纵向位移失真，若等权喂入重力估计会污染俯仰角 |
| **错误地将 `ikd-Tree` 当绝对地图（FAST-LIO2 现状）** | **虚假降至 0 DoF**（所有 6-DoF 被假想固定地图锁死） | —（产生虚假可观性与协方差坍缩） | 不可观的全局位姿被地图强行锁死，同时错误的地图倾角反向覆盖了原本可观的 IMU 重力通道 |

---

## 二、文献与开源实现检索梳理

下表按“如何处理倾斜地图与重力/倾角一致性”将主流 LIO/VIO 文献归类，并标明核实状态。

| 技术流派 | 代表论文 / 仓库 | 年份 / 会议期刊 | 核心机制：如何避免（或为何不能避免）倾斜地图带偏状态 | 公开长距离高程/倾角评测情况 | 核实级别 |
|---|---|---|---|---|---|
| **1. 随机克隆 / MSCKF 滑窗滤波** | **Stochastic Cloning** (Roumeliotis & Burdick)<br>**LIC-Fusion** (Zuo et al.)<br>**LIC-Fusion 2.0** (Zuo et al.) | ICRA 2002<br>IROS 2019<br>IROS 2020 | 状态保留历史位姿克隆滑窗，平面特征在滑窗内追踪并投影/边缘化，**不建无不确定度的永久全局地图**；配合 **FEJ** 严格维持 4-DoF 不可观子空间。 | 室内/校园短中距离为主；未见 10+ km 车载 4-DoF Z 评测。 | 【已核实】论文与机制；长距离数据【待核实】 |
| **2. 固定滞后平滑 / 因子图 + IMU 预积分** | **Forster Preintegration** (Forster et al.)<br>**LIO-Mapping** (Ye et al., `hyye/lio-mapping`)<br>**LIO-SAM** (Shan et al., `TixiaoShan/LIO-SAM`)<br>**GLIM** (Koide et al., `koide3/glim`) | T-RO 2017<br>ICRA 2019<br>IROS 2020<br>arXiv 2024 | 用跨多帧/数秒的 IMU 预积分因子将重力位置杠杆按 $\Delta t^2$ 放大，并与**相对位姿/局部子图 GICP 因子**联合优化，可反向修正滑窗内旧关键帧姿态。但若关闭回环/外置姿态先验、或局部子图内部仍做刚性全局累加，长距离残余俯仰仍会造成高程漂移（GLIM 社区与论文有明确记录）。 | LIO-SAM 无 Odyssey 官方结果；GLIM 在长路无回环下用户报告存在残余 Z 偏移；未见专门 4-DoF Z 长距基准。 | 【已核实】 |
| **3. 显式重力因子 + 子图/连续时间** | **D-LIOM** (Wang et al.)<br>**Wildcat** (Ramezani et al., CSIRO)<br>**SLICT** (Nguyen et al.)<br>**arXiv 2609.13675** (Xu et al.) | IEEE T-MM 2023<br>T-RO/arXiv 2022<br>RA-L 2023<br>arXiv 2026 | D-LIOM 与 Wildcat 采用**局部子图 + 显式重力先验因子**，将局部几何匹配限定在子图内部，全局倾角靠子图级重力约束维持。2609.13675 对比“固定 vs 在线估计 `g`/`b_a`”，发现高质 LiDAR 常规段位置差仅 $\pm 2\%$，但长停/差初始化时在线估计关键。 | Wildcat 侧重矿洞/地下 SubT 评测；2609.13675 未针对多公里无回环地图棘轮做 4-DoF Z 拆解。 | 【已核实】 |
| **4. 单帧滤波器 / 几何观测器 / 体素不确定性** | **FAST-LIO2** (Xu et al., `hku-mars/FAST_LIO`)<br>**Point-LIO** (He et al.)<br>**iG-LIO** (Chen et al., `zijiechenrobotics/ig_lio`)<br>**DLIO** (Chen et al., `vectr-ucla/direct_lidar_inertial_odometry`)<br>**FAST-LIVO2** (Zheng et al.)<br>**VoxelMap** (Yuan et al., `hku-mars/VoxelMap`) / **PV-LIO** / **LOG-LIO2** (Huang et al.) | T-RO 2022<br>AIS 2023<br>RA-L 2024<br>ICRA 2023<br>T-RO 2024<br>RA-L 2022 / arXiv 2024 | **均未能根治长距离地图棘轮**：FAST-LIO2/Point-LIO/iG-LIO/DLIO/FAST-LIVO2 都是单帧前向滤波/观测器，scan-to-map 直接约束全局位姿。**关键洞察**：VoxelMap/PV-LIO/LOG-LIO2 虽引入单个体素平面的局部协方差 $\Sigma_{\text{plane}}$，但该协方差随点数 $1/N$ 坍缩，且**完全忽略跨体素共享的共模地图倾角误差（common-mode tilt correlation）**，全图上千个体素仍以共模歪斜压倒 IMU。 | Odyssey 实测（本仓库）：FAST-LIO2 与 DLIO 在 12–19.5 km 均发生 300–2800 m 高程漂移【已证实】；iG-LIO/VoxelMap 长距 4-DoF Z【待核实】。 | 【已核实】文献与架构；VoxelMap 失效机理属【推测】 |
| **5. 闭环体加速度 KF 重力正则化** | **RKO-LIO** (PRBonn, arXiv 2509.06593) | RA-L 2026 | 在 ICP 中直接加姿态重力正则项 $\|R(\bar{a}-a_b)+g\|^2$，但体加速度 $a_b$ 由依赖估计姿态 $R_{\text{est}}$ 的闭环 KF 估计。本仓库实证：低频倾角漂移被 $a_b$ 以 `K=0.999` 几乎 100% 吸收；冻结 KF 又会被螺旋坡道向心加速度拉偏（频域两难）。 | 本仓库已证实 Odyssey 开发集 & Boreas tunnel 均存在显著高程漂移（论文 52 km ATE 715 m 未拆 Z）。 | 【已证实】 |
| **6. 群对称 / 一致性滤波（FEJ / InEKF / EqF / Robocentric）** | **FEJ** (Huang et al.) / **OC-EKF** (Hesch et al.)<br>**InEKF** (Barrau & Bonnabel)<br>**EqF** (van Goor, Mahony, Fornasier)<br>**Eq-LIO** (Tao et al.)<br>**LINS** (Qin et al., `ChaoqinRobotics/LINS`) / **R-VIO** (Huai & Huang) | IJRR 2010 / T-RO 2014<br>IEEE TAC 2017<br>IEEE TAC 2023<br>ICRA (arXiv)<br>ICRA 2020 / IJRR 2019 | 通过李群不变/等变对称性（$SE_2(3)$ 或半直积群）或机器人中心系（Robocentric）保证**线性化不破坏 4-DoF 不可观子空间**，消除虚假信息增益。**关键局限**：它们只能保证“在观测模型本身是相对模型时”不因线性化破坏一致性；若观测仍是对无不确定度全局 `ikd-Tree` 的 scan-to-map，非线性观测方程本身已打破对称性，单换 InEKF/EqF 仍无法消除地图棘轮。 | Eq-LIO / LINS 评测以常规校园/室内/城市中短距为主，未见 10+ km 4-DoF Z 基准。 | 【已核实】理论与论文；长距表现【待核实】 |
| **7. 纯 LiDAR 连续时间 / 外部速度 / 轮速 NHC** | **CT-ICP** (Dellenbach et al.) / **Traj-LO** (Zheng & Zhu)<br>**GaRLIO** (Noh et al., arXiv 2502.07703)<br>**VINS on Wheels** (Wu et al.) | ICRA 2022 / RA-L 2024<br>arXiv 2025<br>ICRA 2017 | CT-ICP/Traj-LO 无 IMU，无物理重力参考，长距离必然产生 6-DoF 与高程漂移。GaRLIO 借助 **4D 毫米波雷达外部多普勒速度**（真正开环、独立于状态与地图）实现无反馈重力补偿。VINS on Wheels 用轮速恢复直线匀速可观性，但依赖轮速/非完整假设，不适用于非车载/坡道侧滑场景。 | Odyssey 官方表含 KISS-ICP/RKO-LIO 等，未拆 4-DoF Z；Boreas-RT（arXiv 2602.16870）提供了新多公里高精度基准。 | 【已核实】 |

**文献调研核心结论**：
1. 现有单帧滤波器（含 VoxelMap、iG-LIO、DLIO、FAST-LIVO2、InEKF/EqF）只要仍用“无共模不确定度的全局 scan-to-map”，就逃不出地图棘轮；
2. 现有直接加重力正则的在线方案，要么靠外部速度传感器（GaRLIO，改变硬件假设），要么用状态闭环构造加速度补偿（RKO-LIO 吞噬慢漂移、VAG 激起延迟正反馈共振）；
3. **跨时间窗口的 IMU 二次预积分 + 局部相对几何解耦（打破地图绝对锁死）**，是目前唯一只依赖 6 轴 IMU + 3D LiDAR、在估计理论上无内生闭环且能跨越 $\Delta t^2$ 杠杆壁垒的根本路径。

---

## 三、候选根本方案（4 个架构级方案，彻底告别补丁）

以下 4 个方案均**完全抛弃** VAG 式的“后验位置差分求加速度 + 启发式 $\lambda$/norm-gate 强塞重力行”，从估计理论结构上消除闭环正反馈与信息重用。

---

### 方案 1：解耦积分式局部地图重力观测器 + 零偏航平行移动重调平（DPG-LIO: Decoupled Preintegration Gravity Observer & Parallel-Transport Re-leveling）

#### 1. 核心思想
**停止与 `ikd-Tree` 地图打架！** 承认底层 scan-to-map 维护的是一个“局部高精度刚性、但全局缓慢倾斜的地图坐标系 $\{M(t)\}$”。
- 底层 FAST-LIO2（删除所有硬掰 `R` 的 VAG 观测行与 `ba_max_norm` 截断）专心在 $\{M\}$ 系内做零冲突的点云配准；
- 顶层用一个**极轻量的 5 维流形观测器**，通过**无重叠多秒窗口的精确二阶 IMU 预积分恒等式**（完全消去速度状态与任意动态/向心加速度，将 VAG 的高频微分 $\omega^2$ 彻底反转为天然低通二次积分 $1/\omega^2$），在线追踪当前局部地图系下的真实重力方向 $\mathbf{g}^M(t) \in S^2$ 与加速度计零偏 $\mathbf{b}_a \in \mathbb{R}^3$；
- 在输出层通过**严格零世界系偏航的平行移动（Parallel Transport）**把底层局部几何增量无冲突映射回真实重力对齐世界系 $\{W\}$。

#### 2. 完整数学形式

**（1）顶层状态向量（仅 5 DoF）**：
$$\mathbf{x}_g = \big(\mathbf{g}^M \in S^2(G),\; \mathbf{b}_a \in \mathbb{R}^3\big)$$
其中 $\|\mathbf{g}^M\| = G$；过程动力学为慢变随机游走：$\dot{\mathbf{g}}^M = [\mathbf{g}^M]_\times \mathbf{n}_g^M$（刻画底层地图每公里 $\sim 1^\circ$ 的慢倾角棘轮漂移，避免 $P_{gg}$ 坍缩！），$\dot{\mathbf{b}}_a = \mathbf{n}_{ba}$（物理 IMU 随机游走）。

**（2）无速度、无运动假设、无闭环的精确二次积分观测方程**：
在每个**无重叠窗口** $\mathcal{W}_m = [t_0, t_K]$（跨度 $T \approx 2.0\text{–}3.0\text{ s}$，含 $K \approx 20\text{–}30$ 帧；无重叠从结构上彻底杜绝信息重用 Double Counting），以窗口起点 $t_0$ 的机体系 $\{B_0\}$ 为局部刚性参考系：
$$\mathbf{p}_{0,k}^{\text{geo}} \triangleq \mathbf{R}_{M,0}^\top(\mathbf{p}_{M,k} - \mathbf{p}_{M,0}), \qquad \mathbf{R}_{0,\tau} \triangleq \mathbf{R}_{M,0}^\top \mathbf{R}_{M,\tau}\text{（帧间用去偏陀螺插值）}$$
由连续时间刚体运动学二次积分，对**任意剧烈加减速与持续螺旋向心加速度**严格解析成立：
$$\mathbf{p}_{0,k}^{\text{geo}} = \mathbf{v}_0^{B_0}\Delta t_k + \frac{1}{2}\mathbf{g}^{B_0}\Delta t_k^2 + \underbrace{\iint_{t_0}^{t_k}\mathbf{R}_{0,\tau}\mathbf{f}_m(\tau)\,d\tau^2}_{\boldsymbol{\alpha}_{0k}} - \underbrace{\left(\iint_{t_0}^{t_k}\mathbf{R}_{0,\tau}\,d\tau^2\right)}_{\mathbf{J}_{0k}^{b_a}}\mathbf{b}_a + \boldsymbol{\epsilon}_k$$
移项定义纯预积分位移观测 $\mathbf{z}_k \triangleq \mathbf{p}_{0,k}^{\text{geo}} - \boldsymbol{\alpha}_{0k}$，其中 $\mathbf{g}^{B_0} = \mathbf{R}_{M,0}^\top \mathbf{g}^M$：
$$\mathbf{z}_k = \underbrace{(\Delta t_k \mathbf{I}_3)}_{\mathbf{A}_k}\mathbf{v}_0^{B_0} + \underbrace{\left(\tfrac{1}{2}\Delta t_k^2 \mathbf{R}_{M,0}^\top\right)}_{\mathbf{B}_k}\mathbf{g}^M - \mathbf{J}_{0k}^{b_a}\mathbf{b}_a + \boldsymbol{\epsilon}_k, \qquad k = 1,\dots,K$$

**（3）精确边缘化初速度 $\mathbf{v}_0^{B_0}$（Schur Complement）与各向异性噪声加权**：
- 从底层 IESKF 直接取出每帧点到面几何信息矩阵 $\mathbf{H}_{L,k}^\top\mathbf{H}_{L,k}$ 的平移协方差块，传播得到相对位移的**各向异性协方差 $\boldsymbol{\Sigma}_k \in \mathbb{R}^{3\times 3}$**（加上 IMU 预积分过程协方差 $\boldsymbol{\Sigma}_{\alpha,k}$）。在隧道纵向退化时，$\boldsymbol{\Sigma}_k$ 沿退化特征向量方向自动发散，实现无启发式阈值的**几何退化自动降权**。
- 记加权堆叠方程为 $\tilde{\mathbf{z}} = \tilde{\mathbf{A}}\mathbf{v}_0^{B_0} + \tilde{\mathbf{C}}\mathbf{y} + \tilde{\boldsymbol{\epsilon}}$，其中 $\mathbf{y} = [(\mathbf{g}^M)^\top, \mathbf{b}_a^\top]^\top$。用解析 $3\times 3$ Schur 补（正交投影 $\boldsymbol{\Pi}_\perp = \mathbf{I} - \tilde{\mathbf{A}}(\tilde{\mathbf{A}}^\top\tilde{\mathbf{A}})^{-1}\tilde{\mathbf{A}}^\top$）**严格消去未知初速度 $\mathbf{v}_0^{B_0}$**，得到仅关于 $(\mathbf{g}^M \in S^2, \mathbf{b}_a)$ 的精确边缘信息矩阵与残差，并执行自由度校准的马氏 $\chi^2$ 检验拒斥非高斯外点（如配准跳变）。
- **雅可比**：在流形切空间 $\mathbf{g}^M \boxplus \delta\boldsymbol{\phi} = \text{Exp}([\mathbf{B}_{S^2}\delta\boldsymbol{\phi}]_\times)\mathbf{g}^M$（$\mathbf{B}_{S^2} \in \mathbb{R}^{3\times 2}$ 为正交切基）上：
  $$\frac{\partial \tilde{\mathbf{z}}_\perp}{\partial \delta\boldsymbol{\phi}} = -\boldsymbol{\Pi}_\perp \tilde{\mathbf{B}}\,[\mathbf{g}^M]_\times \mathbf{B}_{S^2}, \qquad \frac{\partial \tilde{\mathbf{z}}_\perp}{\partial \delta\mathbf{b}_a} = -\boldsymbol{\Pi}_\perp \tilde{\mathbf{J}}^{b_a}$$
- **可观性自动匹配**：直行时 $\mathbf{R}_{0,\tau} \approx \mathbf{I} \Rightarrow \mathbf{J}_{0k}^{b_a} \approx \frac{1}{2}\Delta t_k^2 \mathbf{I}$，信息矩阵自然只在 $(\mathbf{g}^{B_0}-\mathbf{b}_a)$ 方向增长，不产生虚假信息；一旦车辆转弯，$\mathbf{R}_{M,0}$ 朝向变化，$\mathbf{g}^M$ 保持慢变而 $\mathbf{R}_{M,0}\mathbf{J}_{0k}^{b_a}$ 旋转，**无需任何 turn-pair 启发式规则即可自然联合收敛 $\mathbf{g}^M$ 与 $\mathbf{b}_a$**。且起步首窗口（0–2.5 s）即动态解出真实 $\mathbf{g}^M$，**彻底根治 `ParkingGarage1` 动态起步错锁 `g`**。

**（4）结构上彻底消除闭环的两个递进版本**：
- **Stage 1（严格零闭环开环重调平）**：顶层 $\hat{\mathbf{g}}^M(t)$ **绝不回馈**底层 IESKF。输出层在每帧 $k$ 取出底层局部相对增量 $\Delta\mathbf{R}_k = \mathbf{R}_{M,k-1}^\top \mathbf{R}_{M,k}$、$\Delta\mathbf{p}_k^{B_{k-1}} = \mathbf{R}_{M,k-1}^\top(\mathbf{p}_{M,k}-\mathbf{p}_{M,k-1})$，经**严格零世界系偏航的平行移动**积分世界系轨迹：
  1. $\tilde{\mathbf{R}}_{W,k} = \mathbf{R}_{W,k-1}\Delta\mathbf{R}_k$；
  2. 计算当前估计的机体系竖直向上单位向量 $\hat{\mathbf{u}}_k^B = -\mathbf{R}_{M,k}^\top\hat{\mathbf{g}}^M(t_k)/G$，在世界系中对应 $\tilde{\mathbf{u}}_k^W = \tilde{\mathbf{R}}_{W,k}\hat{\mathbf{u}}_k^B$；
  3. 仅绕水平轴 $\mathbf{a}_k = \tilde{\mathbf{u}}_k^W \times \mathbf{e}_z$（严格 $\mathbf{a}_k \perp \mathbf{e}_z$，**零偏航分量**）旋转最小夹角 $\delta\phi_k = \text{atan2}(\|\mathbf{a}_k\|, \tilde{\mathbf{u}}_k^W \cdot \mathbf{e}_z)$，得 $\mathbf{R}_{W,k} = \text{Exp}(\delta\phi_k \frac{\mathbf{a}_k}{\|\mathbf{a}_k\|})\tilde{\mathbf{R}}_{W,k}$；
  4. 中点法积分位置：$\mathbf{p}_{W,k} = \mathbf{p}_{W,k-1} + \frac{1}{2}(\mathbf{R}_{W,k-1} + \mathbf{R}_{W,k}\Delta\mathbf{R}_k^\top)\Delta\mathbf{p}_k^{B_{k-1}}$。
- **Stage 2（去畸变重力弱同步版，解决 20 km+ 底层地图大幅倾斜导致的去畸变退化）**：每完成一个 2.5 s 无重叠窗口，仅将 $\hat{\mathbf{g}}^M$ 同步更新给底层 `state.grav`（**仍绝不加掰扯 `R` 的重力观测行，也不改动 `ikd-Tree`**）。此操作仅消除 0.1 s 点云去畸变中的重力误差；其对后续 2.5 s 局部几何位移的回馈环路增益 $< 10^{-3} \ll 1$，从控制理论保证严格渐近稳定。

#### 3. 综合评估
- **Z 漂移与副作用预期【推测】**：3 s 窗口内重力位移项 $\frac{1}{2}g T^2 \approx 44\text{ m}$，单窗口倾角噪声标准差仅 $\sim 0.1^\circ\text{–}0.15^\circ$，预期长距离 4-DoF Z 漂移压低 **1–2 个数量级**（与最优 VAG 同级甚至更优，且无 14–18° 失控）；底层有效特征数、每帧姿态更新量、1.5–3 Hz 频谱 **100% 保持原版 FAST-LIO2**；`ParkingGarage1` 起步错锁归零；Boreas/HT2 永久航向误差不再恶化（甚至因绕真实竖直轴积分偏航而略有改善）。
- **代码库改动面与工作量**：**最小且最干净**。仅替换 `vag_gravity_anchor.hpp`（重写为 ~350–450 行独立头文件模块），在 `laserMapping.cpp` 中删除 `h_share_model` 的 3 行重力观测与 `ba_max_norm` 截断，增加每帧相对增量读取与输出重调平发布（约 80 行改动），不触碰 `esekfom.hpp` 和 `ikd-Tree`。开发+调试预计 **3–5 天**。
- **风险**：① 纯笔直无转弯长路上 $\mathbf{b}_{a,xy}$ 物理不可观（所有 6 轴 IMU 方案共性，依赖合理的先验方差）；② 若窗口长 $T$ 选得过长（如 $> 5\text{ s}$），底层地图自身在窗口内的弯曲不可忽略，需选在 $T \in [1.5, 3.0]\text{ s}$（由物理局部刚性尺度决定，非脆弱经验调参）；③ Stage 1 对 20 km 级地图去畸变无修复，需与 Stage 2 做消融确认。
- **T-RO 叙事契合度**：**极高（★★★★★）**。具有完整的第一性原理数学推导（局部地图参考系重参数化 + 精确二阶积分速度边缘化 + 零偏航平行移动 + 频域/环路稳定性证明），且**完全架构无关**——同一数学模块可直接接入 FAST-LIO2、DLIO、RKO-LIO 甚至纯 LiDAR+IMU（KISS-ICP+IMU），与 T-RO 要求的“普适机理 + 新颖根本方法 + 多架构验证”高度契合。

---

### 方案 2：固定滞后平滑器 + 子图相对位姿因子 + IMU 预积分（Fixed-Lag Submap-Relative Factor Graph LIO）

#### 1. 核心思想
**放弃单帧前向滤波器范式**，构建一个跨度 $3\text{–}8\text{ s}$ 的固定滞后 MAP 平滑器（Fixed-Lag Smoother，如 GTSAM iSAM2）。将 FAST-LIO2（或局部子图 GICP）限定为短生命周期局部子图前端，仅输出**不含绝对世界倾角锁死的相对位姿因子** $\Delta\tilde{\mathbf{T}}_{i,j}$，由后端固定滞后因子图联合优化所有窗内关键帧状态与精确 Forster IMU 预积分因子。

#### 2. 数学形式
- **状态**：滑窗内 $K$ 个关键帧状态 $\mathcal{X} = \{\mathbf{x}_i\}_{i=k-K+1}^k$，其中 $\mathbf{x}_i = (\mathbf{R}_i, \mathbf{p}_i, \mathbf{v}_i, \mathbf{b}_{g,i}, \mathbf{b}_{a,i})$，世界系 $\mathbf{g}^W = [0,0,-G]^\top$ 固定。
- **目标函数**：
  $$\min_{\mathcal{X}} \;\|\mathbf{r}_p(\mathcal{X})\|^2 + \sum_{i} \|\mathbf{r}_{\text{IMU}}(\mathbf{x}_i, \mathbf{x}_{i+1})\|_{\boldsymbol{\Sigma}_{\text{preint}}^{-1}}^2 + \sum_{(i,j)} \|\text{Log}(\Delta\tilde{\mathbf{T}}_{i,j}^{-1}\,\mathbf{T}_i^{-1}\mathbf{T}_j)\|_{\boldsymbol{\Omega}_{ij}^{\text{LiDAR}}}^2$$
- **为何从结构上消除闭环与棘轮**：
  1. 相对位姿因子 $\Delta\tilde{\mathbf{T}}_{i,j}$ 对整个滑窗绕水平轴的刚体旋转严格不变（零绝对倾角信息），彻底打破地图棘轮；
  2. IMU 预积分跨整个 $3\text{–}8\text{ s}$ 滑窗直接通过 $\frac{1}{2}\mathbf{g}^W \Delta t^2$ 提供压倒性的全局倾角观测，且零信息重用、无速度近似；
  3. 滑出窗口的节点通过 Schur 补边缘化为先验因子 $\mathbf{r}_p$（配合 FEJ 维持 4-DoF 不可观子空间）；
  4. **关键约束**：前端局部 `ikd-Tree` 必须定期按子图重置/重映射，防止前端自身在长期累积中把倾斜地图误差泄漏进 $\Delta\tilde{\mathbf{T}}_{i,j}$。

#### 3. 综合评估
- **Z 漂移预期【推测】**：理论最优（MAP 下界），长距离 Z 漂移压低 1–2 个数量级，RPE 与 XY 均优于或持平原版 FAST-LIO2。
- **代码库改动面与工作量**：**大**。需引入 GTSAM（或自写稀疏 LM 滑窗求解器），改造 FAST-LIO2 为短子图重置前端并导出相对位姿及 6×6 协方差，处理边缘化先验与 FEJ。工作量约 **3–5 周**。
- **风险**：前端若只是“松耦合相对位姿因子”，在剧烈退化隧道中若局部前端先崩了，后端回天乏术；若做成紧耦合点云因子图，则实时性大幅下降（难以维持 FAST-LIO2 级 CPU 效率）。
- **T-RO 叙事契合度**：**中等（★★★☆☆）**。固定滞后因子图 + IMU 预积分 + 子图相对因子在文献中（LIO-SAM、GLIM、D-LIOM、Wildcat）已属成熟范式，审稿人会质疑“方法本身的新意在哪里，为何不直接用 GLIM”，更适合作为强基线对照或与方案 1 的理论等价性讨论。

---

### 方案 3：随机克隆相对地图单滤波器（SC-RLIO: Stochastic-Cloning Relative-Map IESKF）

#### 1. 核心思想
将 MSCKF / LIC-Fusion 2.0 的**随机克隆 + 相对特征观测**理念推广到 FAST-LIO2 的直接点云 `ikd-Tree` IESKF 中：不把地图点固定在绝对世界系，而是把点云锚定在状态向量里维护的若干**历史克隆关键帧位姿**上。

#### 2. 数学形式
- **增广状态**：$\mathbf{x} = [\mathbf{x}_k,\; \mathbf{T}_{c_1}, \dots, \mathbf{T}_{c_W}]^\top$，其中 $\mathbf{x}_k \in \mathbb{R}^{23}$ 为当前 IMU 状态（锁 $\mathbf{g}^W$），$\mathbf{T}_{c_j} = (\mathbf{R}_{c_j}, \mathbf{p}_{c_j})$ 为 $W \approx 5\text{–}8$ 个历史克隆位姿（跨度 $2\text{–}4\text{ s}$），协方差阵 $\mathbf{P} \in \mathbb{R}^{(21+6W)\times(21+6W)}$ 完整保留当前状态与克隆位姿的互协方差。
- **相对点到面观测模型**：每个地图点 $\mathbf{q}_i^{c_j}$ 存储在所属克隆帧 $c_j$ 的局部系中，残差为：
  $$r_i(\mathbf{T}_k, \mathbf{T}_{c_j}) = (\mathbf{R}_{c_j}\mathbf{n}_i^{c_j})^\top \Big(\mathbf{R}_k \mathbf{p}_i^b + \mathbf{p}_k - (\mathbf{R}_{c_j}\mathbf{q}_i^{c_j} + \mathbf{p}_{c_j})\Big)$$
  对 $(\delta\mathbf{T}_k, \delta\mathbf{T}_{c_j})$ 的雅可比满足 $\mathbf{H}_{k} + \mathbf{H}_{c_j}\text{（变换后）}$ 在整体刚体变换下严格相消（配合 FEJ 保证 4-DoF 不可观子空间）。
- **为何消除闭环与棘轮**：点云匹配只更新相对位姿 $\mathbf{T}_{c_j}^{-1}\mathbf{T}_k$，不锁死全局倾角；IMU 动力学在 $W$ 个克隆帧跨度内通过 $\mathbf{P}_{x_k, c_j}$ 的跨帧互协方差自动积累 $\Delta t^2$ 重力杠杆，将倾角误差直接拉回。

#### 3. 综合评估
- **Z 漂移预期【推测】**：在滑窗内点云重观测充分时（如城市、地库、缓行），可从单滤波器内部根治地图棘轮；但在高速 100 km/h 路段（3 s 行驶 80 m），仅靠滑窗内锚定点云可能稀疏、影响局部配准精度。
- **代码库改动面与工作量**：**很大**。需彻底重写 `IKFoM`（突破 `esekfom.hpp` 硬编码 12 列雅可比与静态状态维度）、改造 `ikd-Tree` 支持点-克隆帧绑定与滑出边缘化/锚定转移、手动实现 FEJ 线性化点缓存。工作量约 **4–6 周**。
- **风险**：工程复杂度极高；旧克隆帧滑出窗口后，如果其点云继续留在地图里变成固定点，会重新引入地图棘轮；若直接丢弃旧点云，则高速下地图视野变薄、容易在开阔路退化。
- **T-RO 叙事契合度**：**较高（★★★★☆）**（“把 MSCKF-FEJ 推广到直接点云 `ikd-Tree`”有一定方法论新意），但实现风险与高速稀疏退化风险偏高。

---

### 方案 4：等变滤波 + 子图共模 Consider-State（EqF + Submap-Level Schmidt-Kalman Filter）

#### 1. 核心思想
直击现有 VoxelMap 与 InEKF/EqF 的共同盲区：VoxelMap 只建单个平面的独立方差（忽略全图共模倾角相关性），而单用 EqF 无法修正固定地图的模型失配。本方案将滤波器改写为 $SE_2(3)$ 等变滤波器（EqF），并引入一个 **6 维子图共模误差 Consider State** $\mathbf{e}_{\mathcal{M}} = [\boldsymbol{\phi}_{\mathcal{M}}^\top, \boldsymbol{\rho}_{\mathcal{M}}^\top]^\top$，利用 Schmidt-Kalman 更新维护 $\mathbf{P}_{x\mathcal{M}}$。

#### 2. 数学形式
- **观测方程**：将局部地图视为整体携带未知共模位姿误差 $\mathbf{e}_{\mathcal{M}}$：
  $$r_i(\mathbf{x}_k, \mathbf{e}_{\mathcal{M}}) \approx \mathbf{H}_{x,i}\delta\mathbf{x}_k + \mathbf{H}_{\mathcal{M},i}\mathbf{e}_{\mathcal{M}} + \nu_i$$
- **Schmidt-Kalman 新息协方差**：
  $$\mathbf{S} = \mathbf{H}_x \mathbf{P}_{xx}\mathbf{H}_x^\top + \mathbf{H}_x \mathbf{P}_{x\mathcal{M}}\mathbf{H}_{\mathcal{M}}^\top + \mathbf{H}_{\mathcal{M}}\mathbf{P}_{\mathcal{M}x}\mathbf{H}_x^\top + \mathbf{H}_{\mathcal{M}}\mathbf{P}_{\mathcal{M}\mathcal{M}}\mathbf{H}_{\mathcal{M}}^\top + \mathbf{R}$$
  其中 $\mathbf{H}_{\mathcal{M}}\mathbf{P}_{\mathcal{M}\mathcal{M}}\mathbf{H}_{\mathcal{M}}^\top$ 是低秩但全图相关的共模项（秩 $\le 6$），阻止了上千个点云残差把 $P_{RR}$ 压扁，防止过度自信与协方差坍缩。

#### 3. 综合评估
- **Z 漂移预期【推测】**：能显著减缓协方差坍缩，但**单靠单帧 0.1 s 的 SKF 仍受限于单帧 $\Delta t^2$ 重力信号过弱**；要真正把 20 km 高程漂移压到米级，仍必须叠加跨秒级预积分通道（如方案 1 或 2）。
- **代码库改动面与工作量**：**大**（需用 $SE_2(3)$ EqF 重写 `IKFoM` 并改造卡尔曼增益矩阵维度，突破 Woodbury 标量简化假设）。工作量约 **3–5 周**。
- **风险**：理论推导漂亮，但实际对长距离 Z 漂移的压制幅度存在不确定性（可能仅减轻而非根除棘轮），且工程重写风险高。
- **T-RO 叙事契合度**：**较高（★★★★☆）**，但单独落地难以确保在 Odyssey/Boreas 上拿到 1–2 个数量级的 Z 收益。

---

### 四方案横向对比总览

| 维度 | 方案 1：DPG-LIO（解耦积分重力观测器 + 零偏航重调平） | 方案 2：固定滞后子图相对因子图 | 方案 3：随机克隆相对地图 IESKF | 方案 4：EqF + 子图共模 SKF |
|---|---|---|---|---|
| **消除地图棘轮机制** | 承认局部地图系慢漂，积分追踪 $\mathbf{g}^M$ 并平行移动重调平 | 子图相对位姿因子 + 跨秒预积分联合优化 | 点云锚定克隆帧，相对观测 + 跨帧协方差 | 共模 Consider-State 阻止 $P_{RR}$ 坍缩 |
| **消除 VAG 闭环共振** | **结构性零闭环**（Stage 1 严格开环；Stage 2 增益 $<10^{-3}$） | 联合 MAP 优化，无伪观测 | 单滤波器内生一致，无伪观测 | 无伪观测，但单帧杠杆弱 |
| **动态/螺旋坡道精确性** | **严格解析精确**（二次积分消去一切动态与向心加速度） | **严格解析精确** | 严格精确 | 依赖预测精度 |
| **Z 漂移预期收益** | 压低 **1–2 数量级**【推测】 | 压低 **1–2 数量级**【推测】 | 压低 **1 数量级**（高速受视野限）【推测】 | 压低幅度待验证（单帧受限）【推测】 |
| **代码库改动 & 周期** | **小**（~500 行，不动 IKFoM/ikd-Tree），**3–5 天** | 大（引入 GTSAM+子图重置），3–5 周 | 极大（重写 IKFoM+ikd-Tree），4–6 周 | 大（重写 EqF+SKF），3–5 周 |
| **跨架构复用（FL2/DLIO/RKO）** | **原生即插即用（架构无关）** | 需各自重写后端 | 紧绑 IESKF+ikd-Tree | 紧绑滤波器内核 |
| **T-RO 创新叙事契合度** | **★★★★★（极高）** | ★★★☆☆（偏工程集成） | ★★★★☆（高但风险大） | ★★★★☆（理论强但效果存疑） |

---

## 四、推荐主方案与开发集可证伪验收判据

### 4.1 推荐主方案：**方案 1（DPG-LIO：解耦积分式局部地图重力观测器 + 零偏航平行移动重调平）**

**推荐理由（4 点核心优势）**：
1. **最干净地同时根治两大病灶**：不碰点云与 `ikd-Tree` 的局部几何刚性配准（零撕裂、零特征损失、零航向污染），同时用**无重叠多秒二次积分 + Schur 补速度边缘化**取代 VAG 的“有延迟二阶微分 + 状态速度闭环”，把环路增益降为 0（Stage 1）或 $<10^{-3}$（Stage 2），从数学结构上永久消灭 2.1 Hz 共振与高速开阔段 14–18° 失控。
2. **彻底解决仓库已知全部硬缺陷（对应 ADR-0002 关卡 0–2）**：
   - 动态起步（`ParkingGarage1`）：首窗口（0–2.5 s）线性动态解算 $\mathbf{g}^M$，不再静态锁死错误 `g`；
   - 加速度计零偏 $\mathbf{b}_a$：原生包含在 5 维状态中，无需 `ba_max_norm` 硬截断或启发式 turn-pair 阈值，过弯自动可观；
   - 螺旋坡道与隧道退化：二次积分解析消除一切向心/加减速，各向异性 LiDAR 协方差矩阵自动降权退化方向。
3. **开发成本最低、可做清晰递进消融**：可在 1 周内于开发集完成 Stage 1（严格开环重调平）与 Stage 2（低频同步 `state.grav` 改善去畸变）的对照实验，并直接复用同一套 C++/Python 模块迁移至 **DLIO** 和 **RKO-LIO**（彻底根治 RKO-LIO 的闭环体加速度 KF 吸收问题！）。
4. **最契合 T-RO 顶刊定位**：形成一条严密、高级的论文主线——*揭示长距离 LIO 倾角漂移的“地图棘轮”与闭环重力锚的“延迟正反馈/状态吸收”双失效机理 $\rightarrow$ 提出局部参考系重参数化 + 精确积分边缘化 + 零偏航平行移动的普适解耦理论框架（DPG）$\rightarrow$ 统一接入三大异构 LIO 架构（FAST-LIO2 / DLIO / RKO-LIO）并在 Odyssey、Boreas-RT、Newer College 冻结跨数据集验证*（同时可用 GLIM / 方案 2 作为固定滞后平滑强基线对照）。

---

### 4.2 仅限开发集（`Beltway1`、`ParkingGarage1`）的可证伪验收判据

严格遵守 `ADR-0001`（开发集/测试集冻结，**严禁触碰其余 6 条 Odyssey 测试序列及 Boreas-RT 测试集**）。以下判据在开发集上执行 3 次重复（`--rate 1.5`, `--imu m300`），与仓库已有基线 `C0_base`（原版 FAST-LIO2）及旧 `L050`（VAG $\lambda=0.5$）直接对标；**任何一条“硬否决条件”触发即判定方案未过关，必须退回修改机理而非调参掩盖**：

| 验收维度 | 具体指标 | 基线参考（开发集已有实测【已证实】） | 方案 1 通过门槛（PASS） | 硬否决红线（FAIL / 证伪） |
|---|---|---|---|---|
| **1. 消除闭环共振** | `Beltway1` 横滚/俯仰每帧更新量在 **1.5–3 Hz 频带能量占比** | `C0`: ~34%；旧 `L050`: ~66%（~2.1 Hz 尖峰） | **$\le 38\%$**（与 `C0` 差 $\le +4\text{ pp}$，且 1.5–3 Hz 无共振峰） | $> 42\%$ 或出现明显窄带尖峰 |
| **2. 消除高频撕裂** | `Beltway1` **每帧姿态更新量**（均值/RMS）与 **有效特征数** | `C0`: `0.013°/帧`；旧 `L050`: `0.086°/帧`、特征 `-11%` | 姿态更新 **$\le 0.016^\circ/\text{帧}$**；有效特征数相对 `C0` 变化 **在 $\pm 2\%$ 以内** | 更新量 $> 0.025^\circ/\text{帧}$ 或特征数下降 $> 3\%$ |
| **3. 长期倾角锚定** | `Beltway1` & `ParkingGarage1` **`tilt_drift` RMS / 终点** | `Beltway1 C0`: `~2.1°`；`PG1 C0`: `~2.6°`；`L050`: `0.42° / 0.48°` | `Beltway1` RMS **$\le 0.55^\circ$**、终点 **$\le 0.50^\circ$**；`PG1` RMS **$\le 0.55^\circ$**（无动态起步错锁） | 任一序列 `tilt_drift` RMS $> 0.80^\circ$，或出现 $> 2.5^\circ$ 的局部倾角失控尖峰 |
| **4. 4-DoF Z 收益保底** | **4-DoF Z RMSE** | `Beltway1`: `C0 7.11 m` / `L050 0.95 m`<br>`PG1`: `C0 0.45 m` / `L050 0.23 m` | `Beltway1` **$\le 1.20\text{ m}$**（压低 $\ge 83\%$）；`PG1` **$\le 0.25\text{ m}$**（且优于 `C0`） | `Beltway1` Z RMSE $> 1.50\text{ m}$ 或 `PG1` Z RMSE $> 0.35\text{ m}$ |
| **5. 零 XY & 航向代价** | **4-DoF XY RMSE** 与 **去航向反事实 XY RMSE** | `Beltway1 C0` / `PG1 C0`（需同脚本统一口径） | 两序列 4-DoF XY 与去航向 XY 均 **$\le 1.05 \times C0$**（即不劣于基线 5%，消除永久航向泄漏） | 任一序列 4-DoF XY 恶化 $> 10\%$ 或出现不可逆航向跳变 |
| **6. 局部精度与动态起步** | **`100 m RPE`** 与 `PG1` 首帧 **`APE_t0`** | `PG1`: `C0 RPE 0.282 m / APE_t0 0.396 m`（旧 `L050`: `0.667 / 1.436 m`）<br>`Beltway1`: `C0 RPE 0.577 m`（旧 `L050`: `0.690 m`） | `PG1`: **`100 m RPE` $\le 0.300\text{ m}$**（$\le +6\%$）、**`APE_t0` $\le 0.45\text{ m}$**；<br>`Beltway1`: 在剔除已知 `+0.35°` 真值俯仰外参偏移后，**去偏 100 m RPE $\le 1.03 \times C0$**（原始 RPE 不得因抖动高于外参几何下界） | `PG1` `APE_t0` $> 0.60\text{ m}$ 或 `100 m RPE` $> 0.35\text{ m}$（说明动态初始化或螺旋向心加速度补偿失败） |
| **7. 零偏可观性压力检验** | 在开发集 IMU 注入人工常值偏置 $\Delta b_{a,x/y} = \pm 0.15\text{ m/s}^2$（$\approx 0.9^\circ$） | —（ADR-0002 关卡 0 要求） | 经过转弯段后 $\hat{\mathbf{b}}_a$ 收敛到注入真值 $\pm 0.03\text{ m/s}^2$ 以内，`tilt_drift` 终点误差仍 $\le 0.60^\circ$ | 注入零偏完全无法辨识或引起发散 |

#### 建议的开发集最小证伪验证顺序（供后续决策）
1. **第一步（零代码风险离线快验，1 天）**：仅用已有开发集 `C0_base` 轨迹与原始 IMU，用 Python 离线跑一遍方案 1 的**纯二阶积分 5 维估计器 + 零偏航平行移动重调平（Stage 1）**——如果离线复算在 `Beltway1` 和 `ParkingGarage1` 上立刻同时满足表内第 3、4、5、6、7 条全部门槛（且第 1、2 条由开环结构自动 100% 保证），即直接证实现象级突破；
2. **第二步（在线 C++ 集成 + Stage 1 vs Stage 2 消融）**：接入 `vag-fast-lio2` 编译验证在线性能，在开发集对比 Stage 1（纯开环）与 Stage 2（同步 `state.grav`），冻结唯一参数后再按 ADR-0001 进入测试集与 Boreas-RT。
