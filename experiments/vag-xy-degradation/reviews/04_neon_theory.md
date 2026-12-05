# Gemini 4 Neon 评审原文 4：理论化审稿与补强（2026-12-05）

> 原文照存，供追溯。Neon 的数字中未经 Claude 复算的部分均属**待验证**；采用结论以 `../REPORT.md` 与 `docs/design/map-gauge-drift.md` 为准。任务说明见同目录 `04_brief_theory.md`。

以下以 **IEEE T-RO 审稿人（批判） + 理论合作者（重构）** 的双重角色，结合对远端仓库（`AGENTS.md`、ADR-0001/0002、各阶段 `REPORT.md`、`FAST_LIO` 与 `rko-lio` 源码，以及开发集 `Beltway1`/`ParkingGarage1` 已有 `states.csv` 的只读核验）的核查结果，逐一回答四个问题。全文严格标注 **`[已证实]` / `[推测]` / `[待核实]`**，未修改仓库，未运行 LIO。

---

## 一、T-RO 审稿人视角：对 Claude 理论化草案的严格批评

先给总评：**Claude 的主线框架（问题形式化 → 既有方法失效机理 → 规范不变观测 → 入图解耦融合 → 闭环界）具备 T-RO 骨架，但按当前表述直投 T-RO 会在一审被两位审稿人同时击穿**——原因在于：(1) 多处把已知经典结论包装成新定理；(2) **T1、T2、T3、M 各存在至少一处实质性数学漏洞或自相矛盾**；(3) 方法 M 声称“无手调参数、通用两钩子”，实际上既藏了调参又破坏了通用性。

### 1.1 哪些是真新意 vs 哪些是已知结论换说法？

| 模块 | 已知文献（审稿人必挑刺） | 真正可立住的 T-RO 新意（需重新锚定） |
|---|---|---|
| **P1 地图规范漂移** | 无全局参考时 4-DoF 规范自由度（3 平移 + 1 偏航，IMU 使 2-DoF 倾角可观）是教科书结论（Jones & Soatto IJRR 2011; Martinelli IJRR 2012; Zhang-Gallego-Scaramuzza T-RO 2018）。仅重述此点无贡献。 | **与 FEJ/OC-EKF/RI-EKF 形成“可观性对偶”**：经典 Joint SLAM/VIO 文献（Huang IJRR 2010; Zhang T-RO 2018; Barrau T-RO 2017）研究的是线性化错误在**不可观 4-DoF 子空间注入虚假信息**；现代 Scan-to-Map LIO 丢弃地图不确定度，产生**对偶病理**——零不确定度静态地图隐式实施 6-DoF 刚体固定，在**本应可观的 2-DoF 重力子空间制造“可观性饥饿”**，并将规范漂移固化为空间演化的局部地图规范场 $\mathcal{G}(s)$。 |
| **T1 统计根源** | “忽略路标/地图不确定度导致 EKF-SLAM 乐观与不一致”早在 Castellanos (2004)、Bailey (2006) 已知；“共模误差使 $N$ 点独立假设高估信息量”是基础统计结论。 | 将**(a) 单帧共模信息高估（压制 IMU）**、**(b) 跨帧滑窗入图自回归棘轮（含扩散 + 弹道双标度律）**、**(c) $Q_g=0$ 时变重力跟踪失配导致 $\mathrm{NEES}_g \propto k^2 \sim k^3$ 崩溃**三者耦合为定量可检验模型，预测长距离倾角/高程漂移率。 |
| **T2 内生失效** | “观测噪声与状态相关破坏最优性”过于笼统，算不上定理。 | 将当前主流两类重力约束的失败统一刻画为**内生运动学-重力耦合下的两种控制论病理**：**直流阻塞零点导致的频域水床权衡（RKO-LIO）** 与 **后验滑窗微分延迟导致的相位穿越共振失稳（VAG）**，并定量预言 91.5% 吸收与 ~2.1 Hz 共振峰。 |
| **T3 规范不变观测** | **核心警惕**：利用两段预积分消去中点速度得到仅含相对位姿 + IMU 预积分的重力观测，在 VIO 初始化与惯性标定中**已成熟存在**（Martinelli 2014; Forster T-RO 2017; ORB-SLAM3; **Nemiroff IROS 2023**）。绝不能声称首创该代数消元。 | 承认消元恒等式源自先例，将新意收敛到：**在时变地图规范场 $\mathcal{G}(s)$ 下的零阶规范不变性 + 一阶规范速率灵敏度界**，以及在平地转弯下**将 $b_{a,\perp}$ 与外参倾角残差合并为可联合辨识的机体系等效偏置 $b_{\text{eff},\perp}$** 的精确 Fisher 信息界。 |
| **M 入图作为融合** | 位姿图后端加重力边+重映射（MOLA/RKO-SLAM 2026 PR; Kubelka IROS 2022; Nemiroff 2023）已有先例，但依赖后端关键帧图与重投影。 | **无后端、纯增量地图 LIO 的“跟踪位姿 vs 入图位姿”解耦范式**：保持前端配准 100% 忠于当前局部地图（零 RPE 代价），仅将入图算子建模为受局部几何失真预算约束的重力一致 MAP 融合，通过两行钩子适配任意增量式 LIO。 |

### 1.2 草案中必须纠正的 6 处数学错误与不严谨之处

1. **【严重数学错 — T3】`b_a` 可观性 Fisher 信息不是 $\propto \sin^2\Delta\psi$，而是 $\propto 4\sin^2(\Delta\psi/2) = 2(1-\cos\Delta\psi)$！**
   - 若按 $\sin^2\Delta\psi$，车辆掉头 $\Delta\psi = 180^\circ$ 时 $\sin^2\pi = 0$，岂非掉头反而不可观？恰恰相反，两段航向差 $\Delta\psi$ 时，差分观测引入 $(R_z(\Delta\psi) - I)b_{a,\perp}$，其范数平方为 $\|(R_z(\Delta\psi)-I)b_{a,\perp}\|^2 = ((1-\cos\Delta\psi)^2 + \sin^2\Delta\psi)\|b_{a,\perp}\|^2 = 4\sin^2(\Delta\psi/2)\|b_{a,\perp}\|^2$，在 $\Delta\psi = \pi$ 时达到最大值 $4$。
   - 此外，草案漏掉了关键前提：**必须假设两窗口间地图相对旋转漂移远小于 $\|b_{a,\perp}\|/g$**（即短程转弯才高信噪比可观），且平地转弯只能辨识合成量 $b_{\text{eff},\perp} = b_{a,\perp} - [g^B]_\times \delta\theta_{IL}$。

2. **【严重数学错 — T3】“对地图规范 $\Theta$ 不变 $\Rightarrow$ 与施加在地图上的修正统计独立、不存在环路”不成立！**
   - 相对位姿 $T_{10} = T_1^{-1} T_0, T_{12} = T_1^{-1} T_2$ 只对**常值规范（zeroth-order gauge）** $\Theta \equiv \text{const}$ 严格不变。
   - 当地图随里程漂移或方法 M 持续施加修正角速率 $\omega_{\mathcal{G}} = \dot{\Theta} \neq 0$ 时，相对位姿会携带一阶规范变化率误差，在车速 $v$ 下向重力观测注入科里奥利/切向虚假加速度 $\delta y \sim 2\omega_{\mathcal{G}} \times v$（例如 $v=20\text{ m/s}$、$\omega_{\mathcal{G}}=0.1^\circ/\text{s}$ 时等效 $0.4^\circ$ 倾角观测偏差）。因此闭环增益**并非恒零**，必须用小增益条件或**已知控制量 $\delta_k$ 前馈剔除**才能严格消除内生环路。

3. **【机理混用 — T2】“违反观测-状态独立性”不能导出 2.1 Hz 共振，且 RKO 与 VAG 不是同一公式的两种极限。**
   - 核查源码与实测 `[已证实]`：
     - VAG 在 `Beltway1` `L050` 上的旋转更新谱峰为 **`2.10 Hz / 2.11 Hz`**（`spec2.py` 实测，轴 0/1 在 1.5–3 Hz 频带能量占比达 `56.3% / 66.5%`，而 `C0_base` 仅 `29.9% / 33.7%` 无该峰 `[已证实]`）。这是因为 VAG 用 5 帧后验位置一阶差分拟合加速度（`gmeas_replay.py` `[已证实]`），总延迟 $\tau_d \approx 2.4\text{–}2.5$ 帧 $\approx 0.24\text{ s}$，在 $f^* = \frac{1}{2\tau_d} \approx 2.08\text{ Hz}$ 处相位翻转 $180^\circ$ 引发**延迟微分反馈共振**。
     - RKO-LIO 的 **`91.5%` 吸收**（`experiments/rko-mechanism/REPORT.md` `[已证实]`）是体加速度 KF 以 `f_b - R^T g` 为观测构成**直流阻塞零点（$z=1$ 处灵敏度 $S(1)=0$）**的高通效应。
   - 二者同源于“用内生状态分离重力与运动加速度”，但动力学机制截然不同，应拆成命题 2A（直流阻塞/频域两难）与 2B（延迟微分极点失稳）。

4. **【物理模型缺失 — T1】把长程倾角漂移纯归结为“零均值随机游走”与实测数据不符！**
   - 我刚在开发集 `Beltway1`（`C0_base/rep1`）和 `ParkingGarage1` 上做了只读滞后标度检验 `[已证实]`：
     - `Beltway1`（1763.8 m，有效点均值 `N=6177`，`sigma_rot = 0.0017°`）在移动帧上的机体系俯仰单帧增量均值 **`+0.00325°/frame`（`+0.00282°/m`）**、标准差 `0.0150°/frame`；短滞后 `11.6 m → 108.4 m` 时 `rms_dtilt` 近乎线性增长（弹道特征），长滞后 `220 m → 449 m` 才过渡到 $\propto \sqrt{\Delta s}$ 平台（`0.046–0.049°/√m`）。
     - `ParkingGarage1` 的机体系俯仰增量均值同号同量级（`+0.00218°/frame`），但因螺旋坡道持续转弯使体坐标系偏置经 $R_z(\psi)$ 旋转抵消，终点倾角误差仅 `(0.10°, 0.21°)`！
     - 跨序列观察（`ASSESSMENT_20261204.md` 既有结果 `[已证实]`）：`Highway1`（12.05 km，Z 漂 `-1045 m`）与 `HighwayTunnel2`（19.46 km，Z 漂 `-2808 m`）之比 `2.69`，与距离平方比 $(19.46/12.05)^2 = 2.61$ 惊人吻合（纯随机游走高程应 $\propto s^{3/2}$，弹道系统偏置才 $\propto s^2$）。
   - **结论**：T1 必须同时建模 **扩散随机游走项（$\propto s$）+ 体坐标系几何偏置导致的弹道项（直道 $\propto s^2$，转弯抵消）**，且必须把 FAST-LIO2 `use-ikfom.hpp` 中 **`Q_g ≡ 0` `[已证实]`** 作为 $\sigma_g$ 坍缩至 `0.0113°`、`NEES_g` 飙升至 **`22,960`**（`Beltway1` 实测 `[已证实]`）的必要条件写进定理！

5. **【概念混淆 — T4】把已实测的 `0.30–0.40°` GT 俯仰外参残差当成“观测器的稳态倾角误差下界”是张冠李戴！**
   - `experiments/gt-pitch-offset/REPORT.md` 证实的是 **`refsys`（GT 真值系）相对 `Ouster/m300` 系**存在 `0.30–0.40°` 刚性俯仰外参残差 `[已证实]`，而 `m300 ↔ Ouster` 标定精度 `< 0.06°`。
   - 因此 `0.30–0.40°` 是**评测真值基准的外部偏差**，不是算法物理下界；真正决定算法自身稳态下界的是 **IMU ↔ LiDAR 外参残差 $\delta\theta_{IL}$ + 不可观加计零偏 $b_{a,\perp}^{\text{unobs}}$**（例如 Boreas `tunnel` 上观测到的 `0.75°` 静止重力夹角可能含 `T_applanix_lidar` 未标定倾角 `[待核实]`）。论文中必须把“算法稳态下界”与“GT 评测外参偏置”严格分开。

6. **【方法自相矛盾 — M】同时踩中“T1 共模陷阱”“无支点撕裂”“通用接口冲突”三个坑**（详见第三部分深度剖析与重构）。

---

## 二、补强后的 T-RO 级严谨定理体系（精确陈述、假设、证明思路与定量检验）

### P1. 问题形式化：局部地图规范场与可观性对偶

设惯性重力系 $\mathcal{W}$（$g^{\mathcal{W}} = [0,0,-g_0]^T$），机器人本体（IMU）系 $\mathcal{B}_k$，LIO 内部地图系 $\mathcal{M}$。沿轨迹弧长 $s_k = \sum_{j=1}^k \|p_j^{\mathcal{W}}-p_{j-1}^{\mathcal{W}}\|$，定义**局部地图规范变换（Local Map Gauge）**：
$$\mathcal{G}(s_k) \triangleq \hat{T}_k^{\mathcal{M}} (T_k^{\mathcal{W}})^{-1} \in SE(3), \qquad u_g^{\mathcal{M}}(s_k) \triangleq R_{\mathcal{G}}(s_k) e_z \in \mathbb{S}^2$$
其相对初始参考重力方向 $u_g^{\mathcal{M}}(0)$ 的水平倾角偏差记为 $\Theta(s_k) \in T_{e_z}\mathbb{S}^2 \cong \mathbb{R}^2$。

- **与经典 SLAM 规范自由度的对偶命题**：Joint SLAM 将地图点保留在状态与协方差中，错误线性化在不可观 4-DoF 规范子空间 $\mathcal{N}_4$ 注入虚假信息（FEJ/OC-EKF）；增量式 Scan-to-Map LIO 将地图边缘化并丢弃其协方差，等价于在包含 2-DoF 重力可观子空间 $\mathcal{O}_2$ 的全部 6-DoF 上施加零不确定度伪先验，引发 $\mathcal{O}_2$ 上的**可观性饥饿**与 $\Theta(s)$ 的空间漂移。

---

### 定理 T1（零不确定度地图棘轮、定量漂移标度律与 NEES 发散）

**假设条件**：
- **(A1) 零不确定度点面配准**：第 $k$ 帧有 $N_k$ 个有效点面匹配，点面残差 $r_i = h_i^T(\delta\theta_k - \Theta_{\text{map},k}) + \epsilon_i$（$h_i = [p_i]_\times R_k^T n_i$），其中 $\epsilon_i \stackrel{\text{i.i.d.}}{\sim} \mathcal{N}(0,\sigma_p^2)$，$\Theta_{\text{map},k}$ 为当前局部地图共模倾角（先验方差 $\Sigma_m = \sigma_m^2 I_2$）。记均方几何杠杆 $\bar{\ell}^2 = \frac{1}{2N_k}\sum_{i=1}^{N_k}\|h_{i,\perp}\|^2$，单帧内点间共模相关系数 $\rho_{\text{scan}} \triangleq \frac{\bar{\ell}^2 \sigma_{\text{cm,scan}}^2}{\sigma_p^2 + \bar{\ell}^2 \sigma_{\text{cm,scan}}^2}$，地图共模相关系数 $\rho_m \triangleq \frac{\bar{\ell}^2 \sigma_m^2}{\sigma_p^2 + \bar{\ell}^2 \sigma_m^2}$。滤波器错误假设 $\Sigma_r^{\text{alg}} = \sigma_p^2 I_{N_k}$。
- **(A2) 滑窗地图更新与体坐标系几何偏置**：局部地图有效感知跨度为 $L_{\text{map}}$，第 $k$ 帧前进弧长 $\Delta s_k = v_k / f_{\text{scan}}$，新体素入图接收率 $\eta_k \in [0,1]$（重访区 $\eta_k \to 0$，新路段 $\eta_k \in (0,1]$），单帧地图刷新权重 $\alpha_k = \eta_k \min(1, \Delta s_k / L_{\text{map}})$。相对当前局部地图的单帧配准倾角误差为 $e_{\text{reg},k} = R_z(\psi_k)\mu_{\text{eff}} + \varepsilon_k$，其中 $\mu_{\text{eff}} \in \mathbb{R}^2$ 为体坐标系常值几何偏置（如光束圆锥畸变/前向点云非对称），$\varepsilon_k$ 零均值、方差 $\sigma_{\text{reg}}^2 I_2$、空间相关长度 $\ell_c \ge \Delta s$，满足 $\sigma_{\text{reg}}^2 = \frac{\sigma_p^2}{N_k \bar{\ell}^2}\big(1 + (N_k-1)\rho_{\text{scan}}\big)$。
- **(A3) 零过程噪声地图重力模型**：滤波器估计 $g^{\mathcal{M}} \in \mathbb{S}^2$ 但设定 $Q_g \equiv 0$（如 FAST-LIO2 `use-ikfom.hpp` `[已证实]`），IMU 速度传播在每帧提供严格正定信息下界 $\mathcal{I}_{g,k} \succeq c_0 I_2 > 0$。

**定理陈述**：
1. **（信息高估与 IMU 压制）** 由 Woodbury 矩阵恒等式，真实单帧倾角 Fisher 信息满足 $\mathcal{I}_{\text{true}} = (\mathcal{I}_{\text{alg}}^{-1} + \Sigma_m)^{-1} \preceq \Sigma_m^{-1}$，而滤波器计得 $\mathcal{I}_{\text{alg}} \approx \frac{N_k \bar{\ell}^2}{\sigma_p^2} I_2$，信息高估倍数为：
   $$\gamma_k = \frac{\mathrm{tr}(\mathcal{I}_{\text{alg}})}{\mathrm{tr}(\mathcal{I}_{\text{true}})} \approx 1 + N_k \frac{\rho_m}{1 - \rho_m} = \mathcal{O}(N_k)$$
   姿态后验以权重 $1 - \mathcal{O}(1/N_k)$ 锁定到 $\Theta_{\text{map},k}$。
2. **（倾角漂移率的定量预测公式）** 在无回环的新路段上，地图规范演化 $\Theta_{k+1} = \Theta_k + \alpha_k\big(R_z(\psi_k)\mu_{\text{eff}} + \varepsilon_k\big)$ 导出总均方倾角漂移的**扩散-弹道交叉律**：
   $$\mathbb{E}\big[\|\Theta(s)\|^2\big] = \underbrace{D_\theta \cdot s}_{\text{扩散项 }\propto s} + \underbrace{\left\|\frac{\bar{\eta}}{L_{\text{map}}} \int_0^s R_z(\psi(u)) \mu_{\text{eff}} \, du\right\|^2}_{\text{弹道项（直道 }\propto s^2\text{，螺旋/转弯抵消）}}$$
   其中倾角随机游走扩散率（$\text{rad}^2/\text{m}$）为：
   $$D_\theta = \frac{\bar{\eta}^2 \max(\Delta s, \ell_c)}{L_{\text{map}}^2} \cdot \frac{\sigma_p^2}{N \bar{\ell}^2}\Big(1 + (N-1)\rho_{\text{scan}}\Big)$$
   相应地，直道上的高程漂移方差由随机游走给出 $\mathrm{RMS}_Z \propto s^{3/2}$，由弹道偏置给出 $|Z_{\text{err}}| \propto s^2$。
3. **（协方差坍缩与 NEES 幂律发散）** 在 (A3) 下，$P_{gg,k}^{-1} \succeq P_{gg,0}^{-1} + k c_0 I_2 \implies \sigma_g(k) = \mathcal{O}(k^{-1/2})$，卡尔曼增益 $K_{g,k} = \mathcal{O}(k^{-1}) \to 0$，在线 $g^{\mathcal{M}}$ 丧失跟踪后期地图倾斜的能力，导致：
   $$\mathrm{NEES}_g(k) \triangleq e_{g,k}^T P_{gg,k}^{-1} e_{g,k} = \begin{cases} \Omega(k^2), & \mu_{\text{eff}} = 0 \text{ 或高曲率转弯路径} \\ \Omega(k^3), & \text{直道且 } \mu_{\text{eff}} \neq 0 \end{cases}$$

**证明思路**：
- (1) 对 $\Sigma_r^{\text{true}} = \sigma_p^2 I + H_\perp \Sigma_m H_\perp^T$ 直接应用 Woodbury 恒等式即得。
- (2) 将滑窗地图状态写为一阶指数遗忘平均 $\Theta_{\text{map},k+1} = (1-\alpha_k)\Theta_{\text{map},k} + \alpha_k \hat{\Theta}_k$，代入 $\hat{\Theta}_k = \Theta_{\text{map},k} + e_{\text{reg},k}$ 消去 $(1-\alpha_k)$ 得到严格增量递推；对空间相关长度为 $\ell_c$ 的误差序列按相关块求和（每块含 $m = \max(1, \ell_c/\Delta s)$ 个高度相关增量，共 $s/\max(\Delta s,\ell_c)$ 个近似独立块）即得 $D_\theta$ 闭式；均值项对弧长积分即得弹道项。
- (3) 对 $Q_g=0$ 的信息滤波递推求逆得 $P_{gg,k} \preceq (k c_0)^{-1} I_2$；记在线估计 $\hat{g}_k$ 为历史真实地图倾角的加权平均（由于 $K_{g,k} \sim 1/k$，权重近似均匀 $1/k$），利用 Brown 运动/线性漂移与其时间均值之差的方差仍分别保持 $\Omega(s_k)$ 和 $\Omega(s_k^2)$，乘以 $P_{gg,k}^{-1} = \Omega(k)$ 即得 $\Omega(k^2)$ 与 $\Omega(k^3)$。

**开发集（`Beltway1`、`ParkingGarage1`）独立参数估计与检验方案（杜绝循环论证）**：
- **估计 $\rho_{\text{scan}}$ 与 $\sigma_{\text{reg}}$（零真值）**：对开发集单帧有效点集做 **Split-Subsampling 检验**——随机抽取不相交子集 $m \in \{50, 100, 200, 500, 1000, N/2\}$ 分别求解单步配准倾角，拟合线性模型 $\mathrm{Var}(\hat{\theta}^{(m)}) = \frac{a}{m} + b$，由斜率 $a = \sigma_p^2/\bar{\ell}^2$ 与截距 $b = \sigma_{\text{cm,scan}}^2$ 直接读出 $\rho_{\text{scan}} = b/(a+b)$ 与 $\sigma_{\text{reg}}^2 = a/N + b$ `[待核实]`。
- **估计 $L_{\text{map}}$、$\bar{\eta}$、$\ell_c$**：$L_{\text{map}}$ 取匹配地图点距其入图时刻的平均空间距离；$\bar{\eta}$ 直接取 FAST-LIO2 日志的 `add_point_size / feats_down_size`；$\ell_c$ 从开发集单帧配准残差或相邻帧增量自相关函数衰减长度估计（注意剔除 GT 差分导致的 lag-1/2 负相关 `[已证实]`）。
- **估计 $\mu_{\text{eff}}$**：由零里程计地面前后扇区对称性检验 `(α_f - α_b)/2`（`experiments/gt-pitch-offset/` 已实测 `-0.10° ~ -0.14°` `[已证实]`）与开发集短段直道相对俯仰独立标定。
- **可证伪预测**：用上述纯局部参数预测（不看长程轨迹）：(i) `Beltway1` 不同滞后 $\Delta s$ 的 `rms_dtilt(Δs)` 交叉曲线；(ii) 改变 `max_range` / `voxel_size` 时漂移率按 $L_{\text{map}}^{-1}$ 缩放；(iii) 冻结参数后预测未见测试集的漂移量级与 $\mathrm{NEES}_g$ 增长阶数。

---

### 定理 T2（内生重力伪观测的两类闭环失效定理）

统一刻画“利用 LIO 后验状态分离重力与运动加速度并直接反馈至当前帧姿态更新”的两种基本失败模式。

- **命题 2A（闭环体加速度估计的直流阻塞与频域水床定理 — RKO-LIO 机理）**
  - **假设**：运动加速度估计采用基于当前姿态的闭环一阶卡尔曼滤波 $\hat{a}_{b,k} = (1-K)\hat{a}_{b,k-1} + K(f_{b,k} - \hat{R}_k^T g^{\mathcal{W}})$（$K \in (0,1)$ 为稳态增益），重力残差 $r_k = (f_{b,k} - \hat{a}_{b,k}) - \hat{R}_k^T g^{\mathcal{W}}$。
  - **结论**：在小角线性化下，真实倾角误差投影 $u_{g,k} = [g^B]_\times \theta_k$ 与真实运动加速度 $a_{b,k}$ 共享完全相同的灵敏度传递函数：
    $$S(z) \triangleq \frac{R(z)}{U_g(z)} \equiv \frac{R(z)}{A_b(z)} = \frac{(1-K)(1-z^{-1})}{1-(1-K)z^{-1}}$$
    其直流增益严格为零（$S(1) = 0$），截止角频率 $\omega_c \approx \frac{K}{(1-K)T_s}$。因此对任意带宽目标：
    1. 对缓慢棘轮漂移（$\omega_{\text{drift}} \ll \omega_c$），残差吸收率 $\mathcal{A}(\omega) = 1 - |S(e^{j\omega T_s})| \ge 1 - \omega_{\text{drift}}/\omega_c \to 1$（实测 RKO 默认 `Beltway1` 中位 $K=0.694$ 吸收 `91.5%` `[已证实]`）；
    2. 若强行压低 $K$ 使 $\omega_c \ll \omega_{\text{drift}}$ 以消除吸收，则所有频率 $\omega_{\text{man}} > \omega_c$ 的持续机动加速度（如螺旋坡道向心加速度）以增益 $|S(e^{j\omega_{\text{man}}T_s})| \approx 1$ 无衰减穿透至姿态更新（实测 `ParkingGarage1` 配置 E 产生 `4.76°` 倾角尖峰、RPE 恶化 `+155%` `[已证实]`）。
  - **证明思路**：对递推方程做 $Z$ 变换立得 $S(z)$；由等效原理 $f_b = a_b - R^T g$，两路输入同端进入故 $S_{u_g}\equiv S_{a_b}$，带宽分离存在不可逾越的代数下界。

- **命题 2B（后验滑窗差分内生反馈的延迟共振失稳定理 — VAG 机理）**
  - **假设**：用 LIO 过去 $W$ 帧后验位姿一阶差分构造体速度 $\hat{v}_{b,k}$，经滑窗回归估计 $\hat{\dot{v}}_{b,k}$（总等效群延迟 $\tau_d \approx \frac{W}{2} T_s$），将 $g_{\text{meas},k} = f_{b,k} - (\hat{\dot{v}}_{b,k} + \omega_k\times\hat{v}_{b,k})$ 以有效增益 $K_\lambda$ 直接注入当前帧 IEKF 旋转更新。
  - **结论**：当前帧姿态扰动 $\delta\theta_k$ 经由机体系速度投影 $\delta v_b = -[v_b]_\times \delta\theta$ 与 IMU 速度传播耦合 $\delta\dot{v} = -[g]_\times \delta\theta$，经过纯延迟 $\tau_d$ 与滑窗数值微分 $D(z)$ 返回姿态残差，闭环特征方程为 $1 + K_\lambda G_{\text{kin}}(z) D(z) z^{-d} = 0$。在相位穿越频率：
    $$f^* \approx \frac{1}{2\tau_d}$$
    处负反馈翻转为正反馈。对 10 Hz、5 帧滑窗（$\tau_d \approx 0.24\text{ s}$），理论预言共振峰 **$f^* \approx 2.08\text{ Hz}$**（与 `Beltway1` `L050` 实测 `2.10–2.11 Hz` 高度吻合 `[已证实]`）。当点云几何退化（如隧道内 LiDAR 信息下降）使等效 $K_\lambda$ 相对上升时，低阻尼振荡放大并通过非正交点面雅可比向 yaw 泄漏，造成永久航向误差与 XY 恶化 `[机理推测，隧道 XY 退化现象已证实]`。
  - **证明思路**：线性化机体系速度差分与窗口最小二乘斜率算子，求得其幅频/相频响应，利用 Nyquist 判据确定相位穿越频率 $f^*$ 与临界增益 $K_{\text{crit}}$。

---

### 定理 T3（零阶规范不变观测器、一阶速率灵敏度界与精确可观性）

**观测构造（沿用 Forster 2017 / Nemiroff 2023 双区间预积分速度消元，明确标注先例）**：
对三帧时刻 $t_0 < t_1 < t_2$（$T_w = \Delta t_1 + \Delta t_2$），仅用 LIO 体系相对位姿 $T_{10} = (\hat{T}_1^{\mathcal{M}})^{-1}\hat{T}_0^{\mathcal{M}}$、$T_{12} = (\hat{T}_1^{\mathcal{M}})^{-1}\hat{T}_2^{\mathcal{M}}$ 与 IMU 预积分，在 $t_1$ 机体系内严格消去速度 $v_0, v_1$：
$$y_k \triangleq \frac{2}{T_w}\left[\frac{p_{12}^{B_1}}{\Delta t_2} + \frac{p_{10}^{B_1}}{\Delta t_1} - \left(R_{10}\Delta v_{01} + \frac{\Delta p_{12}}{\Delta t_2} - \frac{R_{10}\Delta p_{01}}{\Delta t_1}\right)\right] = g^{B_1} + J_{b,k} b_a + \epsilon_{\text{obs},k}$$
其协方差 $\Sigma_{y,k}$ 由 IMU 噪声参数 $(\sigma_a, \sigma_\omega)$ 及 LIO 短窗相对位姿方差解析传播得到。

**假设**：(B1) IMU 与 LiDAR 外参存在未知小常值倾角残差 $\delta\theta_{IL}$；(B2) 窗口内真实规范演化角速率 $\|\omega_{\mathcal{G}}\| T_w \ll 1$。

**定理陈述**：
1. **（零阶精确规范不变性）** 对任意常值规范变换 $\mathcal{G} \in SE(3)$（$\hat{T}_i^{\mathcal{M}} \mapsto \mathcal{G}\hat{T}_i^{\mathcal{M}}$），观测值 $y_k$ 严格不变，与累计地图倾角 $\Theta(t)$ 完全无关。
2. **（时变规范一阶灵敏度界与前馈解耦）** 当窗口内地图规范以角速率 $\omega_{\mathcal{G}} = \omega_{\text{drift}} + \omega_{\text{ctrl}}$ 变化时，观测误差满足：
   $$\|\delta y_k^{\mathcal{G}}\| \le 2\|v\|\|\omega_{\mathcal{G}}\| + \frac{T_w}{2}\|a\|\|\omega_{\mathcal{G}}\| + \mathcal{O}(\|\omega_{\mathcal{G}}\|^2 T_w^2)$$
   且由外部控制器主动施加的已知修正角速率 $\omega_{\text{ctrl}}$ 可在相对位姿 $T_{10}, T_{12}$ 中**精确前馈扣除**，从而将控制器引起的内生观测耦合降至高阶残差 $\mathcal{O}(\|\omega_{\text{ctrl}}\|^2 T_w^2)$。
3. **（等效机体系偏置 $b_{\text{eff},\perp}$ 的精确可观性 — 修正 $\sin^2\Delta\psi$）** 定义合成机体系偏置 $b_{\text{eff}} \triangleq b_a - [g^B]_\times \delta\theta_{IL}$。在短程平地转弯段（$\|\Delta\Theta_{0k}\| \ll \sigma_y / g_0$，$R_{0k} \approx R_z(\psi_k)$），经 $M$ 个窗口边缘化初始重力 $g^{B_0}$ 后，$b_{\text{eff},\perp} \in \mathbb{R}^2$ 的 Fisher 信息矩阵为：
   $$\mathcal{I}(b_{\text{eff},\perp}) = \frac{1}{M\sigma_y^2}\sum_{1 \le i < j \le M} 4\sin^2\!\left(\frac{\psi_j - \psi_i}{2}\right) I_2$$
   - **推论**：(i) 纯直道（$\psi_j \equiv \psi_i$）时 $\mathcal{I}=0$，水平零偏与倾角不可分；(ii) 转弯 $\Delta\psi = \pi$ 时信息达到峰值（纠正了原草案 $\sin^2\Delta\psi$ 在 $\pi$ 处归零的错误）；(iii) 平地转弯虽不能拆分 $b_{a,\perp}$ 与 $\delta\theta_{IL}$，但无偏重力调平**仅需辨识两者的合成量 $b_{\text{eff},\perp}$**，恰好一举吸收外参倾角残差！

**证明思路**：
- (1) 代入 $T_{10} = (\mathcal{G}T_1)^{-1}(\mathcal{G}T_0) = T_1^{-1}T_0$ 直接得证。
- (2) 令 $\hat{T}_i = \mathrm{Exp}(\omega_{\mathcal{G}}(t_i-t_1)) T_i$ 做一阶 Taylor 展开，旋转差与位置差的一阶交叉项恰为 $2\omega_{\mathcal{G}} \times v$（科里奥利项）与 $\frac{T_w}{2}\omega_{\mathcal{G}} \times a$。
- (3) 将 $R_{0k} y_k = g^{B_0} + R_{0k} b_{\text{eff}} + \tilde{\epsilon}_k$ 写成线性最小二乘，对 $g^{B_0}$ 取 Schur 补得 $\sum_k (R_{0k} - \bar{R})^T (R_{0k} - \bar{R})$，展开二重和并利用 $\|R_z(\psi_j) - R_z(\psi_i)\|_2^2 = 2(1-\cos(\psi_j-\psi_i)) = 4\sin^2((\psi_j-\psi_i)/2)$ 即证。

---

## 三、方法 M 的审视与彻底重构：真正无手调参数、通用两钩子的 MAP 入图融合

### 3.1 为什么原草案的 M 并非“无手调参数”，且破坏通用性？

原草案写 $\min_\delta \|\delta - \hat{\theta}_{\text{err}}\|^2_{P^{-1}} + \|r_{\text{overlap}}(\delta)\|^2_{\Sigma_{\text{reg}}^{-1}}$，存在三大硬伤：
1. **重犯 T1 的共模陷阱（隐藏调参）**：若 $\Sigma_{\text{reg}} = \sigma_p^2 I$（i.i.d.），$N \sim 5000$ 个重叠点会让 $J^T \Sigma_{\text{reg}}^{-1} J$ 比 $P^{-1}$ 大 $10^3\text{–}10^4$ 倍，导致 $\delta^* \approx 0$ 完全拉不动地图；若人为给 $\Sigma_{\text{reg}}$ 乘缩放因子 $c$，那 $c$ 就是换壳的 PI 增益！
2. **低重叠时缺乏连续性保护 + 缺失旋转支点**：低重叠时 $\delta^* \to \hat{\theta}_{\text{err}}$（例如单帧突转 $1.5^\circ$），在 50 m 处制造 1.3 m 地图断层；且未指明必须以当前雷达位置 $\hat{p}_k$ 为旋转支点。
3. **破坏黑盒通用接口**：FAST-LIO2（点到面法向）、DLIO（GICP 协方差）、RKO-LIO（点到点/体素）、KISS-ICP（无面法向）内部残差结构迥异，强行提取 $J, \Sigma_{\text{reg}}$ 就无法只用“读位姿 + 入图位姿”两个通用钩子。
4. **忽略增量地图的体素不覆盖特性**：核查源码 `[已证实]`——FAST-LIO2 `map_incremental()` (`laserMapping.cpp:429`) 与 RKO-LIO `VoxelHashMap` 均优先保留旧体素内的既有近中心点，只有**新探索区域（frontier）**才会接纳新点。真正需要保护的是 **新旧地图交界处的曲率连续性（无双层地面/无弓高失真）**。

### 3.2 更干净、无手调参数且 100% 通用的重构：重力一致地图系下的 MAP 入图估计

完全赞成你的判断——将其改写为**“以传感器固有几何失真预算为共模先验的 MAP 入图估计”**，不仅更干净，而且所有参数均为物理观测量：

1. **外挂规范不变观测器（T3）**：
   - 状态：$x_k = (\Theta_k \in \mathbb{R}^2, \; b_{\text{eff},\perp,k} \in \mathbb{R}^2)$。
   - **空间域过程噪声**：$Q_{\Theta,k} = D_\theta \Delta s_k I_2$（按行驶里程 $\Delta s_k$ 而非时间演进，静止时 $Q_{\Theta,k} = 0$，自然杜绝静止漂移），其中 $D_\theta$ 由 T1 在开发集标定或保守上界给出；$Q_{b,k} = \sigma_{b_a}^2 \Delta t_k I_2$（IMU 随机游走规格）。
   - 输出：当前地图倾角误差后验分布 $\theta_{\text{err},k} \sim \mathcal{N}(\hat{\theta}_{\text{err},k}, P_{\theta,k})$。

2. **通用共模几何一致性先验 $\Sigma_{\text{geo},k}$（无需提取 $J$！）**：
   - 对任意 LIO，新帧点云绕当前雷达位置 $\hat{p}_k$ 施加零偏航微旋转 $\delta_k \in \mathbb{R}^2$ 后写入地图：
     $$p_i^{\text{ins}} = \hat{p}_k + \mathrm{Exp}([\delta_k; 0]_\times)\big(\hat{R}_k p_i^{B_k}\big)$$
   - 从本帧点云直接计算水平有效感知半径 $R_{\text{eff},k} = \sqrt{\frac{1}{N}\sum \|p_{i,\perp}\|^2}$ 与帧间位移 $\Delta s_k = \|\hat{p}_k - \hat{p}_{k-1}\|$（若 LIO 暴露新体素接纳率 $\eta_k \in [0,1]$ 则直接读取，否则取 $\eta_k \equiv 1$）。
   - **物理导出先验方差**：要求单步旋转在感知半径 $R_{\text{eff},k}$ 内引入的局部地图共模几何偏移被限制在单帧 LiDAR 固有平面噪声标准差 $\sigma_{\text{lidar}}$（传感器物理参数，如 FAST-LIO2 既有的 $\sqrt{0.001} \approx 0.032\text{ m}$）量级，且按步长占比 $\Delta s_k / R_{\text{eff},k}$ 与新点比例 $\eta_k$ 线性缩放：
     $$\Sigma_{\text{geo},k} \triangleq \eta_k \cdot \frac{\Delta s_k}{R_{\text{eff},k}} \cdot \left(\frac{\sigma_{\text{lidar}}}{R_{\text{eff},k}}\right)^2 I_2$$
   - **MAP 融合闭式解**：
     $$\delta_k^{\text{MAP}} = \arg\min_{\delta \in \mathbb{R}^2}\; (\delta - \hat{\theta}_{\text{err},k})^T P_{\theta,k}^{-1} (\delta - \hat{\theta}_{\text{err},k}) + \delta^T \Sigma_{\text{geo},k}^{-1} \delta = \Sigma_{\text{geo},k}\big(P_{\theta,k} + \Sigma_{\text{geo},k}\big)^{-1} \hat{\theta}_{\text{err},k}$$
   - **（自动性质与真实量级核验 `[估算/待实测]`）**：
     - 静止时 $\Delta s_k = 0 \implies \delta_k^{\text{MAP}} = 0$；重访旧区 $\eta_k \to 0 \implies \delta_k^{\text{MAP}} \to 0$；观测不确定（如急机动/刚起步）$P_{\theta,k}$ 大 $\implies$ 增益自动缩小；
     - 代入 `Beltway1` 典型数（$\sigma_{\text{lidar}} = 0.03\text{ m}$，$R_{\text{eff}} = 30\text{ m}$，$\Delta s = 1\text{ m}$，$\sqrt{P_\theta} \approx 0.10^\circ$）：单步融合权重 $K_k \approx 0.011$，在 30 m 处边界抬升仅 **`~5.7 mm`**（远低于 3 cm 雷达噪声），而地图倾角空间衰减长度约 `150–200 m`！
     - 为防止极端大初始误差（如 $5^\circ$）在线性高斯下突破单帧曲率连续性，将几何先验设为**等价的 Huber/球面信赖域**：单帧曲率界 $\kappa_{\max,k} = \frac{8\sigma_{\text{lidar}}}{R_{\text{eff},k}^2}$（确保半半径处弓高失真严格 $\le \sigma_{\text{lidar}}$；在 $R_{\text{eff}}=30\text{ m}$ 时为 `1.5°/100 m`，比最极端高速漂移率大 5–10×，且由 $\sigma_{\text{lidar}}$ 与 $R_{\text{eff},k}$ 零调参导出）。

3. **跨 4 种 LIO 的统一极简两钩子接口**：
   - **钩子 1（读）**：每帧配准结束后读取 $(\hat{T}_k, \text{scan}_k)$（可选读 $\eta_k$）及原始 IMU 队列；
   - **钩子 2（写）**：入图时用 $T_k^{\text{ins}} = (\mathrm{Exp}([\delta_k^{\text{MAP}};0]_\times)\hat{R}_k, \hat{p}_k)$ 替代 $\hat{T}_k$：
     - FAST-LIO2：`map_incremental()` 中 `pointBodyToWorld` 使用 $R_k^{\text{ins}}$；
     - RKO-LIO / KISS-ICP：`map.update(map_input, T_k_ins)`（`lio.cpp:503` 单行 `[已证实]`）；
     - DLIO：局部子图关键帧入图姿态使用 $T_k^{\text{ins}}$；
     - LIO-SAM：局部子图拼接关键帧姿态使用 $T_k^{\text{ins}}$（或与因子图低频先验形成对照）。

---

### 定理 T4（空间域闭环稳定、稳态误差下界与地图失真界）

**假设**：(C1) 下游 LIO 局部地图以跟随系数 $\beta_k = \eta_k \Delta s_k / L_{\text{map}} \in [0, 1]$ 吸收新写入点的倾角修正；(C2) 外挂观测器采用 T3 规范不变观测并做已知修正 $\delta_k^{\text{MAP}}$ 前馈剔除（或满足下述小增益条件）。

**定理陈述**：
1. **（空间域输入-状态稳定性 ISS 与小增益条件）** 局部地图规范误差演化为：
   $$\Theta_{k+1} = \big(I - \beta_k K_k\big)\Theta_k - \beta_k K_k e_{\Theta,k} + w_{\text{ratchet},k}$$
   - 若实施前馈剔除已知 $\delta_k^{\text{MAP}}$，观测器误差 $e_{\Theta,k}$ 与控制量解耦（级联系统），只要探索路段满足 $\beta_k K_k \ge \underline{\lambda}\Delta s_k > 0$，闭环沿里程 $s$ 严格指数 ISS，收敛特征长度 $L_{\text{conv}} = 1/\underline{\lambda}$。
   - 即使不实施前馈，由 T3 的一阶速率界导出闭环小增益稳定充分条件：
     $$\frac{2 v^2}{g_0 L_{\text{map}}} K_k < 1$$
     （代入高速 $v=30\text{ m/s}$、$L_{\text{map}}=30\text{ m}$、$K_k \approx 0.011$，左边 $= 0.067 \ll 1$，稳定裕度超过 15 倍！）。
2. **（稳态倾角误差界）** 在充分转弯激励（T3 使 $b_{\text{eff},\perp}$ 可观）与恒速巡航条件下：
   $$\limsup_{s\to\infty}\mathbb{E}\big[\|\Theta(s)\|^2\big] \le \frac{\|b_{\text{eff},\perp}^{\text{unobs}}\|^2}{g_0^2} + \frac{\|\mu_{\text{eff}}\|^2}{\underline{\lambda}^2 L_{\text{map}}^2} + \frac{D_\theta}{2\underline{\lambda}} + \mathcal{O}(\mathrm{tr}(P_\theta))$$
   明确区分：第一项是**物理算法下界**（由不可观加计零偏与 IMU↔LiDAR 外参残差 $\delta\theta_{IL}$ 决定）；实际评测中若真值系存在外部俯仰外参残差 $\delta\theta_{\text{GT-L}}$（如 Odyssey `refsys↔Ouster` 已证实的 `0.30–0.40°`），则会在 `tilt_abs` 中表现为独立加性常值偏置，但**在 `tilt_drift`（相对首帧/重标定系）中被严格消除**。
3. **（地图几何失真与 100 m RPE 上界）** 任意步入图导致的感知半径 $R_{\text{eff},k}$ 内地图弓高失真严格受控于：
   $$\Delta h_{\text{map}}(k) \le \frac{1}{8}\frac{\|\delta_k^{\text{MAP}}\|}{\Delta s_k} R_{\text{eff},k}^2 \le \sigma_{\text{lidar}}$$
   从而局部 100 m 段内由地图弯曲引入的额外相对高程误差满足 $\Delta\mathrm{RPE}_{100\text{m}}(k) \le \frac{1}{2}\kappa_k (100\text{ m})^2$，且进入稳态（$\Theta \to 0, \kappa_k \to 0$）后附加 RPE 趋近于 0。

---

## 四、T-RO 论文贡献清单与可证伪实验设计

### 4.1 论文核心贡献清单（4 条，直击 T-RO 评审标准）

1. **问题形式化与机理定理（P1 + T1）**：揭示增量式 Scan-to-Map LIO 的长距离高程崩溃源于与 FEJ/OC-EKF 对偶的**可观性饥饿与空间地图棘轮**；建立耦合单帧共模信息高估、滑窗扩散-弹道双标度漂移与 $Q_g=0$ 协方差坍缩的定量理论，给出倾角漂移率闭式公式与 $\mathrm{NEES}_g \propto k^2 \sim k^3$ 发散预言。
2. **内生重力约束统一失效理论（T2）**：证明凡在前端闭环内利用 LIO 自身后验状态解耦运动加速度与重力的方案均受困于两类基本控制论失效——闭环加速度滤波的**直流阻塞/频域水床权衡**（解释 RKO-LIO 91.5% 吸收与坡道尖峰）与后验滑窗微分的**延迟相位穿越共振**（定量预言 VAG 2.1 Hz 峰与隧道航向泄漏）。
3. **规范不变外部观测与零调参 MAP 入图解耦架构（T3 + M + T4）**：建立面向时变规范场的速度消元观测器灵敏度界与 $4\sin^2(\Delta\psi/2)$ 等效偏置可观定理；提出“前端跟踪与入图位姿解耦”的通用范式，以传感器物理失真预算导出共模几何先验实现无手调增益 MAP 入图融合，并给出空间域 ISS 收敛、稳态误差与地图失真解析界。
4. **跨架构、跨数据集、严格冻结分割的综合实证**：以统一两钩子接口接入 4 类主流 LIO/LO 架构，在 Odyssey（开发/测试严格冻结分割）、Boreas-RT（含 57 km `freeway`）及 Newer College 上，同时验证理论的每一条可证伪预测，并实现 1–2 个数量级高程漂移削减与零局部 RPE/XY 代价。

### 4.2 理论预测 → 可证伪实验对照表（严格遵循 ADR-0001：开发集先行）

| 定理 / 预测 | 可证伪实验设计（**仅在开发集 `Beltway1` + `ParkingGarage1` 执行**） | 证伪判据（什么结果会推翻该理论？） |
|---|---|---|
| **T1a**：单帧点间共模方差下界 $b>0$、信息高估 $\propto N$ | **Split-Subsampling 检验**：将单帧有效点随机拆分为 $m\in\{50\dots N/2\}$ 子集配准，拟合 $\mathrm{Var}(\hat{\theta}^{(m)}) = a/m + b$。 | 若 $b \approx 0$ 且方差严格按 $1/m$ 趋零，则共模相关假设被证伪。 |
| **T1b**：扩散-弹道双标度律与 $L_{\text{map}}^{-1}$ 缩放 | 在开发集用局部标定参数预测 `rms_dtilt(Δs)` 曲线；消融 `max_range` / `voxel_size` 改变 $L_{\text{map}}$，检验漂移率是否按 $1/L_{\text{map}}$ 变化；对比 `Beltway1`（直道弹道）vs `ParkingGarage1`（螺旋抵消）。 | 若缩小 $L_{\text{map}}$ 漂移率不增、或预测曲线偏离实测超一个数量级，则 T1 标度律被证伪。 |
| **T1c**：$Q_g=0 \implies \sigma_g \propto k^{-1/2}, \mathrm{NEES}_g \propto k^2\sim k^3$ | 记录 `C0_base` 的 $\sigma_g(k)$ 与 $\mathrm{NEES}_g(k)$ 双对数斜率（`Beltway1` 已实测 `NEES_g = 2 → 22960` `[已证实]`）；附加“给 $g^{\mathcal{M}}$ 加 $Q_g>0$”对照检验 NEES 恢复但地图仍歪。 | 若 $\sigma_g$ 不按 $k^{-1/2}$ 坍缩，或加 $Q_g>0$ 就能让地图不漂，则 T1c 被证伪。 |
| **T2A**：RKO 灵敏度 $|S(e^{j\omega T_s})|$ 频域水床 | 将已有 `max_expected_jerk` 扫描结果（`Beltway1` + `ParkingGarage1` `[已证实]`）与解析公式 $1 - |S(e^{j\omega T_s})|$ 做定量曲线拟合。 | 若存在某个 `jerk` 使吸收率 $<20\%$ 且 `ParkingGarage1` 坡道无尖峰，则水床定理被证伪。 |
| **T2B**：VAG 延迟共振峰 $f^*(W) \approx \frac{1}{2\tau_d(W)}$ | 在 `Beltway1` 改变 VAG 滑窗帧数 $W \in \{3, 5, 7, 9\}$，测量旋转更新功率谱峰值频率是否按理论从 $\sim 3.3\text{ Hz} \to 2.1\text{ Hz} \to 1.5\text{ Hz} \to 1.1\text{ Hz}$ 严格迁移。 | 若改变 $W$ 而 2.1 Hz 峰不动（说明是车身悬挂固有频率而非控制延迟！），则 T2B 被直接证伪！**（极高价值防坑检验！）** |
| **T3**：零阶不变性 + $4\sin^2(\Delta\psi/2)$ 可观性 + 前馈解耦 | (1) 对输入轨迹施加 $10^\circ$ 常值旋转，验观测残差严格为 0；(2) 注入人工常值 $b_{a,\perp}=\pm 0.1\text{ m/s}^2$，按航向变化量 $\Delta\psi$ 分组，验证 $b_{\text{eff}}$ 估计方差按 $[4\sin^2(\Delta\psi/2)]^{-1}$ 收缩；(3) 高速大修正下对比有/无已知 $\delta_k$ 前馈的观测误差。 | 若 $\Delta\psi \approx 180^\circ$ 可观性反而变差，或注入 $b_a$ 后转弯段残差不收敛，则 T3 被证伪。 |
| **T4 & M**：空间弧长收敛、重访保护与零 RPE 代价 | (1) **倾角阶跃测试**：在 `Beltway1` 起步注入 $2^\circ$ 俯仰阶跃，验证误差在停车段平台不动、行驶段按特征长度 $L_{\text{conv}}$ 指数收敛；(2) **地图失真量化**：统计入图后点到既有地图最近面距离分布，核验增幅 $\le \sigma_{\text{lidar}}$；(3) 核验 `100 m RPE` 与基线偏差在 `±5%` 内。 | 若停车段地图仍漂、重访区出现双层地面、或稳态 `100 m RPE` 仍显著劣于基线，则 M/T4 被证伪。 |

### 4.3 冻结评测实验矩阵（严格遵循 ADR-0001 / ADR-0002）

1. **4 类被挂载的通用架构（同一份外挂模块、冻结零手调物理参数）**：
   - **FAST-LIO2**（紧耦合 IEKF + ikd-Tree 点到面）
   - **RKO-LIO**（无滤波器迭代 WLS + VoxelHashMap + IMU 去畸变）
   - **DLIO**（直接 GICP + 几何观测器 + 子图关键帧）
   - **KISS-ICP**（纯雷达点到点 ICP + VoxelHashMap，外挂本 IMU 观测器——展示本方法甚至能让纯激光里程计在不改前端的条件下获得重力一致高程！）
   - *对照基线*：各架构原版、VAG（`λ=0.5`）、RKO-LIO（默认 + `initialization_phase=true`）、arXiv `2609.13675` 重力方向因子、**LIO-SAM**（因子图关回环 + 开启 `imuRPYWeight`）、以及一个地面平面约束对照（如坡道防压平剖面对比）。
2. **三数据集冻结协议**：
   - **Odyssey**：开发集（`Beltway1`, `ParkingGarage1`）仅做参数估计与 T1–T4 机理验证；冻结全部代码后一次性评测 6 条测试集（`Suburb1`, `CountryRoad1`, `ForestRoad1`, `InnerCity1`, `Highway1` 12 km, `HighwayTunnel2` 19.5 km）。
   - **Boreas-RT**（跨传感器跨城市零调参冻结测试）：`tunnel`（2 km）、`skyway`（高架桥验证坡道不压平）、`freeway`（57 km 极限长距离验证）。
   - **Newer College**（手持非车载）：验证无伤害（do-no-harm）。
3. **统一诚实指标口径**：全部报告 `4-DoF Z RMSE`、终点 Z 误差、`4-DoF XY RMSE`、`SE(3) ATE`、首帧对齐 `APE`（分解 XY/Z）、`100 m RPE`、`KITTI %`、配对的 `tilt_abs` 与 `tilt_drift`（剥离 GT 外参偏置影响）、地图局部几何一致性（点面残差分布），在线 ROS 算法每组 3 次报均值 ± 标准差，确定性离线算法注明 `deterministic`。

---

### 总结建议：下一步最小风险验证顺序（供你拍板）

在进入代码实现前，建议按“最能证伪核心理论的检验最先跑”的原则推进（均在开发集）：
1. **最高优先防坑检验（T2B 证伪）**：在 `Beltway1` 上扫 VAG 滑窗长度 $W \in \{3, 5, 7, 9\}$ 核验 2.1 Hz 峰是否严格按 $1/(2\tau_d)$ 移动（排除车身固有频率假象）。
2. **T1 参数零真值标定**：在 `Beltway1` 单帧点云上跑 Split-Subsampling 检验测出 $\rho_{\text{scan}}$，检验定量漂移率公式。
3. **T3 + M 离线原型验证**：先在开发集已有 `states.csv` + 原始 IMU 上验证 T3 观测器（含 $b_{\text{eff},\perp}$ 转弯辨识与已知 $\delta_k$ 前馈），确认无漂移、低方差后再接入 FAST-LIO2 与 RKO-LIO 的单行入图钩子做 $2^\circ$ 阶跃响应与 `100 m RPE` 实测。
