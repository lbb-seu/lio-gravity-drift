**审核意见（Carbon）**：同意第 1、2、5、6、7 条（锁定前据 [T0_REPORT.md](file:///tmp/claude-0/s/470843203043/scratchpad/e45/ctx15/T0_REPORT.md) 原则化删除 $\Gamma_k$，G2/NEES 转为只报告，保留全部止漂与局部精度门不放宽）。
**修正 ①（第 3 条 $\sigma_{\phi,\text{gate}}$）**：$t<t_{\text{init}}$ 因 $h_{x,L}B=0$ 且 `acc_cov` 等效倾角谱弱于重力 $120\times$，去 $\Gamma_k$ **不会**压塌 $P_{\phi_W}$，仅 $P_{b_g,xy}$ 偏乐观。
**推荐判据（第 3 条）**：修正 [carbon_econv.md](file:///tmp/claude-0/s/470843203043/scratchpad/e45/ctx15/carbon_econv.md) §3 后 $\sigma_{b_g,\text{gate}}$ 收紧为 **$6.0\text{ °/h}$**；在线保留纯自报 $P$ 门（Riccati 单调性已内含零环境常数陀螺 CRLB $2.25/6.26\text{ s}$，长 CRLB 隐含 $\sigma_\beta$ 不取），G0 硬门取 $t_{\text{init}}\le 10\text{ s}$ 与 $\Delta s\le 40\text{ m}$，真值误差比只审计。
**异议 ②（第 4 条保守 $\Gamma$ 组）**：不设 C++“PG1 保守 $\Gamma$”附加组——主配置 $\Gamma_k\equiv 1$ 过门已直接证明止漂不依赖 $\Gamma$；保留 $\Gamma$ 代码违背原则化删除，且 PG1 的 $\Gamma_k\approx 740\text{–}1280$ 会将 $t_{\text{init}}$ 推迟至 $>30\text{ s}$（$\Delta s>100\text{ m}$）击穿单代地图条件。

---

# IE-v2 设计终稿：FAST-LIO2 内生地图倾角通用止漂重设计

## 1. 基础与保留项

IE-v2 基于 `ie3-simple` 分支提交 `91266e5` 设计，主线聚焦**通用止漂**（倾角误差有界、无内生不稳定、不损局部精度、与 IMU 等级无关、零环境特定参数），**不追求协方差一致（$\text{NEES}\approx 1$）**。[ie3s_verdict_summary.md](file:///tmp/claude-0/s/470843203043/scratchpad/e45/ctx15/ie3s_verdict_summary.md) 中 IE3S 的判定结果（总判定 FAIL：`G1_tilt`、`G2_NEES`、`G4_RPE_t5` 未通过）保持不变，严禁回溯改判。

- **锁定前修订时间线**：前置只读复测 **T0**（[T0_REPORT.md](file:///tmp/claude-0/s/470843203043/scratchpad/e45/ctx15/T0_REPORT.md)）在**进入编码与预锁之前**执行，实测 PG1 与 Beltway1 的单位点共模参数比值 $c_{\text{PG1}}/c_{\text{BW1}}=3.53\text{–}4.16\times > 3\times$，触发原稿 [IE_V2_FINAL.md](file:///tmp/claude-0/s/470843203043/scratchpad/e45/ctx15/IE_V2_FINAL.md) 预承诺硬停止，证伪常参 $\Gamma_k$ 普适性。本次修订完全发生在**锁定与写码之前**（未见任何 IE-v2 运行结果），原则化删除 $\Gamma_k$ 并保持全部止漂与局部精度门限不放宽，绝不属于事后调参或放宽。

沿用 `91266e5`（[PRELOCK_IE3S.md](file:///tmp/claude-0/s/470843203043/scratchpad/e45/ctx15/PRELOCK_IE3S.md)）已验证保留项：
1. **23 维定维流形与联合更新**：状态维持 $x=(p_W,R_W,R_{LI},t_{LI},v_W,b_g,b_a,\Theta)$（不扩维），固定 $g_W=[0,0,-g]^\top$，点面与重力在同一 IESKF 内迭代更新；`ie/enable=false` 与 `main` 逐位一致。
2. **B2 重力匹配核与 IMU 连续谱**：保留 $W=7,\sigma_{\text{vsm}}=0.3182^\circ$（单帧 $\sqrt{R_{g,xy}}=0.842^\circ$）、区间 $[t_{\text{prev\_end}},t_{\text{end}}]$ 无缝积分、`dR_head_half/dR_tail_half` 中点步进、左乘 `dR_fwd` 前传及连续门控；保留 `predict_ie` 的 `0.5` 修复与 `Q_ikfom=Q_c/dt` 规格噪声（M/E 场景 $Q_{\text{gyr}}=1.904\times 10^{-9}/5.289\times 10^{-9}\text{ rad}^2/\text{s}$，$Q_{b_g}=1.40\times 10^{-12}/1.45\times 10^{-12}\text{ rad}^2/\text{s}^3$，E 场景 $Q_{b_a}=2.887\times 10^{-6}\text{ m}^2/\text{s}^5$，`acc_cov=0.25`）。
3. **零特例初值纪律**：保留 $t=0$ 以 $-\bar f_0$ 定 $R_0$、共模先验 $P_0$、废弃起步参数 `ROS_FATAL` 启动拦截及离线闭环流控等价性门。

---

## 2. 核心改动与噪声边界

### 2.1 起步可观性门控初始化

- **原理与判据论证**：首帧地图即首帧点云，初始倾角误差与 $\Theta_0$ 严格共模（$h_{x,L}B=0$）。在单代局部地图尺度（$\Delta s\le L_{\text{map}}=40\text{ m}$）内不存在多代建图棘轮，$t<t_{\text{init}}$ 令 $Q_\Theta=0$ 可阻断动态起步时 $\Theta$ 随机游走掩蔽 $b_{g,xy}$ 可观性（[ie3sd_REPORT.md](file:///tmp/claude-0/s/470843203043/scratchpad/e45/ctx15/ie3sd_REPORT.md)）。全程运行同一 IESKF（无冻结、无时间门、无静动态分支），达标时刻 $t_{\text{init}}$ 一次性将缓存点云旋入重力系 $\mathcal{W}$ 重建 `ikd-tree`，此前不输出位姿。
  - *去 $\Gamma_k$ 后的可观性与推荐判据*：① $h_{x,L}B=0$ 阻断了点面残差对共模倾角的信息注入，且 `acc_cov=0.25` 使运动学钳制等效倾角谱 $Q_v/g^2=8.53\text{ deg}^2\cdot\text{s}$ 弱于重力谱 $R_{g,c}=0.0709\text{ deg}^2\cdot\text{s}$ 达 $120\times$，故 **$P_{\phi_W}$ 不受 $\Gamma_k\equiv 1$ 压塌**（$1.3\text{–}1.9\text{ s}$ 正常达标）；② **推荐在线维持纯自报 $P$ 门控，离线以 G0 施加 $t_{\text{init}}\le 10\text{ s}$、$\Delta s\le 40\text{ m}$ 硬门并审计真值误差比**。理由：零环境常数的陀螺白噪下界 $T_{\text{CRLB}}=Q_{\text{gyr}}/\sigma_{b_g,\text{gate}}^2$（M $2.25\text{ s}$、E $6.26\text{ s}$）因 $\sigma_p^2>0$ 的 Riccati 单调性 $P_{b_g,xy}(t)>(\mathcal{I}_{b_g}^{\text{CRLB}}(t))^{-1}$ 已被自报 $P$ 严格包络（实测达标需 M $5.0\text{–}5.2\text{ s}$、E $7.8\text{–}8.5\text{ s}$，跨过 $1.2\text{–}2.5\tau_{\text{int}}$），另加时间门既冗余又引入新机制；若用含 $\sigma_\beta^2\tau_{\text{int}}$ 的长 CRLB（$15\text{–}26\text{ s}$）则违背零环境常数并击穿 $\Delta s\le 40\text{ m}$。同时收敛后的 $P_{b_g}(t_{\text{init}})$ 可阻断重力动态残差引发 $b_{g,xy}$ 过拟合摆动（[ie3sd_REPORT.md](file:///tmp/claude-0/s/470843203043/scratchpad/e45/ctx15/ie3sd_REPORT.md)），残余静差由 $k_\phi,Q_{b_g}$ 平滑吸收。
- **公式**：
  - 初值与就绪门控：$P_0=P_{\text{indep}}+B(\sigma_c^2 I_2)B^\top$（$B_{\text{rot}}=R_0^\top E_{xy}$；`no_theta=false` 时 $B_\Theta=I_2$，`true` 时 $0$），$t<t_{\text{init}}$ 时 $Q_{\Theta,k}=0$；门控为 $\sqrt{\lambda_{\max}(P_{\phi_W})}\le\sigma_{\phi,\text{gate}}$ 且 $\sqrt{\lambda_{\max}(P_{b_g,xy})}\le\sigma_{b_g,\text{gate}}$（$P_{\phi_W}=E_{xy}^\top R_W P_{\text{rot}}R_W^\top E_{xy}$）。
  - $t_{\text{init}}$ 规范重锚：以 $R_c=R(\hat\Theta^+)$ 旋缓存点云建图，$\hat p_W\leftarrow R_c\hat p_W^+,\;\hat\Theta\leftarrow 0,\;P\leftarrow F_{\text{init}}P^+F_{\text{init}}^\top$（令 $u=R_c J_\Theta(\hat\Theta^+)\delta\Theta$，则 $\delta\Theta^{\text{new}}=E_{xy}^\top u,\;\delta\phi_{\text{rot}}^{\text{new}}=\delta\phi_{\text{rot}}-(\hat R_W^+)^\top e_z(e_z^\top u),\;\delta p_W^{\text{new}}=R_c\delta p_W$，严格保残差且不重置 $P_{\phi_W}$）。
  - **$\sigma_{b_g,\text{gate}}$ 修正推导**（全面修复 [carbon_econv.md](file:///tmp/claude-0/s/470843203043/scratchpad/e45/ctx15/carbon_econv.md) §3 四项缺陷）：
    1. *有限初值卷积与一维投影（修缺陷 ①）*：$\tau=t-t_{\text{init}}\ge 0$ 时 $P_{\phi_W}(t_{\text{init}})\le\sigma_{\phi,\text{gate}}^2$（等效预平均 $t_g=R_{g,c}/P_{\phi_W}(t_{\text{init}})\ge 0.58\text{ s}$，消除 $P_{\phi_W}=\infty$ 的虚假 $1/\tau$ 核 $g_0$）。取阻尼率 $K_\phi(u)=\max((t_g+u)^{-1},k_\phi)$（M 下界 $k_\phi=0.0244\text{ s}^{-1},k_b=2.55\times 10^{-4}\text{ s}^{-2},R_{g,c}=2.159\times 10^{-5}\text{ rad}^2\cdot\text{s}$），沿前进切向一维投影（系数 $1$，纠原二维 $\sqrt{2}$）将零偏衰减核 $\psi(s)=\big[1+\frac{1}{2}k_b s^2+\sigma_{b_g,\text{gate}}^2\big(\frac{s}{Q_{\text{gyr}}+q_\Theta v}+\frac{s^3}{12R_{g,c}}\frac{1+4t_g/s}{1+t_g/s}\big)\big]^{-1}$ 置入历史积分：
    $$\Delta\phi_W(\tau)=G(\tau,0)\delta\phi_W(0)-\int_0^\tau G(\tau,s)\delta b_g(0)\psi(s)\,ds,\qquad G(\tau,s)=\exp\!\left(-\int_s^\tau K_\phi(u)\,du\right)$$
    2. *弯曲分离与速域定界（修缺陷 ②③）*：$L_{\text{seg}}=100\text{ m}$（$T=L_{\text{seg}}/v$）上相对段首姿态的初倾角弛豫 $(G(\tau,0)-1)\delta\phi_W(0)$ 仅现于首段（$\lesssim 0.23\text{ m}$，由 G4 首段 RPE 门覆盖）；$v<0.05\text{ m/s}$ 时 $Q_\Theta=0$ 在 $<0.25\text{ m}$ 内重锁零偏。对 $v\ge 0.05\text{ m/s}$ 显式定义段均等效积分时间：
    $$\overline{\tau}_{\text{eff}}(v)\triangleq \frac{1}{T}\int_0^T\!\left(\int_s^T G(\tau,s)\,d\tau\right)\psi(s)\,ds,\qquad |\text{bend}_{z,\text{bias}}(v)|_{\text{1D-RMS}}\le L_{\text{seg}}\,\overline{\tau}_{\text{eff}}(v)\,\sigma_{b_g,\text{gate}}$$
    3. *预算反解与耗时口径统一（修缺陷 ④）*：$\sup_{v\ge 0.05}\overline{\tau}_{\text{eff}}(v)=\overline{\tau}_{\text{eff}}^*\approx 12.6\text{–}13.5\text{ s}$（$v^*\approx 1.33\text{ m/s},T^*\approx 75\text{ s}$），令 $|\text{bend}_{z,\text{bias}}|_{\text{1D-RMS},\sup}<0.04\text{ m}$ 得临界 $6.1\text{–}6.5\text{ °/h}$，保守锁定 **$\sigma_{b_g,\text{gate}}=6.0\text{ °/h}$**（$0.037\text{–}0.039\text{ m}<0.04\text{ m}$）。统一按原版 $\sigma_p^2=0.001\text{ m}^2$ 自报谱（$R_{L,c,\text{self}}\approx 1.0\times 10^{-5}\text{ deg}^2\cdot\text{s}$）核算，达标耗时 M 为 $5.0\text{–}5.2\text{ s}$、E 为 $7.8\text{–}8.5\text{ s}$（均 $\le 10.0\text{ s}$）。
- **参数及其来源**：$\sigma_c=3.0^\circ,\sigma_{xy}=0.1^\circ,\sigma_{\Theta,\text{indep}}^2=10^{-10}\text{ rad}^2,\sigma_{b_g,0}=300\text{ °/h}$ 沿用 [PRELOCK_IE3S.md](file:///tmp/claude-0/s/470843203043/scratchpad/e45/ctx15/PRELOCK_IE3S.md)；$\sigma_{b_a,0}$ 为 M `0.51 mg`、E `5.196 mg`（[ie2c_REPORT.md](file:///tmp/claude-0/s/470843203043/scratchpad/e45/ctx15/ie2c_REPORT.md)）；$\sigma_{\phi,\text{gate}}=\sqrt{(0.35^\circ)^2+(\sigma_{b_a,0}/g)^2}$（M $0.351^\circ$，E $0.459^\circ$）；$\sigma_{b_g,\text{gate}}=6.0\text{ °/h}$。

### 2.2 重力系直接入图与无偏随机游走 $\Theta$

- **原理**：按 $\hat\theta_W-\hat\Theta$ 入图（$\alpha=0$）致弹道偏置 $\mu_\beta$ 无界棘轮（[e3-drift-law/REPORT.md](file:///tmp/claude-0/s/470843203043/scratchpad/e45/ctx15/e3-drift-law/REPORT.md)），限速展平留 $\frac{1-\alpha}{\alpha}R\mu_\beta$ Z 滞后，OU 衰减则有偏回拉旧体素与 $b_a$ 静差。$t\ge t_{\text{init}}$ 改为按重力系 $\hat R_W^+$ 直接入图（$\alpha=1\Rightarrow\frac{1-\alpha}{\alpha}\mu_\beta\equiv 0$），直接输出 $p_W$ 并删除 `ie_p_W`；$\Theta$ 采无偏随机游走，无偏隔离重访旧体素（$\eta_k\to 0$）、点面过度自信与直道 $b_a$ 静差，由重力观 $\theta_W$ 与点面观 $\theta_W-\Theta$ 保证倾角有界且与 IMU 等级及 $\sigma_p^2$ 无关。
- **公式**：$p_{w,\text{ins}}=\hat p_W^+ +\hat R_W^+(\hat R_{LI}^+p_L+\hat t_{LI}^+)$，直接输出 $(\hat R_W^+,\hat p_W^+)$；$p_m=p_W+R(\Theta)^\top R_W(R_{LI}p_L+t_{LI})$，$\dot p_W=R(\Theta)^\top v_W$，B2 中点速度按 $R(\Theta_{\text{mid}})^\top R_{W,\text{mid}}$ 投影；$t\ge t_{\text{init}}$ 且 $\|v_W\|\ge 0.05\text{ m/s}$ 时 $Q_{\Theta,k}=q_\Theta\Delta s_k I_2$，否则 $0$。
- **参数及其来源**：零新增参数；$q_\Theta=2.5\times 10^{-3}\text{ deg}^2/\text{m}$（$7.6154\times 10^{-7}\text{ rad}^2/\text{m}$）与静止阈值 $0.05\text{ m/s}$ 沿用 [ie1_verdict_summary.md](file:///tmp/claude-0/s/470843203043/scratchpad/e45/ctx15/ie1_verdict_summary.md)（$10\text{ m/s}$ 巡航下 $q_\Theta v$ 对陀螺功率隔离裕度 M 为 $1402\times$、E 为 $31\times$）。

### 2.3 删除 $\Gamma_k$（恢复原版 LiDAR 噪声）与明示理论局限

- **分析结论（[e2-common-mode/REPORT.md](file:///tmp/claude-0/s/470843203043/scratchpad/e45/ctx15/e2-common-mode/REPORT.md), [T0_REPORT.md](file:///tmp/claude-0/s/470843203043/scratchpad/e45/ctx15/T0_REPORT.md)）**：点面残差跨帧相关时间 $\tau_{\text{int}}$ 普适（$3\text{–}4\text{ s}$，室内外比值 $1.24\text{–}1.36\times$），但共模倾角误差随环境几何显著变化（室外约 $0.022^\circ,c\approx 1.0\times 10^{-3}$；室内约 $0.054^\circ,c\approx 4.0\times 10^{-3}$，比值 $3.5\text{–}4.2\times$），且单状态 LiDAR 残差将共模误差吸收进位姿增量，**自身不可观**。
- **原则化删除**：彻底移除 $\Gamma_k$ 与 `N_{k,0}` 缩放，恢复原版 FAST-LIO2 点面噪声 $R_{\text{lidar},k}=\sigma_p^2 I_{N_k}$（$\sigma_p^2=0.001\text{ m}^2$，平面门限 `0.1 m` 与 $W_g=\sqrt{\sigma_p^2/R_g}$ 不变），零环境常数。
- **明示局限**：① **IE-v2 不追求协方差一致性**——因环境共模误差不可观，自报 $P$ 必然偏乐观；② **高速冷启动不可观边界**——若起步高速行驶使 $t_{\text{init}}$ 前驶出单代局部地图（$\Delta s>40\text{ m}$），$Q_\Theta=0$ 单代前提失效，属单状态 LIO 理论边界（[carbon_econv.md](file:///tmp/claude-0/s/470843203043/scratchpad/e45/ctx15/carbon_econv.md)）。

---

## 3. 消融与预测

- **主配置 `IE-v2` 预测**（同取 $[t_{\text{init}},t_{\text{end}}]$，不含 NEES 门）：(1) **PG1-M（`R_rlg`，[ie3d_REPORT.md](file:///tmp/claude-0/s/470843203043/scratchpad/e45/ctx15/ie3d_REPORT.md)）**：100 m RPE `≤ 1.10× C0`，Seg 2 `|bend_z| < 0.04 m`，Z `≤ 0.12 m`；(2) **Beltway1-M**：$\max|e_W|\le 0.40^\circ$，运动段 P90 `≤ 0.20°`，Z `0.50–0.75 m`，RPE `≤ 1.05× C0`；(3) **Beltway1-E（15 种子）**：Z 均值 `≤ 0.85 m`，运动段 P90 均值 `≤ 0.30°`，单种子 $\max|e_W|\le 1.0^\circ$，RPE `≤ 1.05× C0`。
- **必做消融 `IE-v2_noTheta`**（$\Theta\equiv 0,B_\Theta=0,Q_\Theta\equiv 0$，保留门控初始化、$\hat R_W^+$ 直接入图与直接输出 $p_W$）：
  - *事先预测*：无 $\Theta$ 柔顺隔离时，原版高置信点面配准（$>10^3\times$ 信息比）压制 B2 重力并将 $\hat R_W^+$ 锁死在含弹道偏置 $\mu_\beta$ 的旧地图上持续棘轮，预测 Beltway1-M/E Z `> 2.5 m`、运动段 P90 `> 1.0°`。
  - *立论预承诺*：若 `noTheta` 通过全部 G1/G4 止漂与局部精度门，事前承认门控初始化加重力系直接入图已足以止漂，撤回“内生状态 $\Theta$ 为止漂必要条件”的主张，绝不事后改口。
- **已删消融说明**：随 $\Gamma_k$ 删除同步取消 `noInflate`；主配置 `IE-v2` 自身即为 $\Gamma_k\equiv 1$，其过门直接证实通用止漂不依赖 $\Gamma_k$。

---

## 4. 判据草案

仅用于新预锁（不回溯，止漂与局部精度门限绝不放宽）；同批交错运行 `C0_main, C0_ie, VF, IE-v2, IE-v2_noTheta`。
- **P0（实现与基线门）**：流形/观测/$F_{\text{init}}$ 雅可比差 `< 1e-6`，重锚残差差 `< 1e-12`，$P_0$ 条件数 `< 1e11` 且 `no_theta=false` 时 $\|h_{x,L}B\|_\infty<10^{-9}$，`ie/enable=false` 逐位一致；同批 `C0_ie` vs `C0_main` Z 差 `≤ 3%`、XY 差 `≤ 8%`。
- **G0（初始化时空门与误差比审计）**：单次 $t_{\text{init}}-t_0\le 10.0\text{ s}$、有效覆盖率 `≥ 95%` 且单代地图位移 $\Delta s(t_{\text{init}})\le 40.0\text{ m}$（任一违背判 FAIL），全方法同取 $[t_{\text{init}},t_{\text{end}}]$ 切片；逐次**只报告审计** $t_{\text{init}}-t_0$、$\Delta s(t_{\text{init}})$、$\|e_W(t_{\text{init}})\|/\sqrt{\lambda_{\max}(P_{\phi_W}(t_{\text{init}}))}$、$\|\delta b_{g,xy}(t_{\text{init}})\|/\sqrt{\lambda_{\max}(P_{b_g,xy}(t_{\text{init}}))}$ 与二维 $\text{NEES}_{\text{init}}$（PG1 用 `R_rlg`）。
- **G1 / G4（收敛后止漂与局部精度门）**：室外用冻结 $\Delta R_{\text{eval}}$，PG1 姿态用 `R_rlg`。$\max|e_W|$：Beltway1-M `≤ 1.0°`、PG1-M 及 E 单种子 `≤ 1.5°`；运动段 P90：Beltway1-M `≤ 0.25°`、PG1-M `≤ 0.40°`、E 均值 `≤ 0.60°`。位置与几何：Beltway1-M Z `≤ 1.30 m`、XY `≤ 1.10× C0`、RPE `≤ 1.05× C0`；E 均值 Z `≤ 1.50 m`、RPE `≤ 1.05× C0`；PG1-M Z `≤ 1.05× C0`、100 m RPE `≤ 1.15× C0`、首段 RPE `≤ 2.0× C0`、$t\ge 10\text{ s}$ $\max\|\Delta\text{rot}\|\le 0.5^\circ$。
- **G5（回访双层判据）**：重访区（$\eta_k<0.15$ 持续 $\ge 15\text{ s}$ 或层间重叠区）同时考核：① 重叠体素新旧点云法向双层地面分裂厚度 `≤ 0.10 m`；② 重访段 100 m RPE `≤ 1.15× C0`。
- **G2（双口径池化 NEES，只报告）**：在 $t\ge\max(t_{\text{init}}+20\text{ s},30\text{ s})$ 运动段（$v\ge 0.5\text{ m/s}$）如实同报 M/PG1/E 的 $\text{NEES}_{\text{raw}}$ 与含 $R_{\text{ref}}=(0.033^\circ)^2 I_2$ 的 $\text{NEES}_{\text{eval}}$（含 E 15 种子分块自助法），**不作为通过门**。

---

## 5. 任务拆分（按文件）

| 任务 | 独占文件 | 核心内容 | 离线确定性检验 |
| --- | --- | --- | --- |
| **T0（已完结）** | `scripts/ie_v2/recheck_e2_pg1_rlg.py` | 锁定前 `R_rlg` 复测 $(c,\tau_{\text{int}})$ | $c$ 比值 $3.5\text{–}4.2\times$ 触发硬停止，已删除 $\Gamma_k$ |
| **T1** | `include/ie_ikfom.hpp` | $\dot p_W=R(\Theta)^\top v_W$、分段无偏 $Q_{\Theta,k}$、$F_{\text{init}}$ | 流形恒等式；雅可比差 `<1e-6`；重锚残差差 `<1e-12` |
| **T2** | `include/ie_imu_processing.hpp` | 兼容 `no_theta` 的 $P_0$、`6.0 °/h` 与 $\sigma_{\phi,\text{gate}}$ 门控 | $P_0$ 正定（`<1e11`）且 $\|h_{x,L}B\|_\infty<10^{-9}$ |
| **T3** | `include/ie_gravity_obs.hpp` | 保留 `91266e5` B2 核，中点速度按 $R(\Theta_{\text{mid}})^\top R_{W,\text{mid}}$ 投影 | 常值规范旋转下 $z_k$ 零阶不变（`<1e-12`）；B2 `<0.1 mg` |
| **T4** | `src/laserMapping.cpp` | 原版 $\sigma_p^2$ 不变、缓存点云 $t_{\text{init}}$ 旋入建图、按 $\hat R_W^+$ 入图、删 `ie_p_W` | `ie/enable=false` 与 `main` `bit_id=True`；废弃键拦截 |
| **T5** | `scripts/ie_v2/judge_ie_v2.py` | G0（含 $\Delta s\le 40\text{ m}$ 与误差比审计）、同切片、`R_rlg`、G5、`noTheta`、G2 只报 | 历史只读日志核验 $R_{\text{ref}}=0$ 时与 $\text{NEES}_{\text{raw}}$ 逐位一致 |

---

## 6. 停止规则

1. **前置硬停止记录（T0 已闭环）**：T0 在锁定与编码前触发常参 $\Gamma_k$ 硬停止并已完成原则化删除，后续不再引入任何环境依赖噪声参数。
2. **单次预锁纪律**：开发集**仅跑一次预锁矩阵**，严禁放宽门限或事后调参；仅经只读诊断证实纯属违背锁定规格的代码 Bug 准修后重跑一次；全过方冻结进入一次性测试集。
3. **“原理不成立”判据**（P0 无误下触发任一即成立）：(a) **回访双层判据触发**：$\eta_k<0.15$ 重访区同时出现 `> 0.10 m` 双层地面分裂且重访段 RPE `> 1.15× C0`（单状态直接入图不成立）；(b) **门控初始化失效**：G0 硬门未过（$t_{\text{init}}-t_0>10.0\text{ s}$、覆盖率 `< 95%` 或 $\Delta s(t_{\text{init}})>40.0\text{ m}$），或去 $\Gamma_k$ 后自报 $P_{b_g,xy}$ 过早触发致后续止漂/局部精度门（G1/G4）未通过。
4. **退守方案 `M-lite`**：触发“原理不成立”即**永久终止 FAST-LIO2 单状态内生 IESKF 迭代**，绝不动用测试集；将 E1–E3 与四轮 IE 证伪链收口为 T-RO“单状态 scan-to-map IESKF 可观性与一致性边界分析”，方法层退守架构无关外挂方案 **`M-lite`**（[map-gauge-drift.md](file:///tmp/claude-0/s/470843203043/scratchpad/e45/ctx15/map-gauge-drift.md)：保持 LIO 内部零改动，以开机调平 + 2.5–3 s 窗口 T3 规范不变重力核估计 $\hat\theta$，仅在入图钩子 `map_incremental` 施加绕机体小旋转 $\delta=(\Delta s_k/L_0)\hat\theta$，删除 MAP 融合与信赖域）。
