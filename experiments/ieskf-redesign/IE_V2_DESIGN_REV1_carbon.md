### 第一部分：逐条回应（每条不超过 8 行）

- **必改 1（入图机制、OU 衰减与必做消融）**：**部分接受（1a 部分接受，1b 完全接受）**。审阅见 [CLAUDE_REVIEW_OF_DESIGN.md](file:///tmp/claude-0/s/470843203043/scratchpad/e45/ctx15/CLAUDE_REVIEW_OF_DESIGN.md#L3-L10)。
  - **三者机理比较**：① **E3-C**（[e3-drift-law/REPORT.md](file:///tmp/claude-0/s/470843203043/scratchpad/e45/ctx15/e3-drift-law/REPORT.md#L30-L31)）按 $\theta_{\text{reg}}=\hat\theta_W-\hat\Theta$ 入图（展平率 $\alpha=0$），单帧弹道偏置 $\mu_\beta$ 全额写入地图致 $3.15^\circ$ 无界棘轮；② **`IE_level`**（$\alpha_k=\Delta s_k/L_0\approx 0.015$）代入 E3 年龄核递推得稳态地图滞后 $\Theta_{\text{ss}}=e_W+\frac{1-\alpha}{\alpha}R\mu_\beta$（[vagfinal_TEST_SUMMARY.md](file:///tmp/claude-0/s/470843203043/scratchpad/e45/ctx15/vagfinal_TEST_SUMMARY.md#L31) 中 VAG-final 在 $\alpha=0.15$ 下于 HT2 仍残留 $0.146^\circ\Rightarrow -25.49\text{ m}$ 终点 Z 误差，$\alpha\approx 0.015$ 将放大至 $\sim 1^\circ$），IE-1 的 `IE_level_M` 获 `Z=0.571 m`（[ie1_verdict_summary.md](file:///tmp/claude-0/s/470843203043/scratchpad/e45/ctx15/ie1_verdict_summary.md#L42)）是因为仍靠开环 `ie_p_W` 输出（[IESKF_DESIGN.md](file:///tmp/claude-0/s/470843203043/scratchpad/e45/ctx15/IESKF_DESIGN.md#L25-L26)），删除开环累加后将产生米级长程 Z 滞后；③ **按 $\hat R_W^+$ 直接入图**（$\alpha=1$）令 $\frac{1-\alpha}{\alpha}\mu_\beta\equiv 0$，连续探索期 $\bar a_{\text{moving}}\approx 15$ 帧内 $\|\hat\Theta^+\|\approx\frac{1}{2}\bar a\dot{\hat\theta}_W\Delta t\le 0.04^\circ$（$50\text{ m}$ 弓高 $\le 3.5\text{ cm}$，E5-A `A_MAP` 实测 PG1 RPE `0.299 m`，见 [map-gauge-drift.md](file:///tmp/claude-0/s/470843203043/scratchpad/e45/ctx15/map-gauge-drift.md#L145)）。
  - **1(a) 最终选择**：保留按 $\hat R_W^+$ 直接入图并删除开环 `ie_p_W`，但**接受对 OU 的批评，彻底删除无条件 $R_{\text{eff}}$ OU 回复项**，恢复零回复弧长随机游走 $Q_{\Theta,k}=q_\Theta\Delta s_k I_2$（重力观 $\theta_W$ 与 LiDAR 观 $\theta_W-\Theta$ 已令后验 $\sigma_\Theta\approx 0.04^\circ\text{–}0.09^\circ$ 有界，且无偏吸收 E 场景 $0.34^\circ\text{–}0.60^\circ$ 零偏过渡及 $\eta_k\to 0$ 冻结旧体素静差，见 [ie2c_REPORT.md](file:///tmp/claude-0/s/470843203043/scratchpad/e45/ctx15/ie2c_REPORT.md#L86-L126)），运动学改写为 $\dot p_W=R(\Theta)^\top v_W$ 保重访斜面速度自洽。
  - **1(b) 必做消融与立论预承诺**：将 `IE-v2_noTheta` 与 `IE-v2_noInflate` 列为预锁必做消融；因 $3\text{ s}$ 窗内膨胀后 LiDAR（$\sigma_\beta\approx 0.02^\circ$）信息量仍为重力（$\sim 0.15^\circ$）的 $\sim 59\times$ 且 T1′ 不消除非零均值 $\mu_\beta$（占漂移 $70\%\text{–}97\%$），预测 `noTheta` 仍棘轮（Beltway1 Z `>2.5 m`、$\text{NEES}_{\text{raw}}>30$），并在 §4/§8 事先写明若 `noTheta` 过门则 T-RO 核心论点切换为“诚实的跨帧相关 LiDAR 噪声模型”。

- **必改 2（M 场景 $\sigma_{b_a,0}=2.5\text{ mg}$ 反推问题）**：**接受**。
  - 草稿引用 PG1 螺旋段反推 `2.5 mg`，违反了本人在 [carbon_review_ie3s.md](file:///tmp/claude-0/s/470843203043/scratchpad/e45/ctx15/carbon_review_ie3s.md#L3) 第 2 条确立的“按器件规格如实设定、严禁由开发/评测集实测反推”原则。
  - **修改方式**：删除 `2.5 mg` 提议；M 场景 `init_sigma_ba_mg` 仅允许采用经条款核实的 `m300` 手册开机零偏规格，若无手册条款则严格维持已预锁的 `0.51 mg`（E 场景维持 $\sqrt{0.51^2+27}=5.196\text{ mg}$，见 [PRELOCK_IE3S.md](file:///tmp/claude-0/s/470843203043/scratchpad/e45/ctx15/PRELOCK_IE3S.md#L32)）。删除开环 `ie_p_W` 后 PG1 地图帧 RPE 在 `0.51 mg` 下已达 `0.301 m`（`1.015× C0`，[ie3sd_REPORT.md](file:///tmp/claude-0/s/470843203043/scratchpad/e45/ctx15/ie3sd_REPORT.md#L145)），无需放宽先验兜底。

- **应改 3（$\Gamma$ 参数 $c$ 与 $\tau_{\text{int}}$ 仅来自 Beltway1）**：**接受**。
  - [e2-common-mode/REPORT.md](file:///tmp/claude-0/s/470843203043/scratchpad/e45/ctx15/e2-common-mode/REPORT.md#L56) 中 PG1 作废是因为使用了含 `0.297°` RMS 室内姿态跳变的 Odyssey GT，而 [ie3d_REPORT.md](file:///tmp/claude-0/s/470843203043/scratchpad/e45/ctx15/ie3d_REPORT.md#L174-L185) 已建立零参数纯 RLG 参考 `R_rlg`（Beltway1 验证精度 `0.033°`，`5 s` 陀螺积分漂移 `<0.0002°`，远小于 $\sigma_\beta\approx 0.02^\circ$）。
  - **修改方式**：在 §2.3、§7 与 §8 增设**预锁前只读复验门**——用 `R_rlg` 替换 PG1 GT 重跑只读 E2 子集配准复测 $(c,\tau_{\text{int}})$，要求落入 Beltway1（$c=1.0\times 10^{-3},\tau_{\text{int}}=3.0\text{ s}$）的 `[1/3, 3]×` 同量级区间（同 [e3-drift-law/REPORT.md](file:///tmp/claude-0/s/470843203043/scratchpad/e45/ctx15/e3-drift-law/REPORT.md#L38) 口径）后再锁定几何均值；若超出 `[1/3, 3]×`，判常参 $\Gamma_k$ 普适性不成立并直接触发硬停止。

- **提醒 4（初始化判据依赖可能过自信的 $P$）**：**接受**。
  - 若局部工况下 $\Gamma_k$ 低估真实残差相关性，$P_{\phi_W}$ 与 $P_{b_g}$ 可能提前假性收缩导致 `t_init` 过早触发。
  - **修改方式**：在 §2.1 与 §5 `G0` 中规定 `ie_diag.csv` 与新预锁评测器强制逐次记录并报告 $t_{\text{init}}-t_0$、$t_{\text{init}}$ 时刻真实倾角误差与自报标准差之比 $\|e_W(t_{\text{init}})\|/\sqrt{\lambda_{\max}(P_{\phi_W}(t_{\text{init}}))}$ 及二维 $\text{NEES}_{\text{init}}$（PG1 以 `R_rlg` 为参考），直接检验门控时刻协方差是否诚实。

- **可接受项（显式初始化、直接输出 $p_W$、按 T1′ 膨胀 $R_{\text{lidar}}$、新判据总体方向）**：**接受并保持自洽**。上述四项在修订稿中完整保留，并与删除无条件 OU 及新增必做消融严格闭合。

---

### 第二部分：修订稿全文

# IE-v2 设计文档：FAST-LIO2 内生地图倾角与一致协方差重设计

## 1. 问题陈述

增量式 scan-to-map LIO（如 FAST-LIO2）将历史地图视为零不确定度基准并假设点面残差时空独立，对全部 6 自由度施加虚假高权先验，锁死本应由 IMU 可观的二维重力子空间（可观性饥饿与地图棘轮）。T-RO 线将二维局部地图倾角 $\Theta \in \mathbb{R}^2$ 内生建模进 IESKF，以固定重力 $g_W = [0,0,-g]^\top$ 与速度无关匹配核重力观测在同一迭代更新中解耦姿态与地图漂移，零外挂、零补丁。IE-v1 三轮消融（[ie1_verdict_summary.md](file:///tmp/claude-0/s/470843203043/scratchpad/e45/ctx15/ie1_verdict_summary.md)、[ie2_verdict_summary.md](file:///tmp/claude-0/s/470843203043/scratchpad/e45/ctx15/ie2_verdict_summary.md)、[ie3s_verdict_summary.md](file:///tmp/claude-0/s/470843203043/scratchpad/e45/ctx15/ie3s_verdict_summary.md)）证实：锁死 $\Theta \equiv 0$ 时 Beltway1-M Z 退回 $7.20\text{–}7.24\text{ m}$、NEES 达 $426\text{–}464$；启用 $\Theta$ 后 Z 降至 $0.56\text{–}0.57\text{ m}$，E 场景 15 种子降至 $0.67\text{–}0.72\text{ m}$（优于 VAG-final 的 $2.86\text{ m}$）。但 PG1 局部 RPE（$1.20\times\text{–}1.64\times$ C0）与去 $R_{\text{eval}}$ 的 $\text{NEES}_{\text{raw}}$（$2.0\text{–}4.5+$）未闭环，根源在于 [CLAUDE_FRAMEWORK_ANALYSIS.md](file:///tmp/claude-0/s/470843203043/scratchpad/e45/ctx15/CLAUDE_FRAMEWORK_ANALYSIS.md) 指出的三处建模简化。

---

## 2. 三个根源的逐项设计

### 2.1 根源 1：起步可观性门控初始化（无冻结、无时间门）

- **原理**：首帧地图即首帧点云，初始水平倾角误差与 $\Theta_0$ 严格共模（$h_{x,L} B = 0$）。滤波器从 $t=0$ 起运行同一套 IESKF（零冻结、零时间门、零静动态分支），仅以后验协方差收敛界定水平基准就绪时刻。
- **状态与方程改动**：23 维状态 $x = (p_W, R_W, R_{LI}, t_{LI}, v_W, b_g, b_a, \Theta)$。$t=0$ 用 $-\bar f_0$ 初值化 $R_0$，赋 $P_0 = P_{\text{indep}} + B(\sigma_c^2 I_2)B^\top$（$B_{\text{rot}} = R_0^\top E_{xy}$；【改】`no_theta=false` 时 $B_\Theta = I_2$，`no_theta=true` 时 $B_\Theta = 0$）。记 $P_{\phi_W} = E_{xy}^\top R_W P_{\text{rot}} R_W^\top E_{xy}$，判据为 $\sqrt{\lambda_{\max}(P_{\phi_W})} \le \sigma_{\phi,\text{gate}}$ 且 $\sqrt{\lambda_{\max}(P_{b_g,xy})} \le \sigma_{b_g,\text{gate}}$。首次满足时刻 $t_{\text{init}}$，以常矩阵 $R_c = R(\hat\Theta^+)$ 将起步缓存点云一次性旋入 $\mathcal{W}$ 系重建起步 `ikd-tree`，令 $\hat p_W \leftarrow R_c \hat p_W^+, \hat\Theta \leftarrow 0$，按精确规范变换 $P \leftarrow F_{\text{init}} P^+ F_{\text{init}}^\top$ 更新（$u = R_c J_\Theta(\hat\Theta^+)\delta\Theta$，$\delta\Theta^{\text{new}} = E_{xy}^\top u$，$\delta\phi_{\text{rot}}^{\text{new}} = \delta\phi_{\text{rot}} - (\hat R_W^+)^\top e_z(e_z^\top u)$，$\delta p_W^{\text{new}} = R_c \delta p_W$），严格保点面与重力残差不变，根除 [ie3d_REPORT.md](file:///tmp/claude-0/s/470843203043/scratchpad/e45/ctx15/ie3d_REPORT.md) 的 B1/B3 与 [ie3sd_REPORT.md](file:///tmp/claude-0/s/470843203043/scratchpad/e45/ctx15/ie3sd_REPORT.md) 的起步摆动。
- **参数与依据**：$\sigma_c = 3.0^\circ$（$0.5\text{ m/s}^2/g$）；$\sigma_{b_g,0} = 300\text{ dph}$（手册开机零偏）；【改】$\sigma_{b_a,0}$ 严格按器件规格设定（[carbon_review_ie3s.md](file:///tmp/claude-0/s/470843203043/scratchpad/e45/ctx15/carbon_review_ie3s.md#L3)）：M 场景取经核实的 `m300` 手册开机零偏规格，无手册条款则维持已预锁的 `0.51 mg`（严禁由开发集反推），E 场景取 $\sqrt{\sigma_{b_a,M}^2 + 27}\text{ mg}$（默认 `5.196 mg`）；$\sigma_{\phi,\text{gate}} = \sqrt{(0.35^\circ)^2 + (\sigma_{b_a,0}/g)^2}$；$\sigma_{b_g,\text{gate}} = 72\text{ dph}$。
- **输出与审计**：$t < t_{\text{init}}$ 不输出位姿；超时门 $t_{\text{init}} - t_0 \le 10.0\text{ s}$，各方法同取 $[t_{\text{init}}, t_{\text{end}}]$ 评测。【改】日志强制记录 $t_{\text{init}}$ 及该时刻真实误差与 $\sigma_{\phi_W}$ 之比以核验 $P$ 是否过自信。改动约 `+95 / -40` 行。

### 2.2 根源 2：空间变化的地图倾斜场（【改】直接入图 vs 限速展平 vs 区域绑定）

- **方案对比与最终选择**：
  - 【改】**机理比较**：① **E3-C**（[e3-drift-law/REPORT.md](file:///tmp/claude-0/s/470843203043/scratchpad/e45/ctx15/e3-drift-law/REPORT.md#L30-L31)）按 $\theta_{\text{reg}}=\hat\theta_W-\hat\Theta$ 入图（$\alpha=0$），弹道偏置 $\mu_\beta$ 全额累加致无界棘轮；② **`IE_level`**（$\alpha_k=\Delta s_k/L_0 \approx 0.015$）在 E3 递推下残留稳态地图滞后 $\Theta_{\text{ss}}=e_W+\frac{1-\alpha}{\alpha}R\mu_\beta$（[vagfinal_TEST_SUMMARY.md](file:///tmp/claude-0/s/470843203043/scratchpad/e45/ctx15/vagfinal_TEST_SUMMARY.md#L31) 中 $\alpha=0.15$ 于 HT2 仍留 `-25.49 m` Z 滞后），IE-1 的 `IE_level_M`（[ie1_verdict_summary.md](file:///tmp/claude-0/s/470843203043/scratchpad/e45/ctx15/ie1_verdict_summary.md#L42)）仅靠保留开环 `ie_p_W` 才获低 Z，一旦删除开环累加将发生米级 Z 漂移；③ **方案 B（区域多状态）** 破坏编译期定维流形且需 Schur 补与 FEJ（`>500` 行）；④ **修订方案 A′（按 $\hat R_W^+$ 直接入图 + 零回复随机游走 $\Theta$）**：$t \ge t_{\text{init}}$ 后按 $p_{w,\text{ins}} = p_W^+ + R_W^+(R_{LI}^+ p_L + t_{LI}^+)$（$\alpha=1$）入图使 $\frac{1-\alpha}{\alpha}\mu_\beta \equiv 0$，配准保留 $p_m = p_W + R(\Theta)^\top R_W(R_{LI} p_L + t_{LI})$，运动学取 $\dot p_W = R(\Theta)^\top v_W$，直接输出 $(R_W, p_W)$，**彻底删除开环积分 `ie_p_W`**（根除 PG1 `bend_z`）。**最终选择方案 A′**。
- **风险分析**：
  - 【改】**撕裂与重访风险**：连续探索期前序帧同按 $\hat R_{W,k-a}^+$ 入图，运动匹配龄 $\bar a_{\text{moving}} \approx 15$ 帧内 $\|\hat\Theta^+\| \approx \frac{1}{2}\bar a\dot{\hat\theta}_W\Delta t \le 0.04^\circ$，$50\text{ m}$ 弓高 $\le 3.5\text{ cm} < 10\text{ cm}$（[map-gauge-drift.md](file:///tmp/claude-0/s/470843203043/scratchpad/e45/ctx15/map-gauge-drift.md#L145) E5-A `A_MAP` 实测 PG1 RPE `0.299 m`）；运行期零重建 `ikd-tree`。残余风险在长间隔重访（$\eta_k \to 0$）时新旧体素交界存在早期未解耦 $b_a$ 留下的 $0.3^\circ\text{–}0.6^\circ$ 静差：删除无条件 OU 后 $\Theta$ 可无偏吸收旧区静差，$\dot p_W = R(\Theta)^\top v_W$ 避免斜坡伪速度污染 $v_{W,z}, b_{a,z}$，交界处是否破坏平面由 §4/§8 证伪门直接检验。
- 【改】**参数与改动量**：零新增参数（沿用已预锁 $q_\Theta = 2.5\times 10^{-3}\text{ deg}^2/\text{m}$；保留 B2 中点重力修正，速度投影用 $R_{M,\text{mid}} = R(\Theta_{\text{mid}})^\top R_{W,\text{mid}}$）。改动约 `+45 / -45` 行。

### 2.3 根源 3：LiDAR 点面残差时空相关噪声膨胀

- **原理与方程改动**：据 [e2-common-mode/REPORT.md](file:///tmp/claude-0/s/470843203043/scratchpad/e45/ctx15/e2-common-mode/REPORT.md) 定理 T1′，无记忆 IESKF 中点面协方差须膨胀为 $R_{\text{lidar},k} = \Gamma_k \sigma_p^2 I_{N_k}$，$\Gamma_k = (1 + c N_{k,0})\max(1, \tau_{\text{int}}/\Delta t_{L,k})$。保持 `LASER_POINT_COV` $=\sigma_p^2$ 与 $W_g$ 不变，第 0 次迭代锁定 $N_{k,0}$ 后将 $r_L, H_L$ 同乘 $1/\sqrt{\Gamma_k}$（平面搜索门限 `0.1 m` 不变），保证 Gauss-Newton 单调收敛并消除静止/低速段对 $\sigma_{\text{rot}}, \sigma_{b_g}$ 的假性压塌（[ie2c_REPORT.md](file:///tmp/claude-0/s/470843203043/scratchpad/e45/ctx15/ie2c_REPORT.md)）及对 C0 关闭路径零影响（[c0fix_REPORT.md](file:///tmp/claude-0/s/470843203043/scratchpad/e45/ctx15/c0fix_REPORT.md)）。
- 【改】**跨序列量级核验与参数锁定**：Beltway1 实测为 $c = 1.0\times 10^{-3}, \tau_{\text{int}} = 3.0\text{ s}$（$\sigma_p^2 = 0.001\text{ m}^2$）。针对 PG1 在 E2 中受 GT 混淆作废的问题，**构建前先以零参数纯 RLG 参考 `R_rlg`（[ie3d_REPORT.md](file:///tmp/claude-0/s/470843203043/scratchpad/e45/ctx15/ie3d_REPORT.md#L174)）在 PG1 上只读复测 $(c, \tau_{\text{int}})$**：须均落入 Beltway1 值的 `[1/3, 3]×` 区间后取几何均值锁定；若超出该区间，判常参 $\Gamma_k$ 不普适并触发 §8 硬停止。改动约 `+40 / -5` 行。

---

## 3. 三者的交互

1. 【改】**$\Gamma_k$ 膨胀绝不能替代 $\Theta$ 状态**：$3\text{ s}$ 独立窗口内膨胀后 LiDAR 倾角精度（$\sigma_\beta \approx 0.02^\circ$）的信息量仍为车载重力观测（$\sim 0.15^\circ$）的 $\sim 59\times$，且 T1′ 仅刻画零均值随机相关，不消除占漂移 $70\%\text{–}97\%$ 的非零均值弹道偏置 $\mu_\beta$；无 $\Theta$ 时姿态仍以 $59:1$ 被锁在地图上持续棘轮。
2. 【改】**删除无条件 OU 后 $\Theta$ 的可观有界性**：保留零回复随机游走 $\dot\Theta = w_\Theta$（$Q_{\Theta,k} = q_\Theta\Delta s_k I_2$，静止置 0）避免人为 $0.2^\circ$ 先验天花板，在 E 场景转弯解耦或重访冻结旧体素（$\eta_k \to 0$）时无偏吸收 $0.3^\circ\text{–}0.6^\circ+$ 静差，不将解耦压力转嫁给 $\Gamma_k$；同时重力观 $\theta_W$ 与 LiDAR 观 $\theta_W-\Theta$ 使后验 $\sigma_\Theta \approx 0.04^\circ\text{–}0.09^\circ$ 严格有界。
3. 【改】**闭环协同与正交消融**：根源 1 消除起步大阶跃防入图撕裂；`IE-v2_noTheta` 与 `IE-v2_noInflate` 正交分离“$\Theta$ 破确定性棘轮”与“$\Gamma_k$ 恢复协方差一致性”。

---

## 4. 可证伪的预测

1. **PG1-M（`R_rlg` 参考，$t \ge t_{\text{init}}$）**：100 m RPE 比值从 `1.226×` / `1.638×` 降至 `≤ 1.10× C0`，Seg 2 `|bend_z|` 从 `0.11 m` / `0.39 m` 降至 `< 0.04 m`，Z 降至 `≤ 0.12 m`。**若未发生**：重访/交界段 RPE `> 1.15×` 则证伪单状态展平假设。
2. **Beltway1-M**：消除 `1.36°` 起步伪影（收敛后 `max |e_W| ≤ 0.40°`），Z 保持 `0.50–0.75 m`、RPE `≤ 1.05× C0`；纯滤波器 $\text{NEES}_{\text{raw}}$ 中位数从 `~2.04` 降至 `[0.5, 1.8]`。**若未发生**：RPE `> 1.05×` 说明直接入图退化局部平面；$\text{NEES}_{\text{raw}} > 2.0$ 说明过自信主因非 $R_{\text{lidar}}$。
3. **Beltway1-E（15 种子）**：Z 均值 `≤ 0.85 m`，`NEES_bg` 从 `2.6–4.2` 降至 `≤ 1.8`，池化 $\text{NEES}_{\text{eval}} \le 2.0$。
4. 【改】**必做消融 `IE-v2_noTheta`（$\Theta \equiv 0$，仅根源 1 + $\Gamma_k$）**：预测仍受 $59:1$ 信息比与 $\mu_\beta$ 支配发生棘轮，Beltway1-M Z `> 2.5 m` 且 $\text{NEES}_{\text{raw}} > 30$。**立论预承诺**：若 `IE-v2_noTheta` 同时通过全部精度门与 NEES 门，则事前承认真正解耦机制是 $\Gamma_k$ 而非 $\Theta$，T-RO 核心论点按实据切换为“诚实跨帧相关 LiDAR 噪声模型消除可观性饥饿”，绝不事后改口。
5. 【改】**必做消融 `IE-v2_noInflate`（$\Gamma_k \equiv 1$，保留根源 1 + 根源 2 + $\Theta$）**：预测高程仍受控（Z `≤ 0.85 m`），但因时空信息高估压塌协方差，$\text{NEES}_{\text{raw}} > 2.0$ 或 E 场景 `NEES_bg > 2.5`。

---

## 5. 评测判据草案（仅用于新预锁，严禁回溯，不放宽门限）

- **P0（实现与基线门）**：流形/观测雅可比误差 `< 1e-6`，$t_{\text{init}}$ 重锚前后点面与重力残差差 `< 1e-12`，`ie/enable=false` 逐位一致；同批 `C0_ie` vs `C0_main` Z 差 `≤ 3%`、XY 差 `≤ 8%`。
- 【改】**G0（初始化完成与诚实性门）**：单次运行须满足 $t_{\text{init}} - t_0 \le 10.0\text{ s}$ 且有效覆盖率 `≥ 95%`（否则判 FAIL），全方法同取 $[t_{\text{init}}, t_{\text{end}}]$ 评测；**强制逐次报告 $t_{\text{init}} - t_0$、$\|e_W(t_{\text{init}})\|/\sqrt{\lambda_{\max}(P_{\phi_W}(t_{\text{init}}))}$ 与二维 $\text{NEES}_{\text{init}}$**（PG1 用 `R_rlg`）。
- **G1 / G4（收敛后精度门）**：室外用冻结 $\Delta R_{\text{eval}}$，PG1 姿态用 `R_rlg`。绝对倾角 max：Beltway1-M `≤ 1.0°`、PG1-M 及 E 单种子 `≤ 1.5°`；运动段 P90：Beltway1-M `≤ 0.25°`、PG1-M `≤ 0.40°`、E 均值 `≤ 0.60°`。位置与局部几何：Beltway1-M Z `≤ 1.30 m`、XY `≤ 1.10× C0`、RPE `≤ 1.05× C0`；E 场景 Z `≤ 1.50 m`、RPE `≤ 1.05× C0`；PG1-M Z `≤ 1.05× C0`、100 m RPE `≤ 1.15× C0`、$\max\|\Delta\text{rot}\| \le 0.5^\circ$。
- **G2（双口径多序列聚合 NEES 门）**：在 $t \ge \max(t_{\text{init}}+20\text{ s}, 30\text{ s})$ 运动段同时报告 $\text{NEES}_{\text{raw}}$ 与含 $R_{\text{ref}} = (0.033^\circ)^2 I_2$ 的 $\text{NEES}_{\text{eval}}$。M 场景池化要求 $\text{NEES}_{\text{eval}} \in [0.4, 2.0]$ 且 $\text{NEES}_{\text{raw}} \in [0.4, 2.5]$；E 场景要求池化 $\text{NEES}_{\text{eval}}$ 中位数均值 $\in [0.5, 2.0]$ 并报 $\text{NEES}_{\text{raw}}$。【改】预锁矩阵强制同批运行 `C0_main, C0_ie, VF, IE-v2, IE-v2_noTheta, IE-v2_noInflate`。

---

## 6. 开发集扩充建议（只提特征判据，绝不动用测试集）

建议增补 2–3 条非盲测真实序列（来源由用户指定），覆盖现有盲区：
1. **多航向与动态起步**：时长 $\ge 300\text{ s}$、里程 $\ge 2\text{ km}$，航向合成模长 $\bar R \le 0.30$（覆盖 $\ge 6/8$ 扇区），含首 $5\text{ s}$ $v > 1\text{ m/s}$ 动态起步。
2. **长间隔空间回访**：间隔 $\ge 120\text{ s}$、里程 $\ge 500\text{ m}$ 的重访段 $\ge 200\text{ m}$（$\eta_k < 0.15$ 持续 $\ge 15\text{ s}$），陀螺-参考一致性 RMS $\le 0.05^\circ$。
3. **准二维几何退化**：连续 $\ge 300\text{ m}$ 弱约束路段，使 C0 终点倾角漂移 $\ge 1.5^\circ$ 或 Z RMSE $\ge 3.0\text{ m}$。

---

## 7. 实施拆分（按模块并行切分，零文件冲突）

| 子任务 | 独立模块 | 核心内容 | 离线确定性检验（零合成仿真） |
| --- | --- | --- | --- |
| 【改】**T0 跨序列核验** | 只读 E2 复验脚本 | 以 `R_rlg` 在 PG1（及新开发序列）只读复测 $(c, \tau_{\text{int}})$ | 检验与 Beltway1 比值是否在 `[1/3, 3]×` 内 |
| 【改】**T1 流形与过程** | 流形与过程头文件 | $\dot p_W = R(\Theta)^\top v_W$、零回复随机游走 $Q_{\Theta,k}$、重锚算子 $F_{\text{init}}$ | 流形恒等式；解析/数值雅可比差 `< 1e-6`；重锚残差差 `< 1e-12` |
| 【改】**T2 初值与膨胀** | 初始化与协方差头文件 | $P_0$（兼容 `no_theta`）、$t_{\text{init}}$ 谓词、$\Gamma_k$ 行缩放 | $P_0$ 正定与 $h_{x,L} B = 0$；真实点云帧缩放前后 $H^\top R^{-1} H$ 恒等 |
| **T3 重力核适配** | 重力观测头文件 | 以 $R(\Theta_{\text{mid}})^\top R_{W,\text{mid}}$ 投影中点速度 | 常值规范旋转下观测输出 $z_k$ 零阶不变（`< 1e-12`） |
| **T4 集成与入图** | 主建图节点 | 锁定 $N_{k,0}$ 接入 $\Gamma_k$、$t_{\text{init}}$ 旋入建图、按 $R_W^+$ 入图、删 `ie_p_W` | `ie/enable=false` 与主线二进制在真实数据上 `bit_id=True` |
| 【改】**T5 预锁评测器** | 新预锁判定脚本 | G0 超时与误差比审计、同切片、`R_rlg`、双口径 NEES 与双消融汇总 | 用只读历史日志核对 $R_{\text{ref}}=0$ 时与解析 $\text{NEES}_{\text{raw}}$ 逐位一致 |

---

## 8. 风险与退路

- 【改】**“原理不成立”判定标准**：P0 无误前提下，出现任一结果即判对应原理不成立：(0) 预锁前 PG1（`R_rlg`）实测 $(c, \tau_{\text{int}})$ 超出 Beltway1 的 `[1/3, 3]×`（常参 $\Gamma_k$ 普适性不成立）；(1) 重访区（$\eta < 0.15$）出现 `> 0.10 m` 双层地面且 RPE `> 1.15× C0`（单状态直接入图不成立）；(2) $\Gamma_k$ 膨胀致 XY `> 1.10× C0`，或 $\sigma_{b_g}$ 正常后 $\text{NEES}_{\text{raw}} > 3.0$；(3) 动态起步超时 $t_{\text{init}} > 10\text{ s}$。若 `IE-v2_noTheta` 过门，按 §4.4 切换论文立论。
- **硬停止条件与退路**：T0 未过则不进入编码；开发集上**仅跑一次预锁矩阵**（仅纯违背规格的代码 Bug 准修一次）。一旦触发“原理不成立”，**立即停止单状态 IESKF 迭代与调参**，绝不动用一次性测试集，转为 T-RO“单状态 scan-to-map IESKF 一致性边界分析”或子图后端立项。

---

## 需要用户决定的事项

1. **开发集扩充序列来源**：是否批准按 §6 增补 2–3 条真实序列并指定路径（严禁动用测试集）。
2. 【改】**`m300` 手册零偏条款核认**：是否有可引用的 `m300` 官方手册开机加计零偏规格（若有请提供，否则按规则直接锁定 `0.51 mg` / E 场景 `5.196 mg`）。
3. **初始化前输出格式与超时阈值**：确认 G0 超时门 `10.0 s`（覆盖率 `≥ 95%`）及 $t < t_{\text{init}}$ 期间轨迹文件采用“不输出行（推荐）”或“NaN 占位”。
