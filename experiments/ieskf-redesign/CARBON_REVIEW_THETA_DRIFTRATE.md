正在核查本地目录文件与数据来源，请稍候。
正在等待全目录检索汇总完成。
继续等待子目录文档检索完成。
对 [CLAUDE_THETA_MODEL_PROPOSAL.md](file:///tmp/claude-0/s/470843203043/scratchpad/e45/ctx15/CLAUDE_THETA_MODEL_PROPOSAL.md) 的审稿意见如下：

### 1. 事实核查与 $q_\Theta$ 溯源
- **$q_\Theta$ 来源失实**：真实锁定值确为 `2.5e-3 deg²/m`（`7.6154e-7 rad²/m`），但**绝非“按整条序列总漂移标定”**（按 Beltway1 `2.7°/1.76 km` 折算应为 `4.14e-3`；[ie2c_REPORT.md](file:///tmp/claude-0/s/470843203043/scratchpad/e45/ctx15/ie2c_REPORT.md#L87) 实测 20 m 分段均值仅 `1.0e-4 deg²/m`）。据 [ie1_verdict_summary.md](file:///tmp/claude-0/s/470843203043/scratchpad/e45/ctx15/ie1_verdict_summary.md#L69)（`PRELOCK_IE §4,§6,§8`），它由巡航 `10 m/s` 时 `q_Θ·v` 相对陀螺与稳态零偏功率 `σ_ng² + σ_bg,0²·τ_g` 保持 `≥10×` 裕度（m300 为 `1402×`、E 为 `31×`，使 `62 °/h` 地图漂移向 `b_g` 泄漏 `<1%`）导出。
- **“段内 $\Delta\Theta$”张冠李戴**：提案中 `Seg0 0.38/0.58°`、`Seg2 0.29/0.70°`、`Seg4 0.05/0.10°` 取自 [ie3sd_REPORT.md](file:///tmp/claude-0/s/470843203043/scratchpad/e45/ctx15/ie3sd_REPORT.md#L134-L144)，实为**版本间差值 $\Theta_{\text{IE3S}}-\Theta_{\text{IE2}}$** 的单轴均值/峰值，并非段内自身摆动 $\Theta(t)-\Theta(t_i)$。铁证：Seg4 两版本已趋同（`ΔΘ ≤ 0.10°`），但各自的螺旋段内摆动仍产生 `-0.124 m` 与 `-0.110 m` 的 `bend_z`。
- **因果过度推断与自相矛盾**：(1) 提案引用的 `A1_Qth0_5s_B1`（`0.466→0.315 m` 为离线 EKF 值，C++ 实测 `0.453 m`）仅令前 5 s `Q_Θ=0`，**`t≥5 s` 全程仍用原随机游走 $q_\Theta$**，Seg2 RPE 即降至 `0.558 m`（持平地图帧 `0.561 m`）。这直接证伪“稳态随机游走致 `b_g`/姿态短期不可观、重力短期误差入姿态”：`Q_Θ` 不入 `P_rot`（[ie2c_REPORT.md](file:///tmp/claude-0/s/470843203043/scratchpad/e45/ctx15/ie2c_REPORT.md#L86)），`b_g` 收敛后陀螺在短尺度锁紧 `R_W`（重力单帧增益 `~0.002`），仅在动态起步 `σ(b_g)=300 dph` 未收敛时 `Q_Θ` 才掩蔽 `b_g`；(2) IE-2 在 `b_g` 已收敛下仍有 `±0.11 m` 弯曲，主因是 B1、B2 螺旋偏置及 `σ_{ba,0}=0.51 mg` 未吸收真实 `b_eff`（[ie3d_REPORT.md](file:///tmp/claude-0/s/470843203043/scratchpad/e45/ctx15/ie3d_REPORT.md#L105-L112)）；(3) “棘轮近似线性”违背 [e3-drift-law/REPORT.md](file:///tmp/claude-0/s/470843203043/scratchpad/e3-drift-law/REPORT.md)——更正路径见 [REPORT.md](file:///tmp/claude-0/s/470843203043/scratchpad/e45/ctx15/e3-drift-law/REPORT.md#L25-L28)（常值率 E3-A2 被证伪，螺旋段弹道项相消）。

### 2. 论点 3 是否成立
- **正面回应冲突**：我此前在 [IE_V2_DESIGN_DRAFT.md](file:///tmp/claude-0/s/470843203043/scratchpad/e45/ctx15/IE_V2_DESIGN_DRAFT.md#L26) 用单帧 `|ΔR_W| ≤ 0.013°–0.038°`（`≈0.04°`）仅排除了单步断层撕裂，**确实不能排除百米同向慢摆弯曲**——[ie3s_verdict_summary.md](file:///tmp/claude-0/s/470843203043/scratchpad/e45/ctx15/ie3s_verdict_summary.md#L43) 中 `IE3S_PG` 单步 `max‖Δrot‖` 恰为 `0.0377°`，但 23 s 同向累积仍使 `R_W` 偏 `0.7°`。
- **传导路径成立，前提归因不成立**：直接入图下若 `R_W` 百米内真摆 `0.3–0.7°`，前视地面点被写入 `-e_W·L` 高程偏置，点面配准紧锁 `p_{W,z}`（残余 `Θ` 仅绕当前机体旋转，消不掉远处已入图高程偏差），弯曲确会经地图重生。但根源是 IE-v2 中 **`σ_{bg,gate}=72 dph` 过松**（`IE3S_PG` 在 `t=6 s` 已达 `72 dph` 仍摆动 `-284 dph`），而非稳态需改漂移率模型。

### 3. 漂移率模型：原则化还是补丁？
**属扩维至 25 维的二阶低通补丁**，且与 IE-v2 冲突：展平入图后已无持续棘轮率 $\omega_\Theta$，强设 $d\Theta/ds=\omega_\Theta$ 会注入虚假斜率惯性；若不展平则违反 [map-gauge-drift.md](file:///tmp/claude-0/s/470843203043/scratchpad/e45/ctx15/map-gauge-drift.md#L9) 不做纯输出调平的原则。
- **与已否决方案对比**：(1) **OU 衰减**：同为整形 $\Theta$ 谱；OU 压幅值（短尺度仍为 $q_\Theta\Delta s$ 难助起步收敛 $b_g$，长尺度对静差有偏回拉），积分随机游走（IRW）压曲率 $d^2\Theta/ds^2$（无零点偏置，但有斜率动量过冲）；(2) **限速展平**：同为设几十至数百米特征尺度限速；限速展平仅作用于入图外环，IRW 耦合进 EKF 内环，失配时直接反噬 $R_W$ 与 $b_g$；(3) **E3-C**：同靠调 $Q$ 掩盖观测/起步失配；E3-C 放宽 $Q_g$ 弃守重力基准，IRW 收紧短尺度 $Q_\Theta$，无 $R_{\text{lidar}}$ 膨胀时反而令虚高百倍的 LiDAR 锁死 $R_W$。
- **长期过度刚性与失配**：棘轮主项为机体系 $\mu$ 随航向旋转 $\omega_\Theta \approx R_z(\psi)\mu_{\text{eff}}/L_{\text{age}}$。急弯/掉头（15–25 m）时世界系 $\omega_\Theta$ **直接反向**（$\Delta\omega_\Theta \approx 0.5^\circ\text{–}1.0^\circ/100\text{ m}$），车规 $L_c=250\text{ m}$ 在 25 m 内仅容许 $\sigma(\Delta\omega_\Theta)\approx 0.075^\circ/100\text{ m}$（刚性过强 **6–13×**），螺旋段更严重相位滞后；重访旧体素区（25 m 内 $\Theta$ 阶跃 $0.3^\circ\text{–}1.5^\circ$）时仅容许 $\sigma(\Delta\Theta)\approx 0.01^\circ\text{–}0.035^\circ$（差 **10–100×**），迫使 $R_W/b_g$ 硬扛跳变并进区过冲。且 20 m/s 高速直行起步时 $v\sigma(\omega_{\Theta,0})\approx 100\text{ dph}$ 仍与 $-R_W b_g$ 共线不可分。
- **无法第一性原理定先验**：[REPORT.md](file:///tmp/claude-0/s/470843203043/scratchpad/e45/ctx15/e2-common-mode/REPORT.md#L11) 的 $\mu$ 依赖 Beltway1 真值离线实测（3/4 来源未知）；E3-B/A2 证伪了 $L_{\text{map}}$ 与常值率闭式（差 $10.4\times$），E3-D 漏掉 $7\times$ 闭环增益；且 $d\omega_\Theta/ds$ 取决于轨迹曲率 $d\psi/ds$，非空间白噪声。

### 4. 验证方案与开发集风险
离线 11 维 EKF 固定 `IE2_PG` 的 `(R_M, t_M)` 开环重放，无法检验直接入图闭环（论点 3）、重访旧体素与 $\Gamma_k$ 膨胀；PG1 地图刚性且螺旋相消，压紧 $\Theta$ 必刷低 `bend_z`，缺失 Beltway1 快漂段（90–120 s）、车规 15 种子 NEES 与重访反例；`ΔΘ < 0.1°` 甚至禁止追踪真实 $\Delta e_M$。针对 [CLAUDE_FRAMEWORK_ANALYSIS.md](file:///tmp/claude-0/s/470843203043/scratchpad/e45/ctx15/CLAUDE_FRAMEWORK_ANALYSIS.md) 已归因的 PG1 单序列定制模型，违背 [PRELOCK_IE3S.md](file:///tmp/claude-0/s/470843203043/scratchpad/e45/ctx15/PRELOCK_IE3S.md#L66-L77) 停止规则，属开发集过拟合。

### 5. 结论：**拒绝**（附替代方案）
拒绝漂移率模型；维持 23 维状态，修补 [IE_V2_DESIGN_DRAFT.md](file:///tmp/claude-0/s/470843203043/scratchpad/e45/ctx15/IE_V2_DESIGN_DRAFT.md) 两处漏洞即可治本：
1. **收紧根源 1 门限并约束预锚定期 $Q_\Theta$**：$t < t_{\text{init}}$ 点云均配准于首帧局部缓存区（无多代棘轮），令 $q_{\Theta,\text{init}} = 0$（或局部扩散底 $\sigma_\beta^2/R_{\text{eff}} \approx 1.6\times 10^{-5}\text{ deg}^2/\text{m}$），并将 $\sigma_{b_g,\text{gate}}$ 从 `72 dph` **收紧至 `≤ 15 dph`**（$\Gamma_k$ 膨胀下单帧倾角 `~0.03°`，静/动态或高速直行起步约 `5 s` 即收敛至 `~11 dph`），切断 `b_g` 过拟合拖拽 `R_W` 入图。
2. **删除 §3.2 的 OU 衰减**：$t \ge t_{\text{init}}$ 展平入图后保留**无偏随机游走 $d\Theta = dw_\Theta$**（配合 $\Gamma_k$ 膨胀、B2 与 $\sigma_{b_a,0}=2.5\text{ mg}$），短尺度由收敛陀螺锁紧 $R_W$，重访区由无偏 $\Theta$ 吸收旧体素静差，无弯道滞后与过冲。
