# IE-v2 设计文档：FAST-LIO2 内生地图倾角与一致协方差重设计

## 1. 问题陈述

增量式 scan-to-map LIO（如 FAST-LIO2）将历史点云地图视为零不确定度基准，并假设点到面残差时空独立，对全部 6 自由度施加虚假高权先验，锁死了本应由 IMU 可观的二维重力子空间（可观性饥饿与地图倾角棘轮）；T-RO 线的核心论点是将二维局部地图倾角 $\Theta \in \mathbb{R}^2$ 内生建模进 FAST-LIO2 的 IESKF 状态，以固定世界重力 $g_W = [0,0,-g]^\top$ 与速度无关匹配核重力观测在同一次迭代更新中解耦姿态与地图漂移，替代外挂滤波与经验锁参。IE-v1 三轮预锁消融（[ie1_verdict_summary.md](file:///tmp/claude-0/s/470843203043/scratchpad/e45/ctx15/ie1_verdict_summary.md)、[ie2_verdict_summary.md](file:///tmp/claude-0/s/470843203043/scratchpad/e45/ctx15/ie2_verdict_summary.md)、[ie3s_verdict_summary.md](file:///tmp/claude-0/s/470843203043/scratchpad/e45/ctx15/ie3s_verdict_summary.md)）一致证实：锁死 $\Theta \equiv 0$（`noTheta`）时 Beltway1-M 高程退回 $7.20\text{–}7.24\text{ m}$（与 C0 的 $7.36\text{–}7.39\text{ m}$ 相当）、倾角 NEES 达 $426\text{–}464$；启用 $\Theta$ 后高程降至 $0.56\text{–}0.57\text{ m}$（运动倾角 P90 $0.16^\circ$），车规 E 场景 15 种子降至 $0.67\text{–}0.72\text{ m}$（显著优于 VAG-final 的 $2.86\text{ m}$）。但 IE-v1 在 PG1 局部 RPE（$1.20\times\text{–}1.64\times$ C0）与去 $R_{\text{eval}}$ 的真实 NEES（$2.0\text{–}4.5+$）上未闭环，归因于 [CLAUDE_FRAMEWORK_ANALYSIS.md](file:///tmp/claude-0/s/470843203043/scratchpad/e45/ctx15/CLAUDE_FRAMEWORK_ANALYSIS.md) 指出的三处建模简化。

---

## 2. 三个根源的逐项设计

### 2.1 根源 1：起步可观性门控初始化（无冻结、无时间门）

- **原理**：首帧地图即首帧点云，初始姿态水平误差与 $\Theta_0$ 严格共模（$h_{x,L} B = 0$），在重力与陀螺零偏信息收敛前世界水平基准在信息论上尚未建立。滤波器从 $t=0$ 起全程运行完全同一套 IESKF（零状态冻结、零时间门控、零静动态分支），仅以后验协方差判据界定水平基准就绪时刻。
- **状态与方程改动**：23 维状态定为 $x = (p_W, R_W, R_{LI}, t_{LI}, v_W, b_g, b_a, \Theta)$。$t=0$ 用首帧 $-\bar f_0$ 初值化 $R_0$，赋共模先验 $P_0 = P_{\text{indep}} + B(\sigma_c^2 I_2)B^\top$（$B_{\text{rot}} = R_0^\top E_{xy}, B_\Theta = I_2$）。记世界系倾角协方差 $P_{\phi_W} = E_{xy}^\top R_W P_{\text{rot}} R_W^\top E_{xy}$，初始化完成判据为 $\sqrt{\lambda_{\max}(P_{\phi_W})} \le \sigma_{\phi,\text{gate}}$ 且 $\sqrt{\lambda_{\max}(P_{b_g,xy})} \le \sigma_{b_g,\text{gate}}$。首次满足时刻 $t_{\text{init}}$，以常数旋转 $R_c = R(\hat\Theta^+)$ 将起步缓存点云一次性旋入 $\mathcal{W}$ 系重建起步 `ikd-tree`，令 $\hat p_W \leftarrow R_c \hat p_W^+, \hat\Theta \leftarrow 0$，并按精确流形规范变换 $P \leftarrow F_{\text{init}} P^+ F_{\text{init}}^\top$ 更新协方差：令 $u = R_c J_\Theta(\hat\Theta^+)\delta\Theta$，则 $\delta\Theta^{\text{new}} = E_{xy}^\top u$，$\delta\phi_{\text{rot}}^{\text{new}} = \delta\phi_{\text{rot}} - (\hat R_W^+)^\top e_z(e_z^\top u)$，$\delta p_W^{\text{new}} = R_c \delta p_W$。
- **为何治本**：在未引入任何人工冻结窗的前提下，天然隔离了 `ready=0` 期的共模漂移（Beltway1 的 $1.36^\circ$）与动态起步未收敛 $P_{b_g}$ 的过拟合摆动（[ie3sd_REPORT.md](file:///tmp/claude-0/s/470843203043/scratchpad/e45/ctx15/ie3sd_REPORT.md)），且 $F_{\text{init}}$ 严格保点面与重力残差不变，根除 [ie3d_REPORT.md](file:///tmp/claude-0/s/470843203043/scratchpad/e45/ctx15/ie3d_REPORT.md) 的 B1 航向泄漏与 B3 互协方差清零。
- **参数与依据**：$\sigma_c = 3.0^\circ$（起步加速度上限 $0.5\text{ m/s}^2/g$）；$\sigma_{b_g,0} = 300\text{ dph}$（MEMS 开机零偏规格）；$\sigma_{b_a,0}$ 取开机零偏与外参倾角残差合量 $b_{\text{eff}}$ 规格（M 场景建议 $2.5\text{ mg}$，防止 PG1 螺旋段 $\omega_z \delta b_{\text{eff}}/g \approx 216\text{ dph}$ 混入 $b_g$；E 场景 $5.20\text{ mg}$）；$\sigma_{\phi,\text{gate}} = \sqrt{(0.35^\circ)^2 + (\sigma_{b_a,0}/g)^2}$（$0.35^\circ$ 对应单窗重力噪声 $0.842^\circ$ 累积满一窗 $W=7$ 独立等效帧的信息量）；$\sigma_{b_g,\text{gate}} = 72\text{ dph}$（重力闭环常数 $\tau_g \approx 5\text{ s}$ 下 $1\sigma$ 姿态滞后 $\le 0.10^\circ$）。
- **输出策略与评测计入**：$t < t_{\text{init}}$ 不发布 `/Odometry` 与 `trajectory.tum`（仅 `ie_diag.csv` 记 `initialized=0`）。外部评测设防作弊超时门 $t_{\text{init}} - t_0 \le 10.0\text{ s}$（超时判 FAIL），所有对比方法统一截取 $[t_{\text{init}}, t_{\text{end}}]$ 同切片评测。代码改动约 `+95 / -40` 行。

### 2.2 根源 2：空间变化的地图倾斜场（展平入图 vs 区域绑定）

- **两种方案对比**：
  - **方案 A（地图展平入图，$\Theta$ 为局部残余）**：$t \ge t_{\text{init}}$ 后地图直接维护在重力系 $\mathcal{W}$，运动学改为 $\dot p_W = v_W$；点云入图直接使用重力系后验 $p_{w,\text{ins}} = p_W^+ + R_W^+(R_{LI}^+ p_L + t_{LI}^+)$，点面观测保留局部残余倾角 $p_m = p_W + R(\Theta)^\top R_W(R_{LI} p_L + t_{LI})$ 吸收旧局部图与当前 $R_W$ 的偏差，直接输出状态 $(R_W, p_W)$。
  - **方案 B（$\Theta$ 绑定地图区域）**：入图不改，状态扩维为 $M$ 个空间子区的倾角 $\{\Theta^{(m)}\}_{m=1}^M$，按匹配点所属子区索引求点面雅可比。
- **推荐与理由**：**推荐方案 A**。方案 B 破坏 `MTK` 编译期定维流形，子区滑窗边缘化必须引入 Schur 补与 FEJ 以防向共享 $R_W, b_a$ 注入虚假可观性（代码 $>500$ 行，实质变为子图后端），且在 HT2 式 $23.7^\circ$ 强漂移（[vagfinal_TEST_SUMMARY.md](file:///tmp/claude-0/s/470843203043/scratchpad/e45/ctx15/vagfinal_TEST_SUMMARY.md)）下 `ikd-tree` 体素网格自身严重倾斜；方案 A 保持 23 维流形，**彻底删除开环路径积分 $p_{W,k} = p_{W,k-1} + R(\Theta_k)\Delta t_{M,k}$**，从几何根源消除 PG1 的垂直整流弯曲 `bend_z`（IE-1 中 `IE_level` 已取得最优 XY 与 RPE）。
- **风险分析（地图撕裂与 `ikd-tree` 重建）**：
  - **撕裂风险**：[map-gauge-drift.md](file:///tmp/claude-0/s/470843203043/scratchpad/e45/ctx15/map-gauge-drift.md) 中 E5-A 证实，未受控阶跃倾角入图（`A_MAP_STEP_NOTR`）制造前沿断层，使 Beltway1 100 m RPE 恶化 $+20.3\%$（$0.374 \to 0.450\text{ m}$）。本设计由根源 1 在 $t_{\text{init}}$ 消除起步大阶跃；稳态运行实测单帧 $|\Delta R_W| \le 0.013^\circ\text{–}0.038^\circ$，$50\text{ m}$ 处单步弓高仅 $1.1\text{–}3.3\text{ cm} \approx \sigma_p$，无需限幅补丁即自然低于平面拟合阈值（$10\text{ cm}$）。
  - **`ikd-tree` 重建与重访风险**：`ikd-tree` 不支持百万点实时非线性形变；方案 A 仅在 $t_{\text{init}}$ 重建约 $10^4$ 个起步点（$<2\text{ ms}$），运行期零重建。残余风险在于 `map_incremental` 保留已占体素，重访早期未解耦 $b_a$ 的旧区（$\eta \to 0$）时新旧体素交界存在 $\sim 0.1^\circ\text{–}0.3^\circ$ 静差，依赖残余状态 $\Theta$ 平滑过渡。
- **参数与改动量**：局部图换代尺度取当前帧匹配点水平均方根半径 $R_{\text{eff},k} = \sqrt{\frac{1}{N_k}\sum \|p_{B,i,xy}\|^2}$（纯几何观测量，零新增调参）；代码改动约 `+55 / -45` 行（保留 IE3S 已验证的 B2 中点重力修正，速度投影改用 $R_{M,\text{mid}} = R(\Theta_{\text{mid}})^\top R_{W,\text{mid}}$）。

### 2.3 根源 3：LiDAR 点面残差时空相关噪声膨胀

- **原理与方程改动**：[e2-common-mode/REPORT.md](file:///tmp/claude-0/s/470843203043/scratchpad/e45/ctx15/e2-common-mode/REPORT.md)（定理 T1′）证实，点面残差兼具帧内空间共模 $\gamma(N_k) = 1 + c N_k$ 与跨帧慢变相关 $\tau_{\text{int}}$。在采样间隔 $\Delta t_{L,k}$ 的无记忆 IESKF 中，等效噪声协方差须膨胀为 $R_{\text{lidar},k} = \Gamma_k \sigma_p^2 I_{N_k}$，$\Gamma_k = (1 + c N_{k,0})\max(1, \tau_{\text{int}}/\Delta t_{L,k})$。实现上保持 `LASER_POINT_COV` $=\sigma_p^2$ 与重力预白化权重 $W_g = \sqrt{\sigma_p^2 / R_g}$ 不变，仅将点面残差 $r_L$ 与雅可比 $H_L$ 同乘 $1/\sqrt{\Gamma_k}$。
- **为何治本**：将滤波器在任意 $T \gg \tau_{\text{int}}$ 窗口内的累积信息精确对齐到独立样本率 $1/\tau_{\text{int}}$，消除静止/低速段 LiDAR 对 $\sigma_{b_g}$ 与 $\sigma_{\text{rot}}$ 的假性压塌（解决 [ie2c_REPORT.md](file:///tmp/claude-0/s/470843203043/scratchpad/e45/ctx15/ie2c_REPORT.md) 中 `NEES_bg = 4.21`），切断高频配准抖动向 $\Theta$ 的强迫注入。
- **与 IESKF 迭代兼容性及对 C0 的影响**：平面搜索（`0.1 m` 门限）仍用原始几何残差；帧内第 0 次迭代锁定 $N_{k,0}$ 使 Gauss-Newton 目标函数固定、单调收敛。膨胀后单帧配准等效标准差为姿态 $\sim 0.03^\circ$、平移 $\sim 1.0\text{ cm}$：高频角运动由低噪陀螺（$0.1\text{ s}$ 积分噪声 $\sim 0.001^\circ$）平滑主导，平移在 `acc_cov = 0.25` 下仍由 LiDAR 主导（特征时间 $0.11\text{ s}$）。`ie/enable=false` 时 C0 逐位不变；即便单独对 C0 膨胀 $\Gamma_k \approx 240$，因 C0 `gyr_cov = 0.1` 虚大（[c0fix_REPORT.md](file:///tmp/claude-0/s/470843203043/scratchpad/e45/ctx15/c0fix_REPORT.md)），后验/先验方差比仅升至 $6.5\times 10^{-3} \ll 1$，C0 轨迹与 $7.4\text{ m}$ 漂移几乎不变。
- **参数与改动量**：$\sigma_p^2 = 0.001\text{ m}^2$（原版测距底噪）；$c = 1.0\times 10^{-3}$（由 E2 Beltway1 $N=7219$ 实测 $\gamma_N = 5.2/11.1$ 均值反算，外推 $N=2000$ 得 $3.0$ 与实测 $3.05$ 差 $1.6\%$）；$\tau_{\text{int}} = 3.0\text{ s}$（E2 实测 $[2.6, 3.7]\text{ s}$ 中值）；$\Delta t_{L,k}$ 取帧间真实时间差。代码改动约 `+45 / -5` 行。

---

## 3. 三者的交互

1. **$R_{\text{lidar}}$ 膨胀后 $\Theta$ 仍严格必要**：膨胀后单帧配准倾角标准差 $\sim 0.03^\circ$ 仍比单帧重力观测（$0.84^\circ$）精细约 $27\times$；长直道未解耦 $b_a$（E 场景约 $0.34^\circ$）或重访旧体素区时，若无 $\Theta$ 吸收局部地图静差，重力仍拉不动姿态。
2. **展平入图后 $\Theta$ 的过程模型**：新点以零残余倾角入图、旧点按特征尺度 $R_{\text{eff},k}$ 移出视野，故 $\Theta$ 由无界随机游走自然转为沿弧长 $s$ 的一阶空间马尔可夫（OU）回复过程 $d\Theta = -(\Theta / R_{\text{eff}})\,ds + dw_\Theta$，离散更新为 $\Theta_{k|k-1} = e^{-\Delta s_k / R_{\text{eff},k}}\Theta_{k-1}$，$Q_{\Theta,k} = \frac{1}{2}q_\Theta R_{\text{eff},k}(1 - e^{-2\Delta s_k / R_{\text{eff},k}})I_2$（静止 $\Delta s_k=0$ 时精确保值零漂）。驱动谱保留物理锁定值 $q_\Theta = 2.5\times 10^{-3}\text{ deg}^2/\text{m}$，稳态先验标准差自动有界于 $\sqrt{q_\Theta R_{\text{eff}}/2} \approx 0.12^\circ\text{–}0.21^\circ$。
3. **三者闭环协同**：根源 1 消除起步大阶跃以防根源 2 入图撕裂；根源 2 的 OU 有界方差与根源 3 的诚实信息率反过来防止动态起步掩蔽 $b_{g,xy}$ 与静止段压塌 $\sigma_{b_g}$。

---

## 4. 可证伪的预测

1. **PG1-M（相对 IE-2 / IE3S，$R_{\text{rlg}}$ 参考，$t \ge t_{\text{init}}$）**：100 m RPE 比值应从 `1.226×` / `1.638×` 降至 `≤ 1.10× C0`，Seg 2 垂直弯曲 `|bend_z|` 从 `0.11 m` / `0.39 m` 降至 `< 0.04 m`，Z RMSE 从 IE3S 的 `0.217 m` 降至 `≤ 0.12 m`。**若未发生**：若 Seg 2 仍出现 `|Δb_g| > 80 dph`，说明 $\sigma_{b_g,\text{gate}}$ 或螺旋段 $b_{\text{eff}}$ 解耦失效；若倾角平稳但重访段 RPE `> 1.15×`，说明 `ikd-tree` 旧体素冻结（$\eta \to 0$）推翻了单状态展平假设。
2. **Beltway1-M（相对 IE-2 / IE3S）**：消除 IE3S 的 `1.36°` 起步未就绪伪影（收敛后绝对倾角 max `≤ 0.40°`），Z 保持 `0.50–0.70 m` 且 RPE `≤ 1.05× C0`；**去 $R_{\text{eval}}$ 后**的纯滤波器 $\text{NEES}_{\text{raw}}$ 中位数从 `~2.04` 降至 `[0.5, 1.8]`。**若未发生**：若 RPE `> 1.05×` 说明转向直接入图引发局部平面退化；若 $\text{NEES}_{\text{raw}}$ 仍 `> 2.0` 且 $\sigma_{\text{rot}} < 0.05^\circ$，说明稳态过自信由陀螺-重力连续 Riccati 下限或 $2\text{ Hz}$ 杆臂加速度漏入主导，而非 $R_{\text{lidar}}$。
3. **Beltway1-E（15 种子）**：Z 均值保持 `≤ 0.85 m`，`NEES_bg` 从 `2.6–4.2` 降至 `≤ 1.8`，池化 $\text{NEES}_{\text{eval}}$ 较 IE3S（`2.078`）回落至 `≤ 2.0`。**若未发生**：若仅 `NEES_ba > 2.0`，定位为单序列双扇区航向偏聚的方位角相长干涉。

---

## 5. 评测判据草案（仅用于新预锁，严禁回溯，不放宽门限）

- **P0（实现与基线门）**：流形/观测雅可比与数值差分误差 `< 1e-6`，$t_{\text{init}}$ 重锚前后残差不变量 `< 1e-12`，`ie/enable=false` 逐位一致；同批 `C0_ie` vs `C0_main` Z 差 `≤ 3%`、XY 差 `≤ 8%`。
- **G0（初始化完成门）**：单次运行必须满足 $t_{\text{init}} - t_0 \le 10.0\text{ s}$ 且有效输出覆盖率 `≥ 95%`，否则直接判 FAIL；所有方法统一在 $[t_{\text{init}}, t_{\text{end}}]$ 评测。
- **G1 / G4（收敛后精度门，保持严苛比例不放宽）**：室外用冻结 $\Delta R_{\text{eval}}$ 修正参考，PG1 姿态改用零参数纯 RLG 参考 $R_{\text{rlg}}$。收敛后绝对倾角：全程失控门 $\max |e_W| \le 1.0^\circ$（Beltway1-M）/ $\le 1.5^\circ$（PG1-M 及 E 单种子）；运动段 P90：Beltway1-M `≤ 0.25°`、PG1-M `≤ 0.40°`、E 场景 15 种子均值 `≤ 0.60°`。位置与局部几何：Beltway1-M Z `≤ 1.30 m`、XY `≤ 1.10× C0`、RPE `≤ 1.05× C0`；E 场景 Z `≤ 1.50 m`、RPE `≤ 1.05× C0`；PG1-M Z `≤ 1.05× C0`、**100 m RPE `≤ 1.15× C0`**、$\max\|\Delta\text{rot}\| \le 0.5^\circ$。
- **G2（双口径多序列聚合 NEES 门）**：在 $t \ge \max(t_{\text{init}}+20\text{ s}, 30\text{ s})$ 运动段，**同时报告**纯滤波器 $\text{NEES}_{\text{raw}}$ 与含实测参考底噪 $R_{\text{ref}} = (0.033^\circ)^2 I_2$（较旧版 $0.0501^\circ$ 方差收紧 $57\%$）的 $\text{NEES}_{\text{eval}}$。跨开发集序列等权池化：M 场景要求 $\text{NEES}_{\text{eval}} \in [0.4, 2.0]$ 且新增硬门 $\text{NEES}_{\text{raw}} \in [0.4, 2.5]$；E 场景（多序列 × 15 种子分块自助法）要求池化 $\text{NEES}_{\text{eval}}$ 中位数均值 $\in [0.5, 2.0]$，并报告 95% CI 与 $\text{NEES}_{\text{raw}}$。

---

## 6. 开发集扩充建议（只提特征判据，绝不动用测试集）

针对现有开发集航向偏聚、里程短且无几何退化的盲区，建议增补 2–3 条非盲测真实序列（来源由用户指定），满足三类候选判据：
1. **多航向与动态起步**：时长 $\ge 300\text{ s}$、里程 $\ge 2\text{ km}$，航向圆统计合成模长 $\bar R \le 0.30$（覆盖 $\ge 6/8$ 个八分扇区，每区 $\ge 8\%$），含首 $5\text{ s}$ $v > 1\text{ m/s}$ 的无静止动态起步。
2. **长间隔空间回访**：间隔 $\ge 120\text{ s}$ 且里程 $\ge 500\text{ m}$ 的同区域重访段 $\ge 200\text{ m}$（使新点入图率 $\eta_k < 0.15$ 持续 $\ge 15\text{ s}$），陀螺-参考姿态一致性残差 RMS $\le 0.05^\circ$。
3. **准二维几何退化**：含连续 $\ge 300\text{ m}$ 弱约束路段（高架、走廊或开阔地），使原版 C0 产生终点倾角漂移 $\ge 1.5^\circ$ 或 Z RMSE $\ge 3.0\text{ m}$，且匹配点数跨越稀疏至稠密区间。

---

## 7. 实施拆分（按模块并行切分，零文件冲突）

| 子任务 | 独立修改文件 | 核心内容 | 离线确定性单测（零合成仿真模型） |
| --- | --- | --- | --- |
| **T1 流形与过程** | `include/ie_ikfom.hpp` | $\dot p_W = v_W$、$\Theta$ 的 OU 衰减与 $Q_{\Theta,k}$、$t_{\text{init}}$ 规范重锚算子 $F_{\text{init}}$ | `boxplus/boxminus` 恒等式；$F_{\text{x}}, F_{\text{w}}, F_{\text{init}}$ 解析与数值差分误差 `< 1e-6`；重锚前后残差代数差 `< 1e-12` |
| **T2 初始化与膨胀** | `include/ie_imu_processing.hpp`、`include/ie_lidar_cov.hpp` | 统一 $P_0$、后验可观性谓词、$\Gamma_k$ 与 $R_{\text{eff},k}$ 计算及行缩放 | $P_0$ 正定与 $h_{x,L} B = 0$（`< 1e-9`）；真实点云帧切片上 $\Gamma_k$ 单调性与缩放后信息矩阵 $H^\top R^{-1} H$ 精确恒等检验 |
| **T3 重力核适配** | `include/ie_gravity_obs.hpp` | 适配 $\mathcal{W}$ 系状态，以 $R(\Theta_{\text{mid}})^\top R_{W,\text{mid}}$ 投影中点速度 | 对任意常值规范旋转 $(R(\Theta_0), p_0)$ 输入，验证观测输出 $z_k$ 零阶严格不变（`< 1e-12`） |
| **T4 集成与入图** | `src/laserMapping.cpp` | 接入 $\Gamma_k$（锁定 $N_{k,0}$）、起步点云缓存与单次旋转入图、删除开环 `ie_p_W` | `ie/enable=false` 与 `main` 二进制在真实数据切片上逐位一致（`bit_id=True`） |
| **T5 新预锁评测器** | `scripts/ie_v2/judge_ie_v2.py` | G0 超时门、$[t_{\text{init}}, t_{\text{end}}]$ 同切片、$R_{\text{rlg}}$ 与双口径池化 NEES | 用历史只读 `ie_diag.csv` 验证 $R_{\text{ref}}=0$ 时与 $\text{NEES}_{\text{raw}}$ 解析值逐位吻合 |

---

## 8. 风险与退路

- **“原理不成立”的判定标准**：在 P0 单测与代码公式核对完全无误的前提下，若预锁运行出现以下任一结果即判对应原理不成立：(1) 重访区（$\eta < 0.15$）出现 $>0.10\text{ m}$ 双层地面且 RPE `> 1.15× C0`（单状态展平无法覆盖冻结旧体素）；(2) $\Gamma_k$ 膨胀引发稀疏段迭代失锁或 XY `> 1.10× C0`（各向同性标量膨胀不成立），或 $\sigma_{b_g}$ 正常后 $\text{NEES}_{\text{raw}}$ 仍 `> 3.0`（非白杆臂偏置主导）；(3) 动态起步频繁超时 $t_{\text{init}} > 10\text{ s}$。
- **硬停止条件与退路**：扩充开发集上**仅运行一次预锁矩阵**（仅纯代码违背规格 Bug 允许修后复跑一次）。一旦触发“原理不成立”，**立即停止在 FAST-LIO2 单状态 IESKF 上继续迭代或调参**，不消耗一次性测试集；将三轮消融与 IE-v2 证伪证据整理为 T-RO“单状态 scan-to-map IESKF 一致性边界分析”，方法层收口于解耦入图或转入子图后端立项。

---

## 需要用户决定的事项

1. **开发集扩充序列来源**：是否批准按 §6 三项特征门增补 2–3 条真实序列，并指定可用数据集路径（严禁动用已锁测试集）。
2. **M 场景 $\sigma_{b_a,0}$ 先验规格**：是否批准在新预锁中将 M 场景 `init_sigma_ba_mg` 从纯零偏稳态值 `0.51 mg` 按物理开机零偏+外参残差合量修正为 `2.5 mg`（消除螺旋段向 $b_g$ 的混叠）。
3. **初始化前输出格式与超时阈值**：确认 G0 超时门取 `10.0 s`（覆盖率 `≥ 95%`），以及 $t < t_{\text{init}}$ 期间 `trajectory.tum` 采用“不输出行（推荐）”还是“NaN 占位”。
4. **同批预锁消融项**：是否在同批矩阵中并行纳入 `IE-v2_noTheta` 与 `IE-v2_noInflate`（仅增并行槽位、零额外轮次），一次性备齐论文消融证据。
