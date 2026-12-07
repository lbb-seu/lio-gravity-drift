# IE-v2 设计终稿：FAST-LIO2 内生地图倾角与一致协方差重设计

## 1. 基础与保留项

IE-v2 基于 `ie3-simple` 分支提交 `91266e5` 继续开发；[ie3s_verdict_summary.md](file:///tmp/claude-0/s/470843203043/scratchpad/e45/ctx15/ie3s_verdict_summary.md) 中 IE3S 的判定结果（总判定 FAIL：`G1_tilt`、`G2_NEES`、`G4_RPE_t5` 未通过）保持不变，严禁回溯改判。

沿用 `91266e5`（[PRELOCK_IE3S.md](file:///tmp/claude-0/s/470843203043/scratchpad/e45/ctx15/PRELOCK_IE3S.md)）已验证保留项：
1. **23 维定维流形与联合更新**：状态维持 $x=(p_W,R_W,R_{LI},t_{LI},v_W,b_g,b_a,\Theta)$（不扩维，不采用 25 维漂移率/积分随机游走模型），固定重力 $g_W=[0,0,-g]^\top$，点面与重力观测在同一 IESKF 内迭代更新；`ie/enable=false` 与 `main` 逐位一致。
2. **B2 重力匹配核与 IMU 连续谱**：保留 $W=7,\sigma_{\text{vsm}}=0.3182^\circ$（单帧 $\sqrt{R_{g,xy}}=0.842^\circ$）、区间 $[t_{\text{prev\_end}},t_{\text{end}}]$ 无缝积分、`dR_head_half/dR_tail_half` 中点步进、左乘 `dR_fwd` 前传及连续门控；保留 `predict_ie` 的 `0.5` 修复与 `Q_ikfom=Q_c/dt` 规格噪声（M/E 场景 $Q_{\text{gyr}}=1.904\times 10^{-9}/5.289\times 10^{-9}\text{ rad}^2/\text{s}$，$Q_{b_g}=1.40\times 10^{-12}/1.45\times 10^{-12}\text{ rad}^2/\text{s}^3$，E 场景 $Q_{b_a}=2.887\times 10^{-6}\text{ m}^2/\text{s}^5$，`acc_cov=0.25`）。
3. **零特例初值纪律**：保留 $t=0$ 以 $-\bar f_0$ 定 $R_0$、共模先验 $P_0$、废弃起步参数 `ROS_FATAL` 启动拦截及离线闭环流控等价性门。

---

## 2. 三处改动

### 2.1 起步可观性门控初始化

- **原理**：首帧地图即首帧点云，初始倾角误差与 $\Theta_0$ 严格共模（$h_{x,L}B=0$）。物理建模上，$t < t_{\text{init}}$ 点云均配准于起步缓存的单代局部地图，不存在多代建图棘轮，故初始化完成前令 $Q_\Theta=0$，阻断动态起步时 $\Theta$ 随机游走掩蔽 $b_{g,xy}$ 可观性（[ie3sd_REPORT.md](file:///tmp/claude-0/s/470843203043/scratchpad/e45/ctx15/ie3sd_REPORT.md)）。全程运行同一 IESKF（无冻结、无时间门、无静动态分支），后验协方差达标时刻 $t_{\text{init}}$ 一次性将缓存点云旋入重力系 $\mathcal{W}$ 重建 `ikd-tree`，此前不输出位姿。
- **公式**：
  - 初值与预锚定：$P_0 = P_{\text{indep}} + B(\sigma_c^2 I_2)B^\top$（$B_{\text{rot}} = R_0^\top E_{xy}$；`no_theta=false` 时 $B_\Theta = I_2$，`true` 时 $B_\Theta=0$）；$t < t_{\text{init}}$ 时 $Q_{\Theta,k} = 0$。
  - 就绪门控（$P_{\phi_W} = E_{xy}^\top R_W P_{\text{rot}} R_W^\top E_{xy}$）：$\sqrt{\lambda_{\max}(P_{\phi_W})} \le \sigma_{\phi,\text{gate}}$ 且 $\sqrt{\lambda_{\max}(P_{b_g,xy})} \le \sigma_{b_g,\text{gate}}$。
  - $t_{\text{init}}$ 规范重锚：以 $R_c = R(\hat\Theta^+)$ 旋转缓存点云建图，$\hat p_W \leftarrow R_c\hat p_W^+,\; \hat\Theta \leftarrow 0,\; P \leftarrow F_{\text{init}}P^+ F_{\text{init}}^\top$（令 $u=R_c J_\Theta(\hat\Theta^+)\delta\Theta$，则 $\delta\Theta^{\text{new}}=E_{xy}^\top u,\; \delta\phi_{\text{rot}}^{\text{new}}=\delta\phi_{\text{rot}}-(\hat R_W^+)^\top e_z(e_z^\top u),\; \delta p_W^{\text{new}}=R_c\delta p_W$，严格保残差不变）。
  - **$\sigma_{b_g,\text{gate}}$ 误差预算推导**（由原 $72\text{ °/h}$ 收紧，纯从锁定噪声谱与弯曲门推导）：
    1. *收敛期积分倾角*：$t \ge t_{\text{init}}$ 开启 $Q_\Theta > 0$ 后，零偏残差 $\delta b_{g,0}$ 由重力连续谱 $R_{g,c} = W\sigma_{\text{vsm}}^2\Delta t_L = 0.0709\text{ deg}^2\cdot\text{s}$（$2.159\times 10^{-5}\text{ rad}^2\cdot\text{s}$）与稳态 Riccati 反馈（取 M 场景弱阻尼下界 $k_\phi = \sqrt{(Q_{\text{gyr},M}+2\sqrt{Q_{b_g,M}R_{g,c}})/R_{g,c}} = 0.0244\text{ s}^{-1},\; k_b = \sqrt{Q_{b_g,M}/R_{g,c}} = 2.55\times 10^{-4}\text{ s}^{-2}$）收敛；联合瞬态姿态增益 $1/\tau$（响应核 $g_0(\tau)=\frac{k_\phi\tau-1+e^{-k_\phi\tau}}{k_\phi^2\tau}$）与零偏总 Fisher 信息 $\mathcal{I}_{b_g}(\tau) = \frac{\tau}{q_\Theta v} + \frac{\tau^3}{12 R_{g,c}}$，在 $\tau = t - t_{\text{init}}$ 积分出倾角偏移：
    $$|\Delta\phi_W(\tau)| = \frac{g_0(\tau)}{1 + \frac{1}{2}k_b\tau^2 + \sigma_{b_g,\text{gate}}^2\left(\frac{\tau}{q_\Theta v} + \frac{\tau^3}{12 R_{g,c}}\right)}\,|\delta b_{g,0}|$$
    2. *直接入图弯曲*：按 $\hat R_W^+$ 直接入图将 $-\Delta\phi_W(s)$ 写入地图坡度（$d\delta p_{W,z}/ds = -\Delta\phi_W(s)$），在 $L_{\text{seg}}=100\text{ m}$ 段（历时 $T=L_{\text{seg}}/v$）形成垂直弯曲 $|\text{bend}_z(T)| = \frac{L_{\text{seg}}}{T}\int_0^T |\Delta\phi_W(\tau)|\,d\tau$。
    3. *预算反解*：取二维水平零偏残差均方根 $\|\delta b_{g,xy}\|_{\text{RMS}} = \sqrt{2}\,\sigma_{b_g,\text{gate}}$，对全速域 $v>0$ 取上确界（最不利 $T^*\approx 62\text{ s}$），令 $\sup_{v>0}|\text{bend}_z(v)| < 0.04\text{ m}$。解得临界值 $8.3\text{ °/h}$，保守取整锁定 **$\sigma_{b_g,\text{gate}} = 8.0\text{ °/h}$**（对应峰值倾角 $0.030^\circ$，段均等效积分时间 $\overline{\tau}_{\text{eff}}^* = 7.15\text{ s}$，$|\text{bend}_z|_{\text{2D-RMS},\sup} = 100 \times 7.15 \times \sqrt{2} \times 8.0\text{ °/h} = 0.0392\text{ m} < 0.04\text{ m}$；$15\text{ °/h}$ 下达 $0.0557\text{ m}$ 超限，故以推导值 $8.0\text{ °/h}$ 为准）。$Q_\Theta=0$ 下收敛耗时 $5.7\text{–}8.4\text{ s} \le 10.0\text{ s}$。
- **参数及其来源**：$\sigma_c=3.0^\circ$（$0.5\text{ m/s}^2/g$）、$\sigma_{xy}=0.1^\circ$、$\sigma_{\Theta,\text{indep}}^2=10^{-10}\text{ rad}^2$、$\sigma_{b_g,0}=300\text{ °/h}$ 沿用 `PRELOCK_IE3S`；**$\sigma_{b_a,0}$ 按规格锁定为 M 场景 `0.51 mg`、E 场景 $\sqrt{0.51^2+18+9}=5.196\text{ mg}$**（[ie2c_REPORT.md](file:///tmp/claude-0/s/470843203043/scratchpad/e45/ctx15/ie2c_REPORT.md)）；$\sigma_{\phi,\text{gate}}=\sqrt{(0.35^\circ)^2+(\sigma_{b_a,0}/g)^2}$（M 为 $0.351^\circ$，E 为 $0.459^\circ$）；$\sigma_{b_g,\text{gate}}=8.0\text{ °/h}$（误差预算导出）。

### 2.2 重力系直接入图与无偏随机游走 $\Theta$

- **原理**：按 $\hat\theta_W-\hat\Theta$ 入图（$\alpha=0$）致弹道偏置 $\mu_\beta$ 无界棘轮（[e3-drift-law/REPORT.md](file:///tmp/claude-0/s/470843203043/scratchpad/e45/ctx15/e3-drift-law/REPORT.md)），限速展平（$\alpha\approx 0.015$）删开环积分后留 $\frac{1-\alpha}{\alpha}R\mu_\beta$ 米级 Z 滞后；OU 衰减则人为设 $\sim 0.2^\circ$ 上限，有偏回拉旧体素与未解耦 $b_a$ 静差。$t \ge t_{\text{init}}$ 改为按重力系姿态 $\hat R_W^+$ 直接入图（$\alpha=1 \Rightarrow \frac{1-\alpha}{\alpha}\mu_\beta\equiv 0$），直接输出 $p_W$ 并删除开环累加 `ie_p_W`；$\Theta$ 采用无偏随机游走（删除 OU 衰减），无偏吸收重访冻结旧体素（$\eta_k\to 0$）与直道 $b_a$ 静差，由重力观 $\theta_W$ 与 LiDAR 观 $\theta_W-\Theta$ 保证后验有界（$\sigma_\Theta\approx 0.04^\circ\text{–}0.09^\circ$）。
- **公式**：
  - 入图与输出（$t \ge t_{\text{init}}$）：$p_{w,\text{ins}} = \hat p_W^+ + \hat R_W^+(\hat R_{LI}^+ p_L + \hat t_{LI}^+)$；直接输出 $(\hat R_W^+, \hat p_W^+)$。
  - 配准与运动学：$p_m = p_W + R(\Theta)^\top R_W(R_{LI}p_L + t_{LI})$，$\dot p_W = R(\Theta)^\top v_W$；B2 中点速度按 $R_{M,\text{mid}} = R(\Theta_{\text{mid}})^\top R_{W,\text{mid}}$ 投影。
  - $\Theta$ 过程：$\Theta_{k|k-1}=\Theta_{k-1}$；$t \ge t_{\text{init}}$ 且 $\|v_W\| \ge 0.05\text{ m/s}$ 时 $Q_{\Theta,k} = q_\Theta\Delta s_k I_2$，否则 $Q_{\Theta,k}=0$。
- **参数及其来源**：零新增参数；$q_\Theta = 2.5\times 10^{-3}\text{ deg}^2/\text{m}$（$7.6154\times 10^{-7}\text{ rad}^2/\text{m}$）沿用 [ie1_verdict_summary.md](file:///tmp/claude-0/s/470843203043/scratchpad/e45/ctx15/ie1_verdict_summary.md) 已锁值（$10\text{ m/s}$ 巡航时 $q_\Theta v$ 相对陀螺与零偏功率保持 $\ge 10\times$ 隔离裕度：M 为 $1402\times$、E 为 $31\times$）；静止阈值 $0.05\text{ m/s}$ 沿用 IE-1。

### 2.3 LiDAR 点面残差时空相关噪声膨胀

- **原理**：据 [e2-common-mode/REPORT.md](file:///tmp/claude-0/s/470843203043/scratchpad/e45/ctx15/e2-common-mode/REPORT.md) 定理 T1′，点面残差兼具帧内空间共模 $1+c N_k$ 与跨帧相关 $\tau_{\text{int}}$（$\sigma_\beta\approx 0.02^\circ$），独立白噪声假设高估倾角信息百倍并压塌 $P_{\text{rot}},P_{b_g}$。无记忆 IESKF 按 $\Gamma_k$ 膨胀 $R_{\text{lidar},k}$，使窗口累积信息对齐独立率 $1/\tau_{\text{int}}$。
- **公式**：
  $$R_{\text{lidar},k} = \Gamma_k\sigma_p^2 I_{N_k}, \qquad \Gamma_k = (1 + c N_{k,0})\max\!\left(1,\; \frac{\tau_{\text{int}}}{\Delta t_{L,k}}\right)$$
  保持平面门限 `0.1 m`、`LASER_POINT_COV` $=\sigma_p^2$ 与 $W_g=\sqrt{\sigma_p^2/R_g}$ 不变；第 0 次内迭代锁 $N_{k,0}$，将 $(r_L, H_L)$ 同乘 $1/\sqrt{\Gamma_k}$，确保 Gauss-Newton 单调收敛。
- **参数及其来源**：$\sigma_p^2=0.001\text{ m}^2$（原版底噪），$\Delta t_{L,k}$ 为帧间真实时间差；Beltway1 实测基准为 $c=1.0\times 10^{-3},\; \tau_{\text{int}}=3.0\text{ s}$。**锁定前须以零参数纯 RLG 参考 `R_rlg`（[ie3d_REPORT.md](file:///tmp/claude-0/s/470843203043/scratchpad/e45/ctx15/ie3d_REPORT.md)，精度 $0.033^\circ$）完成 PG1 只读 E2 复测**：要求 $(c_{\text{PG1}},\tau_{\text{int,PG1}})$ 相对 Beltway1 比值均在 $[1/3, 3]\times$ 内，通过后锁几何均值，否则硬停止。

---

## 3. 消融与预测

- **主配置 `IE-v2` 预测**：(1) **PG1-M（`R_rlg`，$t\ge t_{\text{init}}$）**：100 m RPE `≤ 1.10× C0`，Seg 2 `|bend_z| < 0.04 m`，Z `≤ 0.12 m`；(2) **Beltway1-M**：收敛后 $\max|e_W|\le 0.40^\circ$，Z `0.50–0.75 m`，RPE `≤ 1.05× C0`，$\text{NEES}_{\text{raw}}$ 中位数入 `[0.5, 1.8]`；(3) **Beltway1-E（15 种子）**：Z 均值 `≤ 0.85 m`，`NEES_bg ≤ 1.8`，池化 $\text{NEES}_{\text{eval}} \le 2.0$。
- **必做消融 `IE-v2_noTheta`**（$\Theta\equiv 0, B_\Theta=0, Q_\Theta\equiv 0$，保留门控初始化、直接输出 $p_W$ 与 $\Gamma_k$）：
  - *事先预测*：$3\text{ s}$ 窗内膨胀后 LiDAR（$\sigma_\beta\approx 0.02^\circ$）信息仍为重力（$0.154^\circ$）的 $59\times$，且 $\Gamma_k$ 不消除占漂移 $70\%\text{–}97\%$ 的弹道偏置 $\mu_\beta$，预测仍棘轮：Beltway1-M Z `> 2.5 m` 且 $\text{NEES}_{\text{raw}} > 30$。
  - *立论预承诺*：若 `noTheta` 同时通过全部精度门与 NEES 门，事前承认真正解耦机制是 $\Gamma_k$ 而非 $\Theta$，T-RO 核心论点切换为“诚实的跨帧相关 LiDAR 噪声模型消除可观性饥饿”，绝不事后改口。
- **必做消融 `IE-v2_noInflate`**（$\Gamma_k\equiv 1$，保留门控初始化、直接入图与无偏随机游走 $\Theta$）：
  - *事先预测*：高程仍受控（Beltway1-M/E Z `≤ 0.85 m`），但信息高估压塌协方差并使 $t_{\text{init}}$ 过早触发，预测 $\text{NEES}_{\text{raw}} > 2.0$ 或 E 场景 `NEES_bg > 2.5`。
  - *立论预承诺*：若 `noInflate` 全面通过 G0 诚实性与 G2 双口径 NEES 门，事前承认去冻结门控与 B2 已足以恢复一致性，撤回“$\Gamma_k$ 膨胀为一致性必要条件”的主张。

---

## 4. 判据草案

仅用于新预锁（不回溯，不放宽门限）；同批交错运行 `C0_main, C0_ie, VF, IE-v2, IE-v2_noTheta, IE-v2_noInflate`。
- **P0（实现与基线门）**：流形/观测/$F_{\text{init}}$ 雅可比差 `< 1e-6`，重锚残差差 `< 1e-12`，$P_0$ 条件数 `< 1e11` 且 `no_theta=false` 时 $\|h_{x,L}B\|_\infty < 10^{-9}$，`ie/enable=false` 逐位一致；同批 `C0_ie` vs `C0_main` Z 差 `≤ 3%`、XY 差 `≤ 8%`。
- **G0（初始化与诚实性门）**：单次 $t_{\text{init}}-t_0 \le 10.0\text{ s}$ 且有效覆盖率 `≥ 95%`（否则 FAIL），全方法同取 $[t_{\text{init}}, t_{\text{end}}]$ 切片；逐次报告 $t_{\text{init}}-t_0$、$\|e_W(t_{\text{init}})\|/\sqrt{\lambda_{\max}(P_{\phi_W}(t_{\text{init}}))}$ 与二维 $\text{NEES}_{\text{init}}$（PG1 用 `R_rlg`）。
- **G1 / G4（收敛后精度门）**：室外用冻结 $\Delta R_{\text{eval}}$，PG1 姿态用 `R_rlg`。$\max|e_W|$：Beltway1-M `≤ 1.0°`、PG1-M 及 E 单种子 `≤ 1.5°`；运动段 P90：Beltway1-M `≤ 0.25°`、PG1-M `≤ 0.40°`、E 均值 `≤ 0.60°`。位置与几何：Beltway1-M Z `≤ 1.30 m`、XY `≤ 1.10× C0`、RPE `≤ 1.05× C0`；E 均值 Z `≤ 1.50 m`、RPE `≤ 1.05× C0`；PG1-M Z `≤ 1.05× C0`、100 m RPE `≤ 1.15× C0`、首段 RPE `≤ 2.0× C0`、$t\ge 10\text{ s}$ $\max\|\Delta\text{rot}\|\le 0.5^\circ$。
- **G2（双口径池化 NEES 门）**：在 $t \ge \max(t_{\text{init}}+20\text{ s}, 30\text{ s})$ 运动段（$v\ge 0.5\text{ m/s}$）同报 $\text{NEES}_{\text{raw}}$ 与含 $R_{\text{ref}}=(0.033^\circ)^2 I_2$ 的 $\text{NEES}_{\text{eval}}$；M 池化要求 $\text{NEES}_{\text{eval}}\in[0.4,2.0]$ 且 $\text{NEES}_{\text{raw}}\in[0.4,2.5]$；E（15 种子分块自助法）要求池化 $\text{NEES}_{\text{eval}}$ 中位数均值 $\in[0.5,2.0]$。
- **G5（回访双层判据）**：重访区（新点入图率 $\eta_k < 0.15$ 持续 $\ge 15\text{ s}$ 或层间重叠区）同时考核两层：① **地图几何层**——重叠体素新旧点云法向双层地面分裂厚度 `≤ 0.10 m`；② **轨迹精度层**——重访段 100 m RPE `≤ 1.15× C0`。

---

## 5. 任务拆分（按文件）

| 任务 | 独占文件 | 核心内容 | 离线确定性检验 |
| --- | --- | --- | --- |
| **T0** | `scripts/ie_v2/recheck_e2_pg1_rlg.py` | 以 `R_rlg` 在 PG1 只读复测 $(c,\tau_{\text{int}})$ | 比值在 `[1/3, 3]×` 内后锁几何均值 |
| **T1** | `include/ie_ikfom.hpp` | $\dot p_W=R(\Theta)^\top v_W$、分段无偏 $Q_{\Theta,k}$、$F_{\text{init}}$ | 流形恒等式；雅可比差 `<1e-6`；重锚残差差 `<1e-12` |
| **T2** | `include/ie_imu_processing.hpp`, `include/ie_lidar_cov.hpp` | 兼容 `no_theta` 的 $P_0$、`8.0 °/h` 门控、$\Gamma_k$ 缩放 | $P_0$ 正定与 $\|h_{x,L}B\|_\infty<10^{-9}$；$H^\top R^{-1}H$ 恒等 |
| **T3** | `include/ie_gravity_obs.hpp` | 保留 `91266e5` B2 核，中点速度按 $R(\Theta_{\text{mid}})^\top R_{W,\text{mid}}$ 投影 | 常值规范旋转下 $z_k$ 零阶不变（`<1e-12`）；B2 `<0.1 mg` |
| **T4** | `src/laserMapping.cpp` | 锁 $N_{k,0}$、缓存点云 $t_{\text{init}}$ 旋入建图、按 $\hat R_W^+$ 入图、删 `ie_p_W` | `ie/enable=false` 与 `main` `bit_id=True`；废弃键拦截 |
| **T5** | `scripts/ie_v2/judge_ie_v2.py` | G0 审计、同切片、`R_rlg`、双口径 NEES、回访双层与双消融 | 历史只读日志核验 $R_{\text{ref}}=0$ 时与 $\text{NEES}_{\text{raw}}$ 逐位一致 |

---

## 6. 停止规则

1. **前置硬停止（T0）**：PG1 `R_rlg` 只读复测的 $(c,\tau_{\text{int}})$ 若任一超出 Beltway1 基准的 `[1/3, 3]×`，判常参 $\Gamma_k$ 不普适，**立即硬停止，不进入编码**。
2. **单次预锁纪律**：开发集**仅跑一次预锁矩阵**，严禁放宽门限或事后调参；仅经只读诊断证实纯属违背锁定规格的代码 Bug 准修后重跑一次；全过方冻结进入一次性测试集。
3. **“原理不成立”判据**（P0 无误下触发任一即成立）：(a) **回访双层判据触发**：$\eta_k < 0.15$ 重访区同时出现 `> 0.10 m` 双层地面分裂且重访段 RPE `> 1.15× C0`（单状态直接入图不成立）；(b) **常参 $\Gamma_k$ 失效**：T0 超 `[1/3, 3]×`，或致稀疏段失锁 / XY `> 1.10× C0`，或 $\sigma_{b_g}$ 收敛后 $\text{NEES}_{\text{raw}} > 3.0$；(c) **门控初始化失效**：G0 超时 $t_{\text{init}}-t_0 > 10.0\text{ s}$ 或 $\text{NEES}_{\text{init}}$ 严重失真。
4. **退守方案 `M-lite`**：触发“原理不成立”即**永久终止 FAST-LIO2 单状态内生 IESKF 迭代**，绝不动用测试集；将 E1–E3 与四轮 IE 证伪链收口为 T-RO“单状态 scan-to-map IESKF 一致性边界分析”，方法层退守架构无关外挂方案 **`M-lite`**（[map-gauge-drift.md](file:///tmp/claude-0/s/470843203043/scratchpad/e45/ctx15/map-gauge-drift.md)：保持 LIO 内部零改动，以开机调平 + 2.5–3 s 窗口 T3 规范不变重力核估计 $\hat\theta$，仅在入图钩子 `map_incremental` 施加绕机体小旋转 $\delta=(\Delta s_k/L_0)\hat\theta$，删除 MAP 融合与信赖域）。
