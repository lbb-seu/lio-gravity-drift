**相对 FINAL2 改动摘要**：废除自报 $P$ 初始化门、$\Theta$ 冻结、点云缓存/$F_{\text{init}}$ 重锚、`G0`、$Q_\Theta$ 柔顺底及替代硬门（`6 °/h`、`0.04 m` 弯曲、NEES 均降为只报诊断量），维持删 $\Gamma_k$、`ie_p_W`；改采**窄版 Schmidt-Kalman**（点面更新仅置零 $b_{g,xy}$ 与水平地球自转状态增益，Joseph 保互协方差，$\phi_W$ 完整更新）与静止纯 IMU 陀螺均值稳态先验；新增显式纬度与 2 维世界系水平自转状态 $w_{E,xy}$；增设 Newer College 差 IMU 一次性盲测。
**分析 A（IMU 等级转折点）结论**：`5 s` 停车下室外/室内转折点约 $K_g^*\approx 3.8 / 9.5\text{–}12\text{ (°/h)}/\sqrt{\text{s}}$；`m300`、车规 E 与 BMI088 类（典型值）在窄版优侧，ICM-20948 类（典型值）落入转折区；因 $K_g^*\propto\sigma_\beta^{4/3}$ 依赖不可观环境常数，无法仅凭 IMU 参数无偏切换，最稳妥默认为**全等级维持窄版**（$\tau_b$ 自动缩短使倾角误差按 $K_g^{1/4}$ 压缩至 $\le 0.12^\circ$），明示超差 IMU 诊断量 $b_g$ 增大与极低速隔离裕度下降局限。
**分析 B（PG1 动态冷启动）结论**：窄版根除 LiDAR 驱动的 `-284 °/h` 过拟合摆动，结合 `[0,8] s` 入库段纯重力收敛（`PG1-B` `10 s` 至 `27.5 °/h`）与 $w_{E,xy}$ 补偿，预测 `t≥5 s` 100 m RPE 为 **`1.04–1.13× C0`**（过 `≤1.15×` 硬门，不加特例处理）；明示无过渡段的冷机零静置急螺旋起步为单状态无回环 LIO 理论不可观边界，且 PG1 距硬门裕度较紧（`2%–10%`）。
---

# IE-v2 设计终稿（FINAL3）：FAST-LIO2 内生地图倾角通用止漂重设计

## 1. 基础与保留项

本稿基于 `ie3-simple@91266e5` 与 [IE_V2_FINAL2.md](file:///tmp/claude-0/s/470843203043/scratchpad/e45/ctx16/IE_V2_FINAL2.md) 修订，主线锁定**通用止漂**：倾角有界、无内生不稳定、100 m RPE 与 XY 不劣于 `C0`（Beltway1 `≤ 1.05×`、PG1 `≤ 1.15×`）、与 IMU 等级无关、零环境常数、不压平坡道、纯 LiDAR+IMU 无回环且实时。[IE3S_VERDICT.md](file:///tmp/claude-0/s/470843203043/scratchpad/e45/ctx16/IE3S_VERDICT.md) 原 FAIL 判定保持不变。

- **锁定前只读证据链**：[T0_REPORT.md](file:///tmp/claude-0/s/470843203043/scratchpad/e45/ctx16/T0_REPORT.md) 证伪常参 $\Gamma_k$（室内外 $c$ 比值 $3.53\text{–}4.16\times$）；[T0B_REPORT.md](file:///tmp/claude-0/s/470843203043/scratchpad/e45/ctx16/T0B_REPORT.md) 证伪自报 $P_{b_g}$ 门控（乐观 $2.6\text{–}6.4\times$，冻结 $\Theta$ 锁死 `35–56 °/h` 棘轮误差）；[T0C_REPORT.md](file:///tmp/claude-0/s/470843203043/scratchpad/e45/ctx16/T0C_REPORT.md) 与 [carbon_bgsep2.md](file:///tmp/claude-0/s/470843203043/scratchpad/e45/ctx16/carbon_bgsep2.md) 证伪 4 维置零（与 VAG 同源致隧道退化闭环及 RPE 杠杆恶化）并定位未补地球自转 $\omega_E$ 为掉头跳变主因，B2 螺旋段 5 s 偏差峰值 `0.1482° ≤ 0.15°` 通过。修订均在写码前完成。
- **沿用保留项**：① `ie/enable=false` 与 `main` 逐位一致；② B2 重力核（$W=7,\sigma_{\text{vsm}}=0.3182^\circ,R_{g,c}=2.159\times 10^{-5}\text{ rad}^2\cdot\text{s}$；扣三维 $\Delta v_W/\Delta t$ 残差 `<0.1 mg`，绝不压平坡道）及锁定 IMU 连续谱（M/E：$Q_{\text{gyr}}=1.904/5.289\times 10^{-9}\text{ rad}^2/\text{s}$，$Q_{b_g}=1.40/1.45\times 10^{-12}\text{ rad}^2/\text{s}^3$，E $Q_{b_a}=2.887\times 10^{-6}\text{ m}^2/\text{s}^5$，`acc_cov=0.25`）；③ 原版点面噪声 $\sigma_p^2=0.001\text{ m}^2$（无 $\Gamma_k$）、分段无偏 $Q_{\Theta,k}=q_\Theta\Delta s_k I_2$（$\|v_W\|\ge 0.05\text{ m/s}$，$q_\Theta=2.5\times 10^{-3}\text{ deg}^2/\text{m}$；静止为 $0$，无柔顺底）。

---

## 2. 核心改动与噪声边界

### 2.1 窄版 Schmidt-Kalman、静止纯 IMU 初值与重力系入图

- **窄版解耦（[carbon_bgsep.md](file:///tmp/claude-0/s/470843203043/scratchpad/e45/ctx16/carbon_bgsep.md), [carbon_bgsep2.md](file:///tmp/claude-0/s/470843203043/scratchpad/e45/ctx16/carbon_bgsep2.md)）**：点面与 B2 重力在扫描末**顺序更新**。记 $\Pi\in\mathbb{R}^{25\times 25}$ 为仅将 $b_{g,xy}$ 与 $w_{E,xy}$ 共 4 维对角置零的投影阵，利用 FAST-LIO2 已算信息阵 $M_L=\sigma_p^{-2}H_L^\top H_L$ 与 $S_L=(P^{-1}+M_L)^{-1}$，点面迭代步进 $\delta x_L=\Pi S_L\sigma_p^{-2}H_L^\top r_L$，收敛后以 **$25\times 25$ Joseph 形式**（单帧附加耗时 `< 3 µs`，严格实时）更新协方差，再做 B2 完整更新：
  $$P_L^+=(I-\Pi S_L M_L)P^-(I-\Pi S_L M_L)^\top+\Pi S_L M_L S_L^\top\Pi^\top$$
  该式使 $(b_{g,xy},w_{E,xy})$ 边缘方差对 LiDAR 严格不变（阻断共模 $\beta$ 污染，巡航稳态间接泄漏仅 `0.002–0.03 °/h`，$\tau_b$ 偏移 `<0.3%`），同时保留 $\phi_{W,xy}$ 完整点面增益以锁齐局部地图（`0.01–0.05°`）并维持隧道几何恢复力。
- **直接入图与初值**：删除点云缓存、`t_init`、$F_{\text{init}}$ 与 `ie_p_W`，自 $t=0$ 起按重力系 $\hat R_W^+$ 直接入图并输出 $(\hat R_W^+,\hat p_W^+)$（$p_m=p_W+R(\Theta)^\top R_W(R_{LI}p_L+t_{LI}),\;\dot p_W=R(\Theta)^\top v_W$）。$t=0$ 以 $-\bar f_0$ 定 $R_0$ 并置共模 $P_0$（$\sigma_c=3.0^\circ,\hat b_g(0)=0,\sigma_{b_g,0}=300\text{ °/h}$）；若自 $t=0$ 处于**连续未中断静止段**（纯 IMU 样本方差在 $3\sigma$ Allan 白噪内且首帧后 $\|v_W\|<0.05\text{ m/s}$，满 $1.0\text{ s}$ 确认并持续至首次运动 $T_{\text{stat}}$ 后永久锁闭），在线以纯 IMU 累积陀螺均值锚定稳态先验（1D CARE $\omega_0=(Q_{b_g}/R_{g,c})^{1/4},K_\phi=\sqrt{Q_{\text{gyr}}/R_{g,c}+2\omega_0^2},P_{22,\infty}=K_\phi\omega_0^2 R_{g,c}$，M/E 稳态 $\sqrt{P_{22,\infty}}=2.39/2.56\text{ °/h}$），消除 `IE3S_M` 起步瞬态尖峰与 LiDAR 静止污染。

### 2.2 世界系地球自转补偿（未知正北航向推导）

输入粗略配置 `ie/latitude_deg`（纬度 $\varphi$，$\Omega_E=15.041\text{ °/h}$；偏 $5^\circ$ 水平误差 $\Omega_E\sin\varphi\Delta\varphi\approx 1.0\text{ °/h}$）。FAST-LIO2 世界系 $\mathcal{W}$ 的 $+z_W$ 朝天，但初航向相对正北方位角 $\alpha_N\in(-\pi,\pi]$ 未知，$\omega_{E,W}=[\Omega_E\cos\varphi\cos\alpha_N,\;\Omega_E\cos\varphi\sin\alpha_N,\;\Omega_E\sin\varphi]^\top$ 在 $\mathcal{W}$ 系为**常向量**（$49.24^\circ\text{ N}$ 水平模长 `9.82 °/h`）。三方案对比：
1. *仅补垂直分量 $\Omega_E\sin\varphi\,e_z$（23 维，排除）*：平路 $(R_W^\top e_z)_{xy}\approx 0$，仅修航向漂移，机体系水平等效零偏 $b_{\text{sens},xy}+R_2(-\psi)\omega_{E,W,xy}$ 在每次 $180^\circ$ 掉头仍永久阶跃 $2\Omega_E\cos\varphi=19.6\text{ °/h}$，**无法解决 T0c 掉头跳变**。
2. *1 维北向角状态 $\alpha_N\in S^1$（24 维，排除）*：转向前回转罗经不可观（$b_{\text{sens}}\sim 260\text{ °/h}\gg\Omega_E$，$\sigma_{\alpha_N,0}\sim\pi$）。任取初值 $\hat\alpha_N(0)$ 先验矢量均方误差增至 $\sqrt{2}\Omega_E\cos\varphi=13.9\text{ °/h}$（反相最坏首次掉头跳变翻倍至 **`39.3 °/h`**），且 EKF 秩 1 雅可比在反相点 $\alpha_N-\hat\alpha_N=\pi$ 与真实误差严格正交（增益为零锁死）。
3. **2 维欧氏世界系水平自转常向量 $w_{E,xy}\in\mathbb{R}^2$（25 维，选定，最少有效机制）**：令 $\omega_{E,W}=[w_{E,x},w_{E,y},\Omega_E\sin\varphi]^\top,\;\dot w_{E,xy}=0,\;Q_{w_E}\equiv 0$。在 $\alpha_N\sim\text{Unif}(-\pi,\pi]$ 下最小均方误差各向同性先验为 $\hat w_{E,xy}(0)=0,\;P_{w_E}(0)=\sigma_w^2 I_2$（$\sigma_w=\Omega_E\cos\varphi/\sqrt{2}=6.94\text{ °/h}$）。右扰动姿态运动学中 $\hat\omega_{E,W}$ 交叉项精确相消：
   $$\dot R_W=R_W\big[\omega_{\text{meas}}-b_g-R_W^\top\omega_{E,W}-n_g\big]_\times,\qquad \delta\dot\phi_{\text{rot}}=-[\omega_{\text{meas}}-\hat b_g]_\times\delta\phi_{\text{rot}}-\delta b_g-\hat R_W^\top E_{xy}\delta w_{E,xy}-n_g$$
   雅可比 $-\hat R_W^\top E_{xy}$ 恒满秩无奇异（B2 窗积分同步扣 $\hat R_W^\top\hat\omega_{E,W}$）。静止初值精确给出反相关协方差：
   $$\hat b_g(t)=\bar\omega_{[0,t]}-\hat R_W^\top e_z\Omega_E\sin\varphi,\quad P_{b_{g,xy}}(t)=\left(P_{22,\infty}+\frac{Q_{\text{gyr}}}{t}+\sigma_w^2\right)I_2,\quad P_{b_{g,xy},w_E}(t)=-\sigma_w^2\hat R_{W,22}^\top$$
   **物理边界说明**：首次转向（$\Delta\psi=0$）前任何无罗盘因果滤波器均不可观 $\alpha_N$，故**首次掉头仍存在一次过渡**，但反相关先验使掉头后等效方差自 `(2.4 °/h)²` 自动张开至 $\sigma_\eta^2+4\sigma_w^2\approx(14.6\text{ °/h})^2$，将重力纠偏对称平分至 $(\Delta\hat b_g,-\Delta\hat w_E)$；经首次掉头或螺旋段（`60–90 s`）标定后 $w_{E,xy}$ 永久保持，消除后续掉头与屋顶慢速段跳变。

### 2.3 分析 A：IMU 等级转折点与原则化默认选择

记陀螺白噪 $N_g=\sqrt{Q_{\text{gyr}}}$、零偏游走 $K_g=\sqrt{Q_{b_g}}$（若以 OU 零偏不稳定性 $\sigma_{\text{BI}},\tau_{\text{BI}}$ 表征，短时等效 $K_{g,\text{eff}}=\sigma_{\text{BI}}\sqrt{2/\tau_{\text{BI}}}$ 且方差上界受 $\sigma_{\text{BI}}^2$ 截断）。
- **转折条件推导**：窄版纯重力 1D 稳态方差为 $\sigma_{b_g,\text{narrow}}^2=K_g\sqrt{R_{g,c}}\sqrt{N_g^2+2K_g\sqrt{R_{g,c}}}$。反之，放开点面零偏增益（在最有利的无棘轮停车/低速段 $Q_\Theta=0$）时，自报 $R_{L,c,\text{self}}\ll N_g^2$ 以有效带宽 $\omega_{\text{eff}}=\max(K_g/N_g,T_{\text{stop}}^{-1})$ 微分色噪 $S_\beta(\omega)=\frac{2\sigma_\beta^2\tau_{\text{int}}}{1+\omega^2\tau_{\text{int}}^2}$，积分得全增益 1D 均方误差 $\sigma_{b_g,\text{full}}^2=N_gK_g+\frac{\sigma_\beta^2\omega_{\text{eff}}^2}{1+\omega_{\text{eff}}\tau_{\text{int}}}$。故**窄版更优**当且仅当：
  $$K_g\sqrt{R_{g,c}}\sqrt{N_g^2+2K_g\sqrt{R_{g,c}}}-N_gK_g \;<\; \frac{\sigma_\beta^2\,\omega_{\text{eff}}^2}{1+\omega_{\text{eff}}\tau_{\text{int}}}$$
  按 [T0_REPORT.md](file:///tmp/claude-0/s/470843203043/scratchpad/e45/ctx16/T0_REPORT.md) 实测，常见 `5 s` 停车（$\omega_{\text{eff}}\ge 0.2\text{ s}^{-1}$）下室外（$\sigma_\beta=0.022^\circ,\tau_{\text{int}}=3.16\text{ s}$，右端 `(12.4 °/h)²`）临界 **$K_g^*\approx 3.8\text{ (°/h)}/\sqrt{\text{s}}$**（无限静置下界 `1.3`）；室内（$0.054^\circ,4.26\text{ s}$，右端 `(28.6 °/h)²`）临界 **$K_g^*\approx 9.5\text{–}12\text{ (°/h)}/\sqrt{\text{s}}$**。
- **常见 MEMS 等级定位**：① **高端工业 `m300`（实测锁定）**：$N_g=0.15\text{ °}/\sqrt{\text{h}},K_g=0.244\text{ (°/h)}/\sqrt{\text{s}}$，$\sigma_{b_g,\text{narrow}}=2.39\text{ °/h}$，深处窄版优侧；② **车规场景 E（注入锁定）**：$N_g=0.20\text{ °}/\sqrt{\text{h}},\sigma_{\text{BI}}=3\text{ °/h},\tau_{\text{BI}}=300\text{ s}$（$K_{g,\text{eff}}=0.248$），$\sigma_{b_g,\text{narrow}}=2.56\text{ °/h}$，深处窄版优侧；③ **Livox 内置 BMI088 类（典型值，需以实测 Allan 替换）**：$N_g\approx 0.84\text{ °}/\sqrt{\text{h}},\sigma_{\text{BI}}\approx 10\text{–}15\text{ °/h},\tau_{\text{BI}}\approx 100\text{ s}$（$K_{g,\text{eff}}\approx 1.4\text{–}2.1$），$\sigma_{b_g,\text{narrow}}\approx 10\text{–}13\text{ °/h}$（OU `9–11 °/h`），含 `5 s` 停车在室内外仍处窄版优侧；④ **Ouster 内置 ICM-20948 类（典型值，需以实测 Allan 替换）**：$N_g\approx 0.9\text{–}1.8\text{ °}/\sqrt{\text{h}},\sigma_{\text{BI}}\approx 20\text{–}50\text{ °/h},\tau_{\text{BI}}\approx 50\text{–}100\text{ s}$（$K_{g,\text{eff}}\approx 3\text{–}10$），$\sigma_{b_g,\text{narrow}}\approx 18\text{–}42\text{ °/h}$（OU `16–33 °/h`），**落入室外与室内转折区间内**。
- **诚实判定与默认选择**：转折点 $K_g^*\propto\sigma_\beta^{4/3}$ 强依赖不可观环境常数 $\sigma_\beta$，**数学上不存在仅由 $(N_g,K_g)$ 决定且跨环境无偏的切换准则**。最稳妥默认是**对所有 IMU 无条件维持窄版 $\tilde K_{L,b_{g,xy}}\equiv 0$**：因损失高度不对称——差 IMU 上若放开 $\tilde K_{L,b_g}\neq 0$，其大稳态 $\sqrt{P_{b_g}}\approx 25\text{–}42\text{ °/h}$ 遇动态棘轮将重演 `IE3S_PG` 式 `100–280 °/h` 摆动失稳；而维持窄版时 $\tau_b=(R_{g,c}/K_g^2)^{1/4}$ 自动缩至 `9.8–13.8 s`，稳态重力倾角误差 $\sigma_{\phi,\text{narrow}}=\sqrt{K_\phi R_{g,c}}\propto K_g^{1/4}$ 仅升至 **`0.095°–0.114°`（1D）**，步行 `1.5 m/s` 百米弯曲仅 **`0.029 m`**，主线止漂与 RPE 均安全。**明示局限**：在 $K_g\gtrsim 4\text{–}10\text{ (°/h)}/\sqrt{\text{s}}$ 差 IMU 上，只报诊断量 $b_g$ 稳态误差升至 `20–42 °/h`，且极低速（$v<0.5\text{ m/s}$）下 $N_g^2+2K_g\sqrt{R_{g,c}}$ 接近 $q_\Theta v$ 使间接耦合比 $\alpha_L/(1-\alpha_L)$ 上升。

### 2.4 分析 B：PG1 动态冷启动预期与可观性边界

- **PG1 预期 RPE**：[IE3SD_SUMMARY.md](file:///tmp/claude-0/s/470843203043/scratchpad/e45/ctx16/IE3SD_SUMMARY.md) 证实 `IE3S_PG`（`t≥5 s` RPE `0.453 m = 1.53× C0`）80%–88% 的恶化源于大 $P_{b_g}$ 下 LiDAR 驱动 $\hat b_g$ 摆动至 `-284 °/h` 拖偏 Seg 2（弯曲 `-0.390 m`），“前 `5 s` $Q_\Theta=0$”对照组抑制摆动后（尽管 [T0B_REPORT.md](file:///tmp/claude-0/s/470843203043/scratchpad/e45/ctx16/T0B_REPORT.md) 表明其仍锁入 `~35 °/h` 共模误差）RPE 即回落至 **`0.315 m`（`1.06× C0`）**。窄版下：① $\tilde K_{L,b_{g,xy}}\equiv 0$ 彻底根除 `-284 °/h` 摆动；② 参照 [T0C_REPORT.md](file:///tmp/claude-0/s/470843203043/scratchpad/e45/ctx16/T0C_REPORT.md) `PG1-B`（冷启动 `223.5 °/h` 初偏），PG1 `[0,8] s` 平缓入库段已使纯重力在 `10 s` 将误差压至 **`27.5 °/h`**（`30 s` 螺旋中段 `61–66 °/h`，`t≥5 s` $\max\|e_W\|=0.240^\circ$，`P90=0.207°`）；③ $w_{E,xy}$ 在 `[8,60] s` 螺旋段持续可观，抑制屋顶 `[100.7,163.8] s` 慢速段弯曲（由 `0.19 m` 降至约 `0.08–0.14 m`）。故预期 PG1（`t≥5 s`）100 m RPE 为 **`0.31–0.335 m`（`1.04–1.13× C0`）**。
- **处理结论与明示局限**：**不加任何冷启动特例机制**（冻结 $\Theta$ 既违规又在窄版下阻断调平）。明示两项边界：① PG1 预测上限距 `1.15×` 硬门裕度较紧（`2%–10%`）；② 若无 `[0,8] s` 过渡而在 $t=0$ 以 `200–300 °/h` 初偏直接进入持续急螺旋（$|\omega_z|\gtrsim 15\text{ °/s}$，$T_{\min}^{\text{spiral}}\propto\omega_z^2$），属单状态无回环 LIO 理论不可观边界，工程上需 `≥1.5–5 s` 静置或温启动零偏持久化。

---

## 3. 消融与预测

- **主配置 `IE-v2`（窄版 + $w_{E,xy}$）预测汇总**（口径同 `PRELOCK_IE3S`，PG1 位置/RPE 取 `t≥5 s`、倾角取 `R_rlg`）：

| 序列（配置） | 100 m RPE 比值 | Z RMSE | 运动段 tilt P90（峰值） | 诊断量：`‖δb_g,eff‖` P90 | 诊断量：100 m `\|bend_z\|` |
| --- | --- | --- | --- | --- | --- |
| **Beltway1-M** | **`0.88–0.95× C0`** | **`0.45–0.65 m`** | **`0.08–0.16°`** (`≤0.35°`) | `6–12 °/h`（巡航 RMS `5–9`） | `0.03–0.05 m` |
| **Beltway1-E (15 种子均)** | **`0.89–0.96× C0`** | **`0.60–0.80 m`** | **`0.15–0.24°`** (单种 `≤0.85°`) | `9–15 °/h`（共模 RMS `6–10`） | `0.06–0.16 m` |
| **PG1-M (`t≥5 s`)** | **`1.04–1.13× C0`** | **`0.09–0.20 m`** (`0.36–0.80×`) | **`0.14–0.25°`** (`≤0.45°`) | `45–75 °/h`（后半段 `15–25`） | `0.08–0.14 m` |
| **Newer College（盲测）** | **`0.95–1.08× C0`** | **`≤1.20 m`** (`≤0.35× C0`*) | **`0.25–0.55°`** (`t≥10s ≤1.5°`) | 只报轨迹有界无发散 | `0.04–0.10 m` |

*\*注：Newer College（Ouster 内置 ICM-20948，`latitude_deg=51.8`）以实测静态 Allan 锁定 IMU 噪声参数（其余算法参数零改动），预测长程手持序列 `C0` Z 漂移 `>3.0 m` 而 `IE-v2` 有界。*

- **唯一保留消融 `IE-v2_noTheta`**（$\Theta\equiv 0,B_\Theta=0,Q_\Theta\equiv 0$，其余同 `IE-v2`）：因点面信息强于 B2 重力 `>10^3×`，无 $\Theta$ 隔离时 $\tilde K_{L,\phi_W}\approx 1$ 仍将 $\hat R_W^+$ 锁死于含弹道偏置的旧地图持续棘轮（预测 Beltway1-M/E Z `>2.5 m`、tilt P90 `>1.0°`）。**立论预承诺**：若 `noTheta` 通过全部硬门，即刻承认“窄版零偏解耦 + 重力系直接入图”已足以止漂，撤回“内生状态 $\Theta$ 必要”主张。

---

## 4. 判据草案

严格沿用 [IE3S_VERDICT.md](file:///tmp/claude-0/s/470843203043/scratchpad/e45/ctx16/IE3S_VERDICT.md) 预锁硬门（**绝不放宽**，按用户决定 1 将 XY 同步收紧对齐），同批交错运行 `C0_main, C0_ie, VF, IE-v2, IE-v2_noTheta`：
- **P0（实现与基线门）**：25 维流形/右扰动 $\omega_E$ 雅可比差 `<1e-6`，Joseph 对称正定且 $(b_{g,xy},w_{E,xy})$ 点面步边缘方差差 `<1e-14`，`ie/enable=false` 逐位一致；同批 `C0_ie` vs `C0_main`（M 与 PG1）Z 差 `≤3.0%`、XY 差 `≤8.0%`。
- **G1（Beltway1-M）**：`Z ≤ 1.30 m`，`tilt_drift_max ≤ 1.0°`（运动段 P90 `≤ 0.25°`），`100 m RPE ≤ 1.05× C0_ie`，`XY ≤ 1.05× C0_ie`（较 IE3S `1.10×` 收紧）。
- **G2（Beltway1-E，15 种子均值）**：运动段 tilt P90 `≤ 0.60°`（单种子 `max ≤ 1.5°`），`Z ≤ 1.50 m`，`100 m RPE ≤ 1.05× C0_ie`，`XY ≤ 1.05× C0_ie`。
- **G4（PG1-M）**：$t\ge 10\text{ s}$ `max‖Δrot‖ ≤ 0.5°`（严于 IE3S `1.0°`）；`t≥5 s` 口径 `Z ≤ 1.05× C0_PG`、`100 m RPE ≤ 1.15× C0_PG`、首段 `0–100 m RPE ≤ 2.0× C0_PG`、`XY ≤ 1.15× C0_PG`；`R_rlg` 运动段 tilt P90 `≤ 0.40°`、`t≥5 s` `max|e_W| ≤ 1.5°`。
- **G5（回访双层门）**：$\eta_k<0.15$ 持续 $\ge 15\text{ s}$ 或层间重叠区，双层地面分裂厚度 `≤ 0.10 m` 且重访段 100 m RPE `≤ 1.15× C0`。
- **G_NC（Newer College 一次性盲测硬门，开发集冻结后执行）**：`P0_NC` 基线一致；无发散/NaN；`Z ≤ min(1.50 m, 0.50× C0)`（若 `C0` Z `≤3.0 m` 则 `≤ min(1.50 m, 1.05× C0)`）；Leica 6-DoF GT 运动段 tilt P90 `≤ 0.70°`、`t≥10 s` `max ≤ 2.0°`（评测前先审计 GT 姿态抖动）；`100 m RPE ≤ 1.10× C0`、`XY ≤ 1.10× C0`。
- **只报告诊断量（不作通过门）**：地固等效零偏误差 $\|\delta b_{g,\text{eff}}\|$、`t≥10 s` 100 m `|bend_z|`、双口径池化 `NEES_raw / NEES_eval` 及 $\hat w_{E,xy}$ 收敛轨迹。

---

## 5. 任务拆分（按文件）

| 任务 | 独占文件 | 核心内容 | 离线确定性检验 |
| --- | --- | --- | --- |
| **T0–T0c（已完结）** | `scripts/ie_v2/{recheck_e2_pg1_rlg,t0b_*,t0c_*}.py` | 只读复测 $c$、$P_{b_g}$ 乐观度与 4D/$\omega_E$ 审计 | 已闭环触发删 $\Gamma_k$、删初始化门、加 $\omega_E$ |
| **T1** | `include/ie_ikfom.hpp` | 25 维流形含 $w_{E,xy}$、$\omega_{E,W}$ 运动学、$25\times 25$ $\Pi$-Joseph 更新 | 雅可比 `<1e-6`；$\Pi=I$ 退化差 `<1e-12`；4D 块不变 |
| **T2** | `include/ie_imu_processing.hpp` | 必选 `latitude_deg`、静止纯 IMU 累积均值与反相关稳态先验 | $4\times 4$ $(b_g,w_E)$ 块正定（条件数 `<100`）；动态不误触 |
| **T3** | `include/ie_gravity_obs.hpp` | B2 窗旋转积分扣 $\hat R_W^\top\hat\omega_{E,W}$，中点速度投影 | 规范旋转零阶不变（`<1e-12`）；螺旋段 `<0.15°` |
| **T4** | `src/laserMapping.cpp` | 顺序执行窄版点面与 B2 更新、$\hat R_W^+$ 直接入图输出、删缓存/`Γ_k`/`ie_p_W` | `ie/enable=false` `bit_id=True`；废弃键 `ROS_FATAL` |
| **T5** | `scripts/ie_v2/judge_ie_v2.py` | IE3S 预锁硬门 + G5 + `noTheta` + `G_NC` + 诊断量只报 | 历史日志回放与 [IE3S_VERDICT.md](file:///tmp/claude-0/s/470843203043/scratchpad/e45/ctx16/IE3S_VERDICT.md) 逐位对齐 |

---

## 6. 停止规则

1. **前置核查闭环**：T0/T0b/T0c 已在编码前闭环，后续严禁引入环境噪声参数、时间冻结补丁或替代通过门。
2. **单次预锁与盲测隔离**：Odyssey 开发集**仅跑一次预锁矩阵**（除只读证实违背本稿公式的纯代码 Bug 准修一次外，严禁调参或放宽硬门）；开发集全过并冻结二进制 `sha256` 后，方准运行 Newer College 及留存测试集**一次性盲测**。
3. **“原理不成立”硬停止**（P0 通过下触发任一）：(a) 开发集违反 G1/G2/G4 任一止漂或局部精度硬门（含 PG1 冷启动 RPE `>1.15× C0`）；(b) 触发 G5 重访双层地面分裂（`>0.10 m` 且 RPE `>1.15× C0`）；(c) 开发集过门但 Newer College 盲测失败（须撤回“与 IMU 等级无关”论断，将适用域收缩至 `m300`/车规/BMI088 级）。
4. **退守路线**：若 `noTheta` 全过门则撤回“$\Theta$ 必要”论断；若触发 3(a) 或 3(b)，**永久终止 FAST-LIO2 单状态内生 IESKF 路线**（不动用盲测集），将 E1–E3、T0–T0c 与 IE 证伪链收口为可观性边界分析，工程层退守零侵入外挂 **`M-lite`**。
