**结论：慢跟踪部分成立。**
1. **运行期与短静置/温启动成立**：将 $(\phi_{W,xy},b_{g,xy})$ 与 LiDAR 点面增益正交解耦，仅由 IMU 积分与 B2 重力按物理 $Q_{b_g}$ 慢更新（本征时间常数 $\tau_b\approx 62\text{–}63\text{ s}\gg\tau_{\text{int}}\approx 3\text{–}4\text{ s}$），可彻底滤除共模 $\beta$ 与多代棘轮，整体删除自报 $P$ 初始化门与 $\Theta$ 冻结，且稳态误差与 IMU 等级无关。
2. **大初偏纯冷动态起步（尤接急螺旋）不成立**：现有 $Q_{b_g}$ 已处物理值，慢跟踪不能靠“调小 $Q_{b_g}$”获得；若 $t=0$ 无静置且未知开机零偏达 $200\text{–}300\text{ }^\circ/\text{h}$（如 `m300` 实测 $224\text{–}261\text{ }^\circ/\text{h}$），慢跟踪前 $40\text{ s}$ 弯曲逾 $1.5\text{ m}$，放开先验遇螺旋（$\omega_z\approx 20\text{ }^\circ/\text{s}$）则触发重力退化与比力耦合，属单状态无回环 LIO 理论不可观边界。

---

### 1. 可分性与最短时间 / 激励条件

记陀螺白噪 $\text{ARW}=N_g$（$Q_{\text{gyr}}=N_g^2$），零偏随机游走 $\text{RRW}=K_g$（$Q_{b_g}=K_g^2$；若为 OU 零偏不稳定性 $\sigma_{\text{BI}},\tau_{\text{BI}}$，则 $T\ll\tau_{\text{BI}}$ 等效 $K_g=\sigma_{\text{BI}}\sqrt{2/\tau_{\text{BI}}}$），B2 重力连续谱 $R_{g,c}=2.159\times 10^{-5}\text{ rad}^2\cdot\text{s}$（[IE_V2_FINAL2.md](file:///tmp/claude-0/s/470843203043/scratchpad/e45/ctx16/IE_V2_FINAL2.md)）。观测模型为 $z_L=\phi_W-\Theta+\beta+\nu_L$，$z_g=\phi_W+R_2(\psi)\delta b_{a,xy}/g+\nu_g$：
- **$\Theta$ 与 $\beta$ 永不可状态分离**：二者仅以 $\Theta-\beta$ 共现于 $z_L$，无回环下仅具**频谱可分性**（[T0_REPORT.md](file:///tmp/claude-0/s/470843203043/scratchpad/e45/ctx16/T0_REPORT.md) 中 $\beta$ 平稳有界、低频谱 $S_\beta(0)=\sigma_\beta^2\tau_{\text{int}}$；$v>0$ 时 $\Theta$ 含非平稳建图棘轮漂移）。
- **$b_{g,xy}$ 达目标精度 $\varepsilon_b$（需满足可观前提 $\varepsilon_b^2\gg 2N_gK_g$）的最短时间与激励**：
  1. **静止（$v=0,\dot\Theta\equiv 0$）**：纯陀螺均值完全避开 $\beta$，最短时间 $T_{\min}^{\text{IMU}}=N_g^2/\varepsilon_b^2$（$\varepsilon_b=6\text{ }^\circ/\text{h}$：M $2.25\text{ s}$，E $6.25\text{ s}$）；若经含 LiDAR 的 IESKF（$Q_\Theta=0$），受色噪 $S_\beta(0)$ 限制：
     $$T_{\min}^{\text{LiDAR}}(\varepsilon_b)\ge\max\!\left(\tau_{\text{int}},\;\frac{N_g^2}{\varepsilon_b^2},\;\left(\frac{12\,\sigma_\beta^2\,\tau_{\text{int}}}{\varepsilon_b^2}\right)^{1/3}\right)$$
     取 $\varepsilon_b=6\text{ }^\circ/\text{h}$，室外（$\sigma_\beta=0.022^\circ,\tau_{\text{int}}=3.16\text{ s}$）需 **$18.8\text{ s}$**，室内（$0.054^\circ,4.26\text{ s}$）需 **$37.7\text{ s}$**。
  2. **动态直行/缓弯（$v>0,|\omega_z|T\ll 1$）**：[T0B_REPORT.md](file:///tmp/claude-0/s/470843203043/scratchpad/e45/ctx16/T0B_REPORT.md) 证实移动时 $\dot\Theta_{\text{ratchet}}\neq 0$ 与 $b_{g,xy}$ 在 $z_L$ 中共线不可分，**唯靠重力 $z_g$ 可分**：
     $$T_{\min}^{\text{grav,str}}(\varepsilon_b)=\max\!\left(\frac{N_g^2}{\varepsilon_b^2},\;\left(\frac{12 R_{g,c}}{\varepsilon_b^2}\right)^{1/3}\right)$$
     达 $6\text{ }^\circ/\text{h}$ 需 **$67.2\text{ s}$**（达 $20\text{ }^\circ/\text{h}$ 需 $30.3\text{ s}$）。平衡 $12R_{g,c}/T^3$ 与 $K_g^2 T$ 得最优本征时间尺度 $\tau_b^*=(R_{g,c}/K_g^2)^{1/4}\approx\mathbf{62.7\text{ s}}$（M）/ **$62.1\text{ s}$**（E）$\gg\tau_{\text{int}}$。
  3. **持续转弯/螺旋（常值 $\omega_z\neq 0$，退化激励）**：因 $\delta\dot\phi_W=-R_2(\omega_z t)\delta b_{g,xy}$ 仅在世界系画半径 $\|\delta b_g\|/|\omega_z|$ 的小圆，重力信息由 $O(T^3)$ 退化为 $O(T)$：$T_{\min}^{\text{spiral}}\ge 2\omega_z^2 R_{g,c}/\varepsilon_b^2$（$\omega_z=20\text{ }^\circ/\text{s}$ 达 $6\text{ }^\circ/\text{h}$ 需 $6230\text{ s}$），且机体系比力残差 $\delta f_{xy}$ 与 $\delta b_{g,xy}$ 共线（$-\omega_z J\delta f_{xy}/g$，$1\text{ mg}\leftrightarrow 72\text{ }^\circ/\text{h}$），须靠 $\dot\omega_z\neq 0$ 或转直道解耦。

---

### 2. 慢跟踪的原则化实现与现有 $Q_{b_g}$ 核查

- **现有 $Q_{b_g}$ 与 Allan 参数一致，并非偏大**：现有 $Q_{b_g}=1.40/1.45\times 10^{-12}\text{ rad}^2/\text{s}^3$（M/E）即 $K_g=0.244/0.248\text{ (}^\circ/\text{h)}/\sqrt{\text{s}}$，预示 $230\text{ s}$ 游走仅 **$3.70/3.77\text{ }^\circ/\text{h}$**；而 [T0B_REPORT.md](file:///tmp/claude-0/s/470843203043/scratchpad/e45/ctx16/T0B_REPORT.md) 实测 `m300` $230\text{ s}$ 热漂达 $3.8\text{–}10.0\text{ }^\circ/\text{h}$（经验谱 $\approx 5.1\times 10^{-12}$），E 注入 OU（$\sigma_{\text{OU}}=3\text{ }^\circ/\text{h},\tau=300\text{ s}$）扩散率 $q_{\text{OU}}=2\sigma_{\text{OU}}^2/\tau=\mathbf{1.41\times 10^{-12}\text{ rad}^2/\text{s}^3}$。故慢跟踪**不等于改小 $Q_{b_g}$**；T0b 快污染源于 $Q_\Theta\to 0$ 时 LiDAR 旁路直驱 $b_{g,xy}$ 及大先验 $P_{b_g,0}$ 瞬态。
- **候选做法比较与最少机制**：
  1. *仅减小 $Q_{b_g}$*（否定）：违背物理热漂谱，且挡不住 $P_{b_g,0}$ 瞬态与 $v<0.05\text{ m/s}$ 时 LiDAR 注入 $\sigma_\beta/T$（如 `IE2_M` 将 `0.5 °/h` 静止均值污染至 `16.8 °/h`）。
  2. *仅置零 LiDAR 对 $b_{g,xy}$ 增益*（有缺陷）：$v\to 0$（$Q_\Theta\to 0$）时 LiDAR 将 $\hat\phi_{W,xy}$ 钳死于 $\hat\Theta$，在 Joseph 更新下抹零互协方差 $P_{b_g,\phi_W}\to 0$，导致重力对 $b_{g,xy}$ 亦失明。
  3. **Schmidt-Kalman 水平子空间正交投影（选定，最少机制）**：保持 23 维定维流形、原版 $\sigma_p^2=0.001\text{ m}^2$ 与精确 $H_L$，在点面更新中将**世界水平倾角与水平陀螺零偏 4 维增益同置零**：
     $$\tilde K_{L,\text{rot}}=(R_W^\top e_z)(e_z^\top R_W K_{L,\text{rot}}),\quad \tilde K_{L,b_{g,xy}}=0,\quad P_L^+=(I-\tilde K_L H_L)P(I-\tilde K_L H_L)^\top+\tilde K_L R_L\tilde K_L^\top$$
     （$p_W,\psi_W,v_W,b_{gz},b_a,\Theta$ 保持完整点面增益，相对配准由 $\Theta$ 吸收），随后做 B2 重力完整最优更新。此时 $(\phi_{W,xy},b_{g,xy})$ 的 $4\times 4$ 协方差对 LiDAR 严格不变，跟踪频率 $\omega_0=(Q_{b_g}/R_{g,c})^{1/4}=0.0160\text{ s}^{-1}$ 与阻尼率 $K_\phi=\sqrt{Q_{\text{gyr}}/R_{g,c}+2\omega_0^2}$ **完全由 IMU Allan 参数与 $R_{g,c}$ 决定**，零环境常数。（外挂双滤波器虽频谱等价，但破坏单流形联合协方差，不取。）
- **初值处理**：① **静止起步**（纯 IMU 判静置 $T_{\text{stat}}\ge 1.5\text{–}6\text{ s}$）：取 $\hat b_g(0)=\bar\omega_{\text{meas}}$，$P_{b_g,xy}(0)=(P_{22,\infty}+Q_{\text{gyr}}/T_{\text{stat}})I_2$（$P_{22,\infty}=K_\phi\omega_0^2 R_{g,c}$），首帧即入稳态慢跟踪；② **动态起步**：有预存/温启动零偏（残差 $\lesssim 15\text{ }^\circ/\text{h}$）置 $P_{b_g,xy}(0)=\sigma_{\text{warm}}^2 I_2$；无初值冷启动置 $\hat b_g(0)=0,\sigma_{b_g,0}=300\text{ }^\circ/\text{h}$，直道下纯重力以 $\sigma_{\phi_W}(T)=\sqrt{4R_{g,c}/T}$ 钳住倾角并渐入慢跟踪（零 $\beta$ 污染），但 $t<30\text{ s}$ 持续急螺旋不可观（明示为理论边界）。

---

### 3. 副作用与 100 m 弯曲误差界

- **开机预热漂移**：恒定漂移率 $\gamma_b$ 下稳态滞后为 $|\delta\phi_W|=|\gamma_b|/\omega_0^2$、$|\delta b_g|=K_\phi|\gamma_b|/\omega_0^2$。T0b 实测慢漂（$\le 0.043\text{ (}^\circ/\text{h)}/\text{s}$）仅致 **$0.047^\circ$ / $4.2\text{–}4.6\text{ }^\circ/\text{h}$** 滞后（$180^\circ$ 掉头地球自转翻转 $19.6\text{ }^\circ/\text{h}$ 峰值瞬态仅 $0.16^\circ$）；但若遇未在 T0b 出现的剧烈冷机温漂（如 $\sim 1\text{ (}^\circ/\text{h)}/\text{s}$，不确定项），将滞后 $\sim 1.1^\circ$，需 Allan $Q_{b_g}$ 如实反映温漂谱。
- **动态起步前 40 s 弯曲**（$v=2.5\text{ m/s},L=100\text{ m}$）：若强行锁死慢先验且初偏 $224\text{ }^\circ/\text{h}$，弯曲达 **$1.56\text{ m}$**（峰值倾角 $1.78^\circ$）；温启动（$\le 15\text{ }^\circ/\text{h}$）零偏项弯曲 **$\le 0.104\text{ m}$**；放开 $\sigma_{b_g,0}=300\text{ }^\circ/\text{h}$ 纯重力直道起步首段漂移约 **$0.3\text{–}0.5\text{ m}$**。
- **螺旋段外参与刻度误差**：解耦后 **LiDAR 外参耦合（`15–35 °/h`）对 $b_{g,xy}$ 恒为零**；IMU 内部轴偏角 $S_{xz,yz}\omega_z$、坡度 $\alpha_{\text{ramp}}$ 下的刻度投影 $s_z\omega_z\sin\alpha_{\text{ramp}}$（$5^\circ$ 坡、$100/500\text{ ppm}$ 时 M/E 约 $0.6/3.1\text{ }^\circ/\text{h}$）及 $-\omega_z J\delta b_{a,xy}/g$ 在单向螺旋期间**在机体系为直流（不按圈抵消）**，但因 $\omega_z\gg K_\phi$ 使重力零偏增益自动衰减 $K_\phi^2/(K_\phi^2+\omega_z^2)\approx 1/200$，$60\text{ s}$ 螺旋漏入 $\hat b_{g,xy}$ 不足 $10\%$，而在世界倾角中每圈（$18\text{ s}$）平均为半径 $\|\Delta b\|/|\omega_z|<0.03^\circ$ 的微圆。
- **真实坡道绝不压平**：B2 以三维 $\Delta v_W/\Delta t$ 扣除运动加速度（残差 `<0.1 mg`），且 $\hat R_W^+$ 直接入图无任何“地面水平”假设，坡度完整保留于 $p_{W,z}$。
- **稳态 100 m 弯曲界公式与数值**（$T=L_{\text{seg}}/v,\;\omega_d=\sqrt{\omega_0^2-K_\phi^2/4}$）：
  $$|\text{bend}_{z,\text{bias}}(v)|_{\text{1D-RMS}}\le L_{\text{seg}}\,\overline{\tau}_{\text{eff,slow}}(T)\,\sigma_{b_g},\quad \overline{\tau}_{\text{eff,slow}}(T)=\frac{1}{T\omega_0^2}\!\left[1-e^{-\frac{K_\phi T}{2}}\!\left(\cos\omega_d T+\frac{K_\phi}{2\omega_d}\sin\omega_d T\right)\right]$$
  稳态理论 $\sigma_{b_g,\infty}=\sqrt{K_\phi\omega_0^2 R_{g,c}}$ 为 **M `4.25 °/h`**（$K_\phi=0.0244\text{ s}^{-1}$）、**E `4.56 °/h`**（$K_\phi=0.0276\text{ s}^{-1}$）；叠加 T0b 热漂滞后总 RMS $\sigma_{b_g,\text{tot}}\approx\mathbf{5.5 / 5.8\text{ }^\circ/\text{h}}$。对应 $L_{\text{seg}}=100\text{ m}$ 切向弯曲（纯理论 / 含热漂）：
  - $v=10\text{ m/s}$（$\overline\tau_{\text{eff}}=4.60/4.55\text{ s}$）：**M `0.0095 / 0.012 m`**，**E `0.010 / 0.013 m`**；
  - $v=2.5\text{ m/s}$（$\overline\tau_{\text{eff}}=14.33/13.84\text{ s}$）：**M `0.030 / 0.038 m`**，**E `0.031 / 0.039 m`**（均 `<0.04 m`）；
  - 全速域上确界 $v^*\approx 0.86\text{ m/s}$（$\overline\tau_{\text{eff}}^*=21.7/20.3\text{ s}$）：**M `0.045 / 0.058 m`**，**E `0.045 / 0.057 m`**（弦高矢高均 `≤ 0.015 m`，M 与 E 差异 `<3%`）。

---

### 4. 基于已有数据的 3 项只读核查（路径均取自 [T0B_REPORT.md](file:///tmp/claude-0/s/470843203043/scratchpad/e45/ctx16/T0B_REPORT.md)，阈值先锁死）

1. **离线 4D 纯重力慢跟踪闭环核查**：
   - *输入*：`/mnt/sata/datasets/odyssey/{Beltway1,ParkingGarage1}/{m300,refsys}/imu.txt`、`outputs/tr/data/seed_*/Beltway1/m300/imu.txt`、`outputs/ie2/data/seed_*/Beltway1/m300/imu.txt`、`outputs/ie2/{IE2_M,IE2_PG}/rep1/trajectory.tum`、`outputs/ie_v2/t0b/t0b_results.json`、`scripts/ie3s/rlg_ref.py`。
   - *方法*：以 `trajectory.tum` 帧间速度差分与原始 IMU 构造 $W=7$ B2 重力观，按锁定 $(Q_{\text{gyr}},Q_{b_g},R_{g,xy})$ 跑无 LiDAR 的 4D $(\phi_{W,xy},b_{g,xy})$ 滤波（BW1 用静置陀螺均值初值；PG1 测 $\|\delta b_0\|=10\text{ }^\circ/\text{h}$ 稳态初值组 A 与 $\hat b_g(0)=0,\sigma_{b_g,0}=300\text{ }^\circ/\text{h}$ 冷启动组 B）。
   - *锁死阈值*：BW1-M、BW1-E（15 种子均值）与 PG1-A 须同过：$t\ge 5\text{ s}$ $\max\|e_W\|\le 0.50^\circ$、运动段 P90 `≤ 0.25°`，全程 $\|\delta b_{g,xy}\|$ P90 `≤ 12.0 °/h`（PG1 螺旋段峰值 `≤ 20.0 °/h`），$t\ge 10\text{ s}$ 百米 $|\text{bend}_z|\le 0.05\text{ m}$（任一不过则判慢跟踪不成立）；若 PG1-B 出现 $\max\|e_W\|>1.0^\circ$ 或 $|\text{bend}_z|>0.15\text{ m}$，即坐实冷螺旋起步须前置短静置/温初值。
2. **`IE3S_PG` `244 °/h` 污染源归因核查**：
   - *输入*：`outputs/ie3s/IE3S_PG/rep1/{ie_diag.csv,trajectory.tum}`、PG1 `m300/imu.txt`、`rlg_ref.py`、`t0b_results.json`。
   - *方法*：逐帧计算 PG1 `t ∈ [8, 60] s` 螺旋段 B2 重力相对 $R_{\text{rlg}}^\top g_W$ 的偏差 $\delta f_{\text{B2},xy}/g$，并与核查 1 组 B 在 `10/30 s` 的零偏误差对照 `ie_diag.csv` 的 `139.8/244.0 °/h`。
   - *锁死阈值*：5 s 滑窗均值 $\|\overline{\delta f}_{\text{B2},xy}\|_{5\text{s}}/g\le 0.15^\circ$（`2.6 mg`），且组 B 在 `30 s` 误差 `< 70 °/h`（B2 贡献 `<30%`）；超限则判 B2 核在螺旋段有偏，慢跟踪不成立。
3. **巡航段既有近似慢跟踪稳态核查**：
   - *输入*：`outputs/ie3s/{IE3S_M/rep1,IE3S_E/seed_*,IE3S_noTheta_E/seed_*}/ie_diag.csv`、`t0b_results.json`。
   - *方法*：在 `t ∈ [30, 150] s` 巡航段（$q_\Theta v$ 已压低 LiDAR 零偏增益 `<5%`）统计 `IE3S_M` 零偏真值误差及 `IE3S_E` 15 种子共模均值 $\|\mu_{\delta b}\|$。
   - *锁死阈值*：`IE3S_M` RMS `≤ 8.0 °/h`、Max `≤ 15.0 °/h`；`IE3S_E` $\text{RMS}(\|\mu_{\delta b}\|)\le 6.0\text{ }^\circ/\text{h}$ 且较 `noTheta_E` 衰减 `≥ 5×`，$\text{std}/\sigma_{\text{rep}}\in[0.7,1.4]$。

---

### 5. 对 [IE_V2_FINAL2.md](file:///tmp/claude-0/s/470843203043/scratchpad/e45/ctx16/IE_V2_FINAL2.md) 的改动清单

- **整体删除初始化门与静止重锁**：① 整体删除 §2.1 自报 $P$ 门控（$\sigma_{b_g,\text{gate}},\sigma_{\phi,\text{gate}}$）、$t<t_{\text{init}}$ 冻结 $Q_\Theta=0$、点云缓存、$F_{\text{init}}$ 重锚重建及判据 `G0`，自 $t=0$ 起按 $\hat R_W^+$ 直接入图输出；② 删除 §2.2“$v<0.05\text{ m/s}$ 令 $Q_{\Theta,k}=0$ 重锁零偏”；③ 维持删除 $\Gamma_k$、`ie_p_W` 及 `G2` 只报。
- **两项最小修改（零环境常数）**：① `T1/T4` 点面更新实施 §2 的 4 维 Schmidt-Kalman 水平增益置零与 Joseph 协方差更新，并给 $Q_{\Theta,k}$ 加纯 IMU/重力稳态柔顺底 $\big(q_\Theta\Delta s_k+2\sqrt{Q_{b_g}R_{g,c}}\Delta t_k\big)I_2$ 防长期停车锁死；② `T2` 初值改为纯 IMU 静置均值定 $\hat b_g(0)$ 与稳态先验 $P_{b_g,xy}(0)$，明示大初偏无静置急螺旋起步为理论边界。
