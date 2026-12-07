**结论 1**：属 [IE_V2_FINAL31.md](file:///tmp/claude-0/s/470843203043/scratchpad/e45/ctx16/IE_V2_FINAL31.md) 设计缺陷，实现未偏离规格；[iev2_esekfom.diff](file:///tmp/claude-0/s/470843203043/scratchpad/e45/ctx16/iev2_esekfom.diff) §5.1 改为 $\exp(-\delta\phi)$ 保世界系协方差正交不变，与欧氏 $\Theta$ 一致，审核正确。
**结论 2**：静止起步不该施加动态先验 $\sigma_c=3^\circ$；应在 [iev2_imuproc.diff](file:///tmp/claude-0/s/470843203043/scratchpad/e45/ctx16/iev2_imuproc.diff) 用 `IMU_init` 首帧 IMU 窗在 $t=0$ 判静，静止取 $\sigma_{c,\text{stat}}=\sqrt{\sigma_{xy}^2+(\sigma_{b_a,0}/g)^2}$，并将判静改为纯 IMU。
**结论 3**：修复零新增参数、无冻结补丁，消除 BW1 `1.42°` 瞬态并恢复 $\kappa=1$；PG1 温启动路径逐位不变，T0e S4 结论不受影响。

### 1. 根因判断与 §5.1 审核
[IEV2_IMPL_REPORT.md](file:///tmp/claude-0/s/470843203043/scratchpad/e45/ctx16/IEV2_IMPL_REPORT.md) 单测（两步 IEKF 差 `2.0e-15`）证实实现忠于规格，属 FINAL3.1 设计缺陷：
- **$\Theta=0$ 初时刻**：$B_{\text{rot}}=R_W^\top E_{xy},B_\Theta=I_2$。$R_W$ 仅含偏航（实对任意 $R_W\in SO(3)$ 均成立）时，$\Pi_{\text{tilt},\text{rot}}=I_3-u_z u_z^\top=R_W^\top E_{xy}E_{xy}^\top R_W$，满足 $\Pi_{\text{tilt}}B=B,\Pi_{\text{nav}}B=0$，**$B$ 完全落在 $\Pi_{\text{tilt}}$ 中**，且 $H_L(0)B=0$、$\tilde P B=P_0 B$。
- **$\hat\Theta\neq 0$ 时 $\tilde P$ 破坏 $h\cdot B=0$**：因 $[e_x,e_y]=e_z\neq 0$（$SO(3)$ 无二维子群），在 $\hat\alpha=E_{xy}\hat\Theta\neq 0$ 处线性化 $R(\Theta)^\top R_W p_b$ 得 $J_l(\hat\alpha)E_{xy}=E_{xy}+\frac{1}{2}e_z[-\hat\Theta_y,\hat\Theta_x]+O(\|\hat\Theta\|^2)$，真实零空间基 $B(\hat\Theta)$ 须含世界偏航分量 $\delta\phi_{W,z}=\frac{1}{2}(-\hat\Theta_y\delta\Theta_x+\hat\Theta_x\delta\Theta_y)\in\Pi_{\text{nav}}$。$\tilde P$ 置零 `P[rot_z,(rot_xy,Θ)]` 将大方差锁死在 $B(0)$，致 $H_L(\hat\Theta)B(0)\neq 0$；无条件 $\sigma_c=3^\circ$ 使 $P_B/P_\psi\approx 2.7\times 10^6$，IEKF 内循环跨轴增益 $\gamma\approx\frac{P_B}{2(P_\psi+R_{L,\psi})}\sim 6\times 10^5\text{ rad}^{-1}$ 自举放大微弱偏航残差，在 `k=1` 激出 `1.42°` 跳变并压塌正交轴 `P_22`，经 $\hat R_W^+$ 入图产生 `0.057 m/s` 假速度锁死判静。
- **§5.1 正确**：原 $J_r(\delta\phi)$ 在世界系为 $I+\frac{1}{2}[\Delta\phi_W]_\times$，与欧氏 $\Theta$ 的 $I_2$ 平移不对称，高条件数下扭曲共模零空间；$\exp(-\delta\phi)$ 满足 $R_{\text{cur}}\exp(-\delta\phi)R_{\text{prop}}^\top=I$，等价于世界系切空间恒等重置。

### 2. 静止起步 $\sigma_c=3^\circ$ 与 $t=0$ 可判性
**不该施加**。$\sigma_c$ 由起步比力调平不确定度决定：$\sigma_c^2=(\sigma_{a_{\text{kin}},xy}^2+\sigma_{b_a,0}^2+\sigma_{\bar n_a,xy}^2)/g^2$，$3^\circ$ 源于动态未知加速度 $\le 0.5\text{ m/s}^2$。静止时 $a_{\text{kin}}=0$，原理上应取静态调平与加计零偏合成 $\sigma_{c,\text{stat}}=\sqrt{\sigma_{xy}^2+(\sigma_{b_a,0}/g)^2}$（M `0.104°`、E `0.314°`），动态才取 $3^\circ$。单采样瞬时无方差不可判，但滤波器建图起点（$t=0$ 构造 $R_0,P_0$）前 `IMU_init` 本就先累积首帧约 `0.1–0.3 s`（`≥20` 样本）IMU 数据，无需新增等待即可在 $t=0$ 做出判断。

### 3. 最少机制的原则化修复与影响
仅改 `ie_imu_processing.hpp` 两处（零新参数、零环境常数、无时间冻结）：
1. **$t=0$ 条件化 $\sigma_c$**：`IMU_init_ie` 通过纯 IMU 判静（且非 `cold_start`）时传 $\sigma_{c,\text{stat}}$ 入 `ie_build_init_P`，否则传 $3^\circ$。此时 $P_B/P_\psi$ 降 $10^2\text{–}10^3$ 倍，$\gamma|r_\psi|\ll 1$，根除 `1.42°` 瞬态与 `P_22` 压缩。
2. **纯 IMU 判静**：以三轴陀螺标准差 $\le 3\sqrt{Q_{\text{gyr}}f_s}$（附 $\|\bar\omega\|\le 3\sigma_{b_g,\text{cold}}+\Omega_E$）且 $|\|\bar f\|-g|\le 3\sqrt{\sigma_{b_a,0}^2+g^2 R_{g,c}/\Delta t}$ 替代 `updateStaticStartup` 的 LIO 速度门（勿用膨胀噪声 `acc_cov=0.25`；$Q_\Theta$ 的 $\|v_W\|$ 门不变）。
- **影响**：**PG1 温启动**首帧即因动态陀螺锁死（$\sigma_c=3^\circ,\kappa=0$），路径**逐位不变**；**T0e S4** 在 PG1 无变化，在 BW1 其 13D 常雅可比回放本无 BCH 耦合且已按 $\kappa=1$ 计，修复使 C++ 实跑与 S4 对齐，结论不变。

### 4. 纯 IMU 静止判定评估与已知盲区
**更符合原理**：用后验 LIO 位移反控先验重置构成“估计器瞬态污染自身先验”的闭环；且 $\kappa=1$ 观测 $z_{\text{stat}}$ 与静态调平的物理前提本就是 $\omega=0,a_{\text{kin}}=0$，应由纯惯性量直接检验。
- **已知盲区**：① **无振动匀速直线运动**（$v\neq 0,\omega=0,a_{\text{kin}}=0$）：伽利略不变性下不可分辨，但此时 $\omega=0,a_{\text{kin}}=0$ 恰成立，不破坏 $z_{\text{stat}}$ 与 $\sigma_{c,\text{stat}}$（仅不可用于置零 $\hat v_W$）；② **无角振动的平稳水平匀加速**（主盲区）：$a_h\perp g$ 时 $\|\bar f\|=\sqrt{g^2+a_h^2}\approx g+\frac{a_h^2}{2g}$ 二阶不敏感（$0.5\text{ m/s}^2$ 致 $2.9^\circ$ 倾角偏差而模长仅增 `1.3 mg`，低于零偏与重力常数容差），实靠运动伴随的角振动由陀螺门拦截；③ **冷零偏（$\lesssim 300\text{ °/h}$）内的无振动匀速微转**（标准差仅测 $\dot\omega$）。
