# IE-v3「子图倾角克隆」设计草案红队审核（Reviewer 2）

## 一、§6 六个重点问题逐条推导与裁定
1. **Q1 停车杠杆物理自洽性与零参数消除 ——【错误】（草案未消除环 1，且该杠杆与 R1 自相矛盾）**
   - **推导**：记共模 $B=\frac{1}{2}(\delta\phi_{xy}+\delta\vartheta_s)$、差模 $D=\delta\phi_{xy}-\delta\vartheta_s$，恒有 $P_{BD}=\frac{1}{2}(P_{\phi\phi}-P_{\vartheta\vartheta})$。LiDAR 更新（含 R1：$K_{b_g,xy}=0$）将 $P_{BD},P_{DD}$ 同乘 $\gamma=\frac{R_L}{P_{DD}^-+R_L}$，完全不衰减 $\mathrm{reg}=P_{BD}P_{DD}^{-1}$；停车时 $Q_s=0$，克隆继承 $P_{\vartheta_s b}=P_{\phi b}>0$，传播步持续向分子注入 $\Delta t\,P_{\phi b}^+$ 而分母坍缩，准稳态仍达 $\mathrm{reg}\approx\frac{\Delta t\,P_{\phi b}^++\frac{1}{2}(\Delta t^2 P_{bb}+Q_\phi)}{2\Delta t\,P_{Db}^++\Delta t^2 P_{bb}+Q_\phi}\approx +24$。路口车流遮挡等时变相关偏差 $\Delta\beta$（$\sigma_\beta=0.02\text{--}0.05^\circ$）在 $\sim 1\text{ s}$ 内仍会被放大为共模跳变 $\Delta\hat{\vartheta}\approx\mathrm{reg}\cdot\Delta\beta$（达 $0.5\text{--}1.2^\circ$）。
   - **自洽性与根治**：该杠杆靠「差模漂移归因于 $\delta b_g$ 再反推历史共模」产生，与 R1（认定短时差模受 $\beta$ 污染故禁更 $b_{g,xy}$）逻辑矛盾。**零参数修法**：在 LiDAR 步 $\tilde{P}$ 中对水平零偏与地球自转 $\nu=(b_{g,\perp},w_{E,xy})$ 取 Schur 补条件协方差 $\tilde{P}_{AA}=P_{AA}^--P_{A\nu}^-(P_{\nu\nu}^-)^{-1}P_{\nu A}^-$ 求增益 $K$，再用 Joseph 更新真 $P$（见 §三.2）。
2. **Q2 开放子图近似误差界与零参数改进 ——【错误】（零过程噪声下仍不精确，长停车将复活环 2）**
   - **反例与误差界**：精确误差为 $\delta\phi_{e,xy}=c(e)+\delta\phi_{k,xy}+\int_{\tau_e}^{t_k}E_{xy}^T\hat{R}_W(\delta b_g+w_g)dt$。反例：设写入帧 $\delta\phi_e=0$，但 $\delta b_{g,x}=20^\circ/\text{h}$；停车 $180\text{ s}$ 期间陀螺传播每步漂 $+0.0056^\circ/\text{s}$，旧子图与 B2 更新每步拉回 $-0.0056^\circ/\text{s}$ 使 $\delta\phi_k\equiv 0$，但只计更新步的 $c(e)$ 单向积出 **$-1.0^\circ$**！这会扭曲开放子图污染 $\hat{p}_z$，且起步关闭时将 $-1.0^\circ$ 冻结进 $P_{DD}=0$ 的新克隆，直接引爆环 2。误差界为 $\|\delta b_{g,xy}\|T_{\text{open}}+\sqrt{Q_{\text{gyr}}T_{\text{open}}}$（$3\text{ min}$ 达 $0.75\text{--}1.5^\circ$）。
   - **零参数修法**：直接复用 §5 保留的 **C3 静止门**，入静时立即关闭并克隆非空开放子图（静止期不再新开子图），将 $T_{\text{open}}$ 锁在行驶态 $L_s/v\approx 1\text{--}4\text{ s}$（误差 $<0.03^\circ$），每次停车至多增 1 个克隆；并在 $c(e)$ 中补入零偏更新回溯项 $(\int_{\tau_e}^t E_{xy}^T\hat{R}_W d\tau)\Delta\hat{b}_g^+$。
3. **Q3 防棘轮有界论证与 $q_\Theta\Delta s$ 对比 ——【错误】（现草案因冻结锚点与独立 $Q_s$ 无法防棘轮）**
   - **有界条件**：现草案独立冻结锚点会锁死 $\delta\vartheta_s\to 0$（见 §二.1）；**仅在改为链式锚点后**，$H_{\text{LiDAR}}$ 观测纯差模 $\delta\phi_{xy}-\delta\vartheta_s$，新克隆仅复制受 B2 约束的 $\phi$，$(\delta\phi_{xy},\delta b_{g,xy})$ 对 IMU+B2 一致完全可观，稳态协方差由 $(Q_{\text{gyr}},Q_{bg},R_{B2})$ 的 Riccati 方程唯一上界锁定，消除 IE-v2 单一 $\Theta$ 的名义不一致偏置。
   - **对角 $Q_s$ 崩溃证明**：对视野内 $m\approx D/L_s$ 个克隆加**独立对角** $Q_s=q_\Theta\Delta s_k I_2$，多子图融合等效信息量 $\mathcal{I}_{\text{eff}}\approx\sum_{j=1}^m(q_\Theta jL_s)^{-1}\approx\frac{\ln(D/L_s)}{q_\Theta L_s}\xrightarrow{L_s\to 0}\infty$（等效 $Q\to 0$，棘轮回归，$20\text{ m}/10\text{ m}$ 收敛检验必败）。$\beta_k$ 是当前帧公共配准偏差，须改为**全克隆秩-1 共模注入** $Q_{\text{clones}}=(\mathbf{1}_{N_c}\mathbf{1}_{N_c}^T)\otimes(q_\Theta\Delta s_k I_2)$，单步松弛恒为 $q_\Theta\Delta s_k$，对 $L_s\to 0$ 严格不变。
4. **Q4 删除 $G(\hat{\Theta})/T_j$ 的耦合误差 ——【有条件成立】（可删除，二阶泄漏远小于 $\sigma_\beta$）**
   - **推导**：由 $\mathrm{J}_l^{-1}(E_{xy}\hat{\vartheta}_s)=I-\frac{1}{2}[E_{xy}\hat{\vartheta}_s]_\times+O(\|\hat{\vartheta}_s\|^2)$，起步 $\|\hat{\vartheta}_s\|=1^\circ$（$0.0175\text{ rad}$）时，倾角修正 $\Delta\vartheta\le 1^\circ$ 向偏航泄漏 $\le 0.0087^\circ$；单步偏航修正 $0.2^\circ$ 向倾角泄漏仅 $0.0017^\circ\ll\sigma_\beta$，收敛后新克隆 $\|\hat{\vartheta}_s\|\sim 0.05^\circ$。只要保持按 $\hat{R}_W$ 写入（无大角度地图卷曲）即可删除。
5. **Q5 R2 子空间解耦是否仍必要 ——【成立】（仍必要，但须先消除共模对平移的杠杆耦合）**
   - **推导**：IMU 机动传播在 $P^-$ 中建立真实 $P_{\phi_{xy},\phi_z},P_{\phi_{xy},p}\neq 0$ 并随克隆复制进 $P_{\vartheta_s,\phi_z}$；无 R2 时走廊偏航偏差 $\beta_z$ 会直接泵入 $(\delta\phi_{xy},\delta\vartheta_{1:N_c})$ 的共模方向。但现草案杠杆项含 $\delta\vartheta_s\times(\hat{p}_k-\hat{p}_s)$，与 R2 置 $\tilde{P}_{\text{tilt},p}=0$ 冲突（百米杠杆以 $\sigma_{p_z}/100\text{ m}\approx 0.03^\circ$ 锁死 $\delta\vartheta_s$），须配链式锚点。
6. **Q6 遗漏的结构性失效问题 ——【错误】（草案遗漏 4 处结构缺陷）**
   - ① **多锚点百叶窗断层**（见 §二.1）；② **起步前 $L_s=20\text{ m}$ 真空期**：$N_c=0$ 致全图为开放子图，LiDAR 无倾角约束（遇坡道加速 C4 门控 B2 即开环漂移）；③ **PG1 多层维数失控**：单立方体内盘旋路径可达 $1\text{--}2\text{ km}$，$N_c\le\text{cube}/L_s$ 估计错误（实达 $100\text{--}200+$ 克隆）；④ **边缘化回访跳变**（见 §二.4）。

## 二、草案中的数学与物理错误清单
1. **杠杆项、符号与多锚点"百叶窗效应" ——【错误】**：计入平面法向同步旋转 $\delta n_s=(E_{xy}\delta\vartheta_s)\times\hat{n}_s$ 后，一阶残差为 $\hat{r}+\hat{n}_s^T[\delta p_k-(E_{xy}\delta\vartheta_s)\times(\hat{p}_k-\hat{p}_s)+E_{xy}(\delta\phi_{k,xy}-\delta\vartheta_s)\times(\hat{p}_{W,k}-\hat{p}_k)+(e_z\delta\phi_{k,z})\times(\hat{p}_{W,k}-\hat{p}_k)]=0$（杠杆项带负号；尺度 $\|\hat{p}_k-\hat{p}_s\|$ 为百米级局部地图半径而非 $L_s$）。**致命缺陷**：草案冻结各锚点 $\hat{p}_s$；共模倾角更新 $\epsilon=1^\circ$ 时各子图绕各自 $\hat{p}_s$ 原地百叶窗旋转，在边界 $x=20\text{ m}$ 撕开 $(E_{xy}\epsilon)\times(\hat{p}_2-\hat{p}_1)=35\text{ cm}$ 台阶！边界同位置跨子图两行雅可比相减（$[20,20,0\mid 1]-[20,0,0\mid 1]=[0,20,0\mid 0]$）消去 $\delta p_k,\delta\phi_k$ 后直接观测 $\delta\vartheta_1=0$，**令 §7.1 单测 `H·(共模方向)=0` 恒失败并锁死棘轮**。另：跨子图邻域须**先逐点按各自子图名义旋转再拟合平面**，不可先拟合后加权。
2. **克隆初始化三支点错位 ——【错误】**：锚点取起点 $\hat{p}_s$、开放期绕写入点 $\hat{p}_e$ 旋 $c(e)$ 冻结、关闭在终点克隆 $\delta\phi_k$，漏计了开放期内轨迹弦 $\hat{p}_e-\hat{p}_s$ 的倾角致高程漂移。
3. **$q_\Theta$ 独立随机游走语义错位 ——【错误】**：已关闭子图真值静态不变（$\dot{\vartheta}_s\equiv 0$）；独立 $Q_s$ 荒谬地令两块已冻结旧子图的相对倾角方差按 $2q_\Theta s$ 随车行驶无限发散。
4. **开放子图 $c(e)$ 与边缘化定义错误 ——【错误】**：① $c(e)$ 漏计 $\delta b_g$ 传播积分，"零过程噪声精确"不成立；② 删 $\vartheta_s$ 行列后留旧点当固定参考**不是高斯边缘化**，而是 $\delta\vartheta_s\equiv 0$ 零方差条件化，回访时突变为绝对倾角锚点。

## 三、双环根除判定与更根本的零调参方案
- **双环根除判定 ——【错误】（现草案未根除双环）**：环 1（停车 $\mathrm{reg}\approx +24$）原样保留；环 2 在长停车（$c(e)$ 冻结假倾角）与子图边界（百叶窗台阶）复活。
- **更根本的零调参自洽写法（反向轨迹链克隆 + R1 条件先验）——【成立】**：保留"按 $\hat{R}_W$ 写入+子图克隆"主线（F1 按地图系写入使 $\beta$ 逐帧累加致地图卷曲 $18^\circ$；C2 丢高频稳姿致 RPE $1.65\times$），用 4 条零参数定律替代草案对应处即可从代数根源同时消灭双环：
  1. **以 $\hat{p}_k$ 为支点的反向链式锚点**：令 $\tilde{p}_s=\hat{p}_k-\mathrm{Exp}(E_{xy}\vartheta_{\text{open}})(\hat{p}_k-\hat{p}_{N_c+1})-\sum_{j=s}^{N_c}\mathrm{Exp}(E_{xy}\vartheta_j)(\hat{p}_{j+1}-\hat{p}_j)$（名义 $\hat{\vartheta}_{\text{open}}=0,\delta\vartheta_{\text{open}}=\delta\phi_{k,xy}$，开放子图内按帧弦回溯）。边界严格 $C^0$ 零台阶；共模扰动 $\epsilon$ 且 $\delta p_k=0$ 时各弦伸缩相消，**恒有 $H_{\text{LiDAR}}\cdot\mathbf{v}_{\text{cm}}\equiv 0$**，消除与 R2 冲突。
  2. **R1 完备化（Schur 补条件先验消灭环 1）**：LiDAR 步在 $\tilde{P}$ 中取 $\tilde{P}_{AA}=P_{AA}^--P_{A\nu}^-(P_{\nu\nu}^-)^{-1}P_{\nu A}^-$ 求 $K$，Joseph 更新真 $P$。由 Schur 定理 $\tilde{P}$ 恒正定且对任意偏航转弯不变；归纳可得停车时（$Q_s=0$）$\tilde{P}_{\vartheta_s D_s}\equiv 0\Rightarrow K_{\vartheta_s}\equiv 0,\widetilde{\mathrm{reg}}\equiv +0.5$（环 1 归零，同时保留对 $\hat{\phi}_{xy}$ 高频稳姿）；行驶时 $Q_s>0\Rightarrow\widetilde{\mathrm{reg}}\to -0.5$；B2 仍保有真 $P_{\phi,b_g}$。
  3. **秩-1 共模过程噪声**：$Q_{\text{clones}}=(\mathbf{1}_{N_c}\mathbf{1}_{N_c}^T)\otimes(q_\Theta\Delta s_k I_2)$，冻结旧子图间相对方差为 $q_\Theta|s_i-s_j|$，对 $L_s\to 0$ 严格不变。
  4. **首帧与 C3 入静即关图 + 点态同删边缘化**：首帧写入即闭合为 $s=0$（消除前 $L_s$ 盲区），C3 判静即闭合非空开放子图，$c(e)$ 补齐 $J_e\Delta\hat{b}_g^+$；边缘化克隆时同步淘汰或失活该子图旧点倾角约束。

## 四、用户硬约束评判与总体结论
- **不打补丁与原则化删除（§4）——【有条件成立】**：删除单一 $\Theta/\sigma_c$、速度门、$G(\hat{\Theta})/T_j$ 方向正确，但须以 §三 第一性原理几何与条件概率替换草案错误近似。
- **不新增调参参数（$L_s$ 评判）——【错误】（现草案下算违规隐藏调参）；按 §三 修正后【有条件成立】**：现草案对角 $Q_s$ 令等效噪声 $\propto L_s/\ln(D/L_s)$，断层与开放期误差均耦合 $L_s$，收敛检验必败；唯有实施秩-1 共模 $Q_{\text{clones}}$、链式锚点与 C3 关图后，$L_s\to 0$ 极限才良定，单向减半检验下的 $L_s$ 才算合规数值离散步长（须实测 PG1 盘旋维数耗时，严禁新增最大克隆数阈值）。
- **总体结论**：**需要修改后进入**。
