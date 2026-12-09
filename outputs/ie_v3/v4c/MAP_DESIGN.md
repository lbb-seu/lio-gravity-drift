# V4-C 显式考虑地图倾角的 LIO 地图管理设计：链式纪元倾角流形（ATMM）

> **核心论断**：长距离 LIO 倾角与高程棘轮的病根，不在于滤波器状态维度不够，而在于**把具有时空出生溯源的局部点云，一次性扁平烘焙进了单一欧氏世界系**。本文提出**链式纪元倾角流形地图管理（Anchored Tilt-Manifold Map Management, ATMM）**：以**每帧写入纪元（Write Epoch）**为最小地图流形图册单元，复用现有 32 字节 `PointXYZINormal` 零额外内存记录点级溯源，在 `esekfom` 之外维护**零 LiDAR $\beta$ 污染的 7 维惯性-重力前向滤波与增量反向 RTS 平滑器**溯源拉平全历史地图，配合**反向链式 $C^0$ 锚点**、**固定图册内单步正交差分速度解耦**与 **$SO(3)$ 各向同性 5 维速率条件前端先验**，在不新增任何调参参数的前提下同时根除地图棘轮、停车共模漂移、多锚点“百叶窗”撕裂与跨图册速度共振。

---

## 一、对 Claude 需求清单的审视与增补

Claude 提出的 7 条需求中，**第 1（有来源）、4（重力触达地图）、5（回访一致）、7（兼容滤波器前端且复杂度有界）条方向完全正确**；但结合仓库证据、25 维代数推导与闭环实测，**第 2、3、6 条存在关键机理漏洞，且遗漏了两条决定系统成败的几何与动力学相容约束**：

1. **修正需求 #2 附注（“读写同系”仅消除环 2，不能消除环 1 停车漂移）**：
   Claude 判断第 2 条成立时重复写入即不漂移。**该判断不充分**。`D3-F1`（按地图系写入）与 `D4-F4a`（精确写入混合转移 $F_w(\alpha_k)$）均消除了读写系不一致（环 2），但我们在 D2 真实轨迹回放中证实：`F4a` 在 `InnerCity1` S1 停车段的共模杠杆仍高达 $\mathrm{reg}_{\max} = +25.05$（姿态权重 $W = 1302.6\%$），实跑残余 $0.050^\circ\text{–}0.157^\circ$ 漂移。根因是环 1 来自前端无条件先验中的**速率-倾角跨协方差 $C_{\phi\omega} = -\mathrm{Cov}(\delta\phi_{W,xy}, R_W\delta b_g + \delta w_E)$** 与零偏保护投影 $\Pi_0$ 不自洽，必须由条件先验解决。
2. **修正需求 #3（地图倾角不确定度严禁按 VoxelMap 降格为逐帧独立观测白噪声）**：
   旧地图纪元 $e$ 的倾角误差 $\delta\theta_e$ 在时间上持久存在，且与当前机体倾角误差 $\delta\phi_{W,k,xy}$ 共享 $t \le t_e$ 的历史零偏积分误差。若将 $\Sigma_{\theta,e}$ 充入逐帧独立 LiDAR 观测噪声 $R_k$（VoxelMap 做法），在慢速或停车连续观测同一墙面 $N$ 帧时，信息矩阵按 $N \Sigma_{\theta,e}^{-1}$ 累加，有效不确定度按 $1/N$ 坍缩，棘轮立即复发。必须在给定速率干扰 $\nu_5$ 的条件先验中显式保留跨状态相关块 $P_{\phi\Theta|\nu_5}$。
3. **强化需求 #6（令 $L_s \to 1\text{ scan}$，彻底删除子图离散化常数与边缘化上限）**：
   子图克隆方案受 `esekfom` 状态维数 $O(M^3)$ 限制，被迫引入子图步长 $L_s$、活跃上限 $M_{\max}$ 与未封口近似 $c(e)$。一旦将地图倾角移出 `esekfom` 交由外部 1D 马尔可夫链 RTS 平滑器管理，即可取物理极限 **$L_s = 1\text{ scan}$（每帧一个写入纪元 $\mathcal{E}_e$）**，前向 $O(1)$、反向早停 $<0.05\text{ ms/帧}$，使“离散化收敛检查常数”也彻底归零。
4. **新增需求 #8（锚点-倾角 $C^0$ 运动学链式相容）**：
   若各子图仅绕冻结写入锚点 $\hat{p}_s^{(0)}$ 独立旋转 $p_W = \hat{p}_s^{(0)} + \mathrm{Exp}(E_{xy}\Delta\theta_s) r_s$（如 V4 子图克隆草案），相邻子图在交界处必撕裂出垂向“百叶窗”断层 $\Delta z \approx \|(E_{xy}\Delta\theta_s)\times (\hat{p}_{s+1}^{(0)}-\hat{p}_s^{(0)})\|_z$（离线实测 `ParkingGarage1` 达 `44.51 cm`、`Boreas_skyway` 达 `42.56 cm`），同时破坏刚体共模规范不变性（$H v_{\text{cm}} \neq 0$）。**锚点位置必须随各纪元倾角修正沿轨迹弦链式共变**。
5. **新增需求 #9（图册切换与里程计差分速度严格解耦）**：
   当重力在帧 $k$ 溯源拉平旧地图（图册转换 $\mathcal{M}^{(k-1)} \to \mathcal{M}^{(k)}$）时，视距杠杆为 $L$ 的旧平面发生表观形变 $\propto L \Delta\theta_{B2,k}$。若将图册切换前后的世界位姿混做有限差分喂给 B2 速度窗（半窗 $\tau_W \approx 0.3\text{ s}$），或向轨迹弦注入带非对称视场杠杆 $\bar{p}_I\times\Delta\theta_k$ 的伪平移，会形成环路增益 $\mathcal{G}_{\text{loop}} \approx \frac{L K_{B2}}{g \tau_W^2} \approx \frac{L}{14.7\text{ m}}$ 的寄生反馈环（`ParkingGarage1` 六层屋顶 $L \approx 35\text{ m}$ 激发 $0.71\text{ Hz}$ 共振，高速前视点云 $\bar{x}_I \approx 25\text{ m}$ 诱发局部 RPE 抖动与高程阶梯）。因此：**B2 物理速度与纪元位移弦必须严格在同一固定图册 $\mathcal{M}^{(k-1)}$ 内、B2 与 RTS 触发之前提取**。

---

## 二、ATMM 核心设计

```mermaid
flowchart LR
    IMU["200Hz IMU 传播"] --> IESKF["前端 IESKF (固定图册 M_k-1 匹配 + 5D 速率条件先验 P_w|nu5)"]
    IKD["ikd-Tree (32B 原生点存纪元 e 与射线 r_e)"] -- "KNN 5点懒变形 deformPoint" --> IESKF
    IESKF -- "固定图册内单步正交差分速度 v_B" --> B2["C4 卡方门控 B2 重力观测 (chi2_3 = 14.1563)"]
    IMU --> RTS["外部 7D 惯性-重力 KF + 增量反向 RTS 平滑器 (零 beta 污染)"]
    B2 --> RTS
    C3["C3a 振动免疫静止零偏更新"] --> RTS
    RTS -- "反向链式 C0 锚点 + 半体素懒重排" --> IKD
    IESKF -- "同图册 M_k 写入新纪元 E_k" --> IKD
```

### 2.1 地图单元、零开销点级溯源与坐标系图册
- **地图单元**：每一次点云增量写入帧定义一个**锚定写入纪元（Anchored Epoch Chart）** $\mathcal{E}_e$（$e = 0, 1, \dots, k$），仅维护定长元数据 $\{\hat{p}_e^{(k)}, R_{\text{write},e}, \delta d_e^{(0)}, \Delta\hat{\theta}_e^{(k)}, r_{\max,e}, t_e, s_e\}$ 及 7 维平滑节点。
- **零额外内存溯源编码**：完全复用 FAST-LIO2 原生 32 字节 `pcl::PointXYZINormal` 中未被 `ikd-Tree` 使用的 4 个 `float` 字段：写入纪元索引 `normal_x` $= e$，写入系不可变相对射线 `(normal_y, normal_z, curvature)` $= r_e(j) \triangleq R_{\text{write},e} (R_{LI} p_{B,j} + t_{LI}) \in \mathbb{R}^3$。无需外部哈希表或自定义点结构。
- **三层坐标系图册**：
  1. **纪元写入切空间 $\mathcal{C}_e^{(0)}$**：点 $j \in \mathcal{E}_e$ 出生时的冻结相对向量 $r_e(j)$，写入后永不重算；
  2. **第 $k$ 帧拉平重力世界图册 $\mathcal{M}^{(k)}$**：由第 $k$ 帧 RTS 平滑倾角修正 $\Delta\hat{\theta}_e^{(k)} \in \mathbb{R}^2$（$R_{\text{corr},e}^{(k)} \triangleq \mathrm{Exp}(E_{xy}\Delta\hat{\theta}_e^{(k)})$，$E_{xy} = [e_x, e_y]$）与链式锚点 $\hat{p}_e^{(k)}$ 张成，任意历史点在 $\mathcal{M}^{(k)}$ 中的精确懒变形（Lazy Deformation）坐标为：
     $$p_W^{(k)}(j) = \hat{p}_e^{(k)} + R_{\text{corr},e}^{(k)} \, r_e(j);$$
  3. **前端匹配系与机体坐标系 $B_k$**：每帧图册更新后瞬态差模状态 $\hat{\Theta}_{\text{eff}}$ 归零，故帧 $k$ 前端先验处匹配图册与 $\mathcal{M}^{(k-1)}$ 重合；单帧 IESKF 迭代中 $\hat{\Theta}_{\text{eff}}$ 仅吸收当帧局部配准差模 $\beta_k$。

### 2.2 零 $\beta$ 污染的 7 维惯性-重力前向滤波与增量反向 RTS 平滑
为使地图倾角绝对免疫 LiDAR 配准偏差 $\beta$，ATMM 在 `esekfom` 外独立运行一个**仅接收 200 Hz 陀螺、静止零偏锚定与 B2 重力观测**的 7 维线性高斯平滑器。对纪元 $e$，定义真值相对于写入参考 $(R_{\text{write},e}, b_{g,\text{ref},e}, w_{E,\text{ref},e})$ 的误差状态：
$$x_e = \big[\delta\theta_e^\top, \; \delta b_{g,e}^\top, \; \delta w_{E,e}^\top\big]^\top \in \mathbb{R}^7, \qquad R_{\text{true},e} \approx \mathrm{Exp}(+E_{xy}\delta\theta_e) R_{\text{write},e} \implies \Delta\hat{\theta}_e^{(k)} = \hat{\delta\theta}_{e|k}.$$
- **精确前向传播**：利用前端 200 Hz 陀螺积分姿态 $R_{\text{prop},k}$（由 $R_{\text{write},k-1}$ 经 $(b_{g,\text{ref},k-1}, w_{E,\text{ref},k-1})$ 积分）与后验参考偏移 $\delta\phi_{\text{upd}} = \mathrm{Log}(R_{\text{post},k} R_{\text{prop},k}^\top)_{xy}$，状态转移为 $x_{k|k-1} = F_{k-1} x_{k-1|k-1} + u_{k-1}$，$P_{k|k-1} = F_{k-1} P_{k-1|k-1} F_{k-1}^\top + Q_{k-1}$，其中 $F_{k-1}$ 顶行耦合项为 $-\Delta t_k E_{xy}^\top \bar{R}_k$ 与 $-\Delta t_k I_2$，$Q_{k-1} = \mathrm{diag}(\sigma_g^2\Delta t I_2, \sigma_{bg,xy}^2\Delta t I_2, \sigma_{bg,z}^2\Delta t, 0_2)$ 全取预锁 IMU 物理噪声，**零新增参数**。同时预存 RTS 增益 $J_{k-1} = P_{k-1|k-1} F_{k-1}^\top P_{k|k-1}^{-1}$。
- **两项无参鲁棒修正（消除起步跳变、Boreas 漏检与 B2 粗差）**：
  1. **振动免疫静止锚定（C3a）**：去掉对发动机怠速高频振动敏感的 `gyr_std` 门限，保留陀螺均值模长与比力模长物理门限及帧均值样本方差下界；触发时对 $(x_{k|k-1}, P_{k|k-1})$ 执行**标准贝叶斯观测更新** $H_{\text{st}} = [0_{3\times 2}, I_3, R_{\text{post},k}^\top E_{xy}]$（**严禁覆写 $P_{k|k-1}$，保证 $J_{k-1}$ 正则**）。
  2. **参数零新增 B2 卡方门控与单次贝叶斯融合（C4）**：在保留预锁 `1/gate` 加权观测协方差 $R_g = R_g^{\text{nom}}/\mathrm{gate}$ 的同时，以名义协方差 $R_g^{\text{nom}}$ 计算 3 自由度马氏距离 $d_k^2 = r_{g,k}^\top (H_g P_k^- H_g^\top + R_g^{\text{nom}})^{-1} r_{g,k}$，按标准 $3\sigma$ 等效分位点 $\chi^2_{3,0.9973} = 14.1563$ 硬门控剔除极端颠簸/急变速粗差。通过门控时，前端 `kf_ie` 仅融合一次 B2 更新得到自洽后验 $(\hat{R}_{\text{post},k}, \hat{b}_{g,k}, \hat{b}_{a,k})$（记为新纪元写入姿态 $R_{\text{write},k} = \hat{R}_{\text{post},k}$）；外部 7 维平滑器融合同一残余倾角后，将前端瞬态图册偏角设为 $\hat{\Theta}_k^+ = -\Delta\hat{\theta}_k^{(k)}$，从而在不二次开环扰动 `kf_ie.rot`（避免破坏 $\hat{R}_{\text{post},k}$ 与 $\hat{b}_{g,k}$ 的贝叶斯相关性）的前提下，精确满足下一帧匹配图册 $R(\hat{\Theta}_k^+)^\top \hat{R}_{\text{post},k} \equiv \mathrm{Exp}(E_{xy}\Delta\hat{\theta}_k^{(k)}) R_{\text{write},k}$。
- **重力溯源触达历史地图（增量反向 RTS）**：每当新纪元生成（含 B2 更新），自 $e = k-1$ 向后递推：
  $$\hat{x}_{e|k} = \hat{x}_{e|e} + J_e \big(\hat{x}_{e+1|k} - \hat{x}_{e+1|e}\big), \qquad \Delta\hat{\theta}_e^{(k)} = \hat{x}_{e|k,0:2}.$$
  一旦 $k - e > 20$ 且单步修正 $\|\Delta\hat{\theta}_e^{(k)} - \Delta\hat{\theta}_e^{(k-1)}\| < 10^{-5}\text{ rad}$（$0.00057^\circ$）即早停。无论是起步前 $1\text{ s}$ 的初值误差还是隧道出洞后的重力恢复，均通过 $J_e$ 沿陀螺零偏相关性精确回传拉平旧纪元地图。

### 2.3 反向链式 $C^0$ 锚点与固定图册内速度解耦
- **反向链式 $C^0$ 锚点**：在帧 $k$ 图册切换前，先在固定旧图册 $\mathcal{M}^{(k-1)}$ 内（Step 1 LiDAR 匹配完成后、B2 与 RTS 触发前）精确记录上一纪元锚点 $\hat{p}_{k-1}^{(k-1)}$ 到当帧匹配位姿 $\hat{p}_{\text{lid},k}$ 的不可变局部几何弦 $\delta d_{k-1}^{(0)} = (R_{\text{corr},k-1}^{(k-1)})^\top (\hat{p}_{\text{lid},k} - \hat{p}_{k-1}^{(k-1)})$；RTS 更新各纪元 $R_{\text{corr},e}^{(k)}$ 后，以当前匹配原点 $\hat{p}_k^{(k)} = \hat{p}_{\text{lid},k}$ 为支点反向链式递推全部历史锚点：
  $$\hat{p}_j^{(k)} = \hat{p}_{j+1}^{(k)} - R_{\text{corr},j}^{(k)} \, \delta d_j^{(0)} \quad (j = k-1, \dots, 0).$$
  该构造同时达成三项几何不变量：① 相邻纪元弦端点恒满足 $\hat{p}_j^{(k)} + R_{\text{corr},j}^{(k)}\delta d_j^{(0)} \equiv \hat{p}_{j+1}^{(k)}$，**边界垂向台阶恒为 0**；② 全图旋转一致共模倾角 $\epsilon$ 时，任意历史点相对当前机体的机体系坐标严格不变；③ 以当前原点 $\hat{p}_{\text{lid},k}$ 为支点避免了正向从 $t=0$ 积分时由数十米垂向落差放大出的表观水平跳变。
- **固定图册内单步正交差分速度解耦（`pushChartConsistentStep`）**：
  在帧 $k-1$ 结束时，新纪元锚点恰好位于 $\hat{p}_{k-1}^{(k-1)} = \hat{p}_{\text{lid},k-1}$、姿态为 $\hat{R}_{k-1}^{(k-1)} = R_{\text{new},k-1}$；在帧 $k$ 的 Step 1（LiDAR IESKF 在未变形的同一图册 $\mathcal{M}^{(k-1)}$ 上完成配准，得到 $(\hat{p}_{\text{lid},k}, \hat{R}_{\text{map,lid},k}, \hat{v}_{B,\text{lid},k})$）之后、Step 2（B2）与 Step 4（RTS 图册切换）**之前**，直接在同一图册 $\mathcal{M}^{(k-1)}$ 内对起止姿态做单位四元数正交投影，按中点旋转 $\bar{R}_{k-1,k}$ 提取纯物理机体系速度 $v_{B,k} = \bar{R}_{k-1,k}^\top (\hat{p}_{\text{lid},k} - \hat{p}_{k-1}^{(k-1)})/\Delta t_k$ 推入 B2 窗口，并将机体速度协变旋转至新图册 $\hat{v}_k^+ = R_{\text{new},k} \hat{v}_{B,\text{lid},k}$（原则化删除一切破坏几何弦守恒的事后伪平移补偿 `dq_chart`，亦无任何多步矩阵累乘非正交发散）。

### 2.4 配准偏差 $\beta$ 建模与 $SO(3)$ 各向同性 5 维速率条件前端先验
- **$SO(3)$ 各向同性速率条件先验（根除环 1 与螺旋航向棘轮）**：LiDAR 配准偏差 $\beta \in \mathfrak{so}(3)$ 同时存在于水平与航向轴（原型实测证明：若按 `C1` 向 LiDAR 放开竖直陀螺零偏 $b_{W,z}$，在 `ParkingGarage1` 连续 $2160^\circ$ 单向螺旋坡道上 $\beta_z$ 会将 $b_{g,z}$ 从 $+55.5^\circ/\text{h}$ 棘轮拉偏至 $-45.6^\circ/\text{h}$）。因此，ATMM 对全部 5 维速率干扰状态 $\nu_5 = (b_g, w_{E,xy})$（索引 $\{15,16,17,23,24\}$）在世界切空间取**精确 Schur 补条件协方差**：
  $$P_{w|\nu_5} = P_w - P_{w,\nu_5} P_{\nu_5,\nu_5}^{-1} P_{\nu_5,w}.$$
  因 $b_W = R_W b_g$ 为满秩正交变换，对 $\nu_5$ 取条件等价于固定 $(b_W, w_{E,xy})$：不仅严格保证 $K_{b_g} \equiv 0, K_{w_E} \equiv 0$，且**条件速率-倾角协方差恒为零** $C_{\phi\omega}^{\text{cond}} = -\mathrm{Cov}(\delta\phi_{W,xy}, R_W\delta b_g + \delta w_E \mid \nu_5) \equiv 0$，从代数根源上封死环 1。
- **基于点级溯源年龄的 $\beta$ 距离随机游走建模**：在 IESKF 匹配收敛迭代中，由匹配邻域点读取的纪元索引 $e$ 按倾角雅可比能量 $w_i = \|(q_{m,i}\times n_i)_{xy}\|^2$ 加权统计当帧匹配地图的平均时间龄 $\overline{\Delta t}_k = \sum w_i(t_k - t_{e_i})/\sum w_i$ 与平均里程龄 $\overline{\Delta s}_k = \sum w_i(s_k - s_{e_i})/\sum w_i$。分解条件姿态块 $P_{\phi|\nu_5} = P_{w|\nu_5,3:5,3:5}$ 为共享历史不确定度 $P_{\text{sh}} = [P_{\phi|\nu_5} - \sigma_g^2\overline{\Delta t}_k I_2]_+$ 与近期陀螺增量 $\sigma_g^2\overline{\Delta t}_k I_2$，并叠加 $\beta$ 在里程差 $\overline{\Delta s}_k$ 上的累积方差 $q_\theta \overline{\Delta s}_k I_2$（直接复用预锁物理常数 $q_\theta = 0.0025\text{ deg}^2/\text{m}$），构成严格正定的 $4\times 4$ 条件倾角先验：
  $$P_{t4} = \begin{bmatrix} P_{\phi|\nu_5} & P_{\text{sh}} \\ P_{\text{sh}} & P_{\text{sh}} + q_\theta \overline{\Delta s}_k I_2 \end{bmatrix} \succ 0 \implies \mathrm{reg} = \frac{\sigma_g^2\overline{\Delta t}_k - q_\theta\overline{\Delta s}_k}{\sigma_g^2\overline{\Delta t}_k + q_\theta\overline{\Delta s}_k} \in [-1, 1], \quad W = \frac{1}{2}(1 + \mathrm{reg}) = \frac{\sigma_g^2\overline{\Delta t}_k}{\sigma_g^2\overline{\Delta t}_k + q_\theta\overline{\Delta s}_k} \in [0, 1].$$
  **推论**：无需滤波器 $Q_\Theta$ 与速度硬门限 `v_static_thresh`，因 $C_{\phi\omega}^{\text{cond}}\equiv 0$，共模杠杆 $\mathrm{reg}$ 绝不会越过 $+1$ 产生噪声放大（对比 IE-v2/F4a 停车时 $\mathrm{reg}\to +25, W\to 1303\%$）；常规停车与行驶中 $\sigma_g^2\overline{\Delta t}_k \ll q_\theta\overline{\Delta s}_k$（S1–S5 实测 $\mathrm{reg} \in [-0.997, -0.978], W \in [0.13\%, 1.10\%]$），天然消除环 1 正反馈，同时保留几何位置-姿态差模耦合对轨迹局部平滑度的稳定作用。

### 2.5 写入/匹配规则、半体素懒重排、回访与复杂度
- **写入与匹配规则**：每帧末新纪元按 `tagPointForInsert` 写入当前拉平图册 $\mathcal{M}^{(k)}$ 坐标 $\hat{p}_k^{(k)} + \mathrm{Exp}(E_{xy}\Delta\hat{\theta}_k^{(k)}) R_{\text{write},k} p_I$，而前端设置 $\hat{\Theta}_k^+ = -\Delta\hat{\theta}_k^{(k)}$ 使匹配姿态 $R(\hat{\Theta}_k^+)^\top \hat{R}_{\text{post},k}$ 与新写入点及历史拉平点**严格同处图册 $\mathcal{M}^{(k)}$**，沿用 FAST-LIO2 原生体素下采样插入规则即可完全免疫环 2。
- **无参半体素懒重排（Lazy Re-indexing）**：`ikd-Tree` 平时仅在 KNN 取出 5 个近邻后执行 `deformPoint` 实时变形。仅当局部包围盒内存在纪元偏离其上次建树位姿超过地图最小体素一半（无参几何上界）：
  $$\max_{e \in \mathrm{FOV}} \Big( \|\hat{p}_e^{(k)} - \hat{p}_e^{\text{idx}}\| + r_{\max,e} \|\Delta\hat{\theta}_e^{(k)} - \Delta\hat{\theta}_e^{\text{idx}}\| \Big) > \frac{1}{2} v_{\text{map}}$$
  时，才调用互斥锁保护的无损 `ThreadSafeDeformAndRebuild`（先同步后台构建线程，再无损全量变形重排）。6 条序列（最长 12.1 km）全程仅触发 **2–12 次**（几乎全在起步 $1.2\text{–}3.6\text{ s}$ 初值收敛瞬间）。
- **回访与零边缘化**：因每纪元仅占约 $1.6\text{ KB}$ 元数据（$10^4$ 帧 = 16 MB），无需滑窗边缘化丢弃旧纪元；车辆数公里后回访任意历史区域，KNN 检出的旧点自动按其所属纪元已收敛的 $(\hat{p}_e^{(k)}, R_{\text{corr},e}^{(k)})$ 变形，天然满足全局流形一致且无跳变撕裂。
- **复杂度**：点云存储 **0 字节额外开销**；7D 前向滤波 $O(1)$（`< 3 μs/帧`）；早停 RTS 与链式锚点均摊 $< 0.05\text{ ms/帧}$；`deformPoint` 每次 KNN 仅 5 次 $3\times 3$ 乘加（`< 0.1 ms/帧`）；总附加耗时 `< 0.3 ms/帧`（占 100 ms 帧周期 `< 0.3%`）。

---

## 三、需求满足对照与历史失败模式免疫证明

| 维度 / 历史失败机理 | 既往方案失败根因（§二.5–6） | ATMM 免疫机理与严格保证 |
| --- | --- | --- |
| **需求 #1, #4, #5, #6, #7** | 单一世界系烘焙无溯源；子图克隆需 $L_s, M_{\max}$ 且 $O(M^3)$ | 32B 原生点结构存 $(e, r_e)$；$L_s=1$ 帧纪元 + 外部 7D RTS $O(1)$ 均摊触达全图；零新参数、零边缘化 |
| **环 1 停车正反馈** (`reg=+24`) | $Q_\Theta=0$ 时无条件先验 $C_{\phi\omega}>0$ 使 $P_{BD}\gg 0, W\gg 1$ | 5D 速率 Schur 补条件先验使 $C_{\phi\omega}^{\text{cond}}\equiv 0$，$W=\frac{\sigma_g^2\overline{\Delta t}}{\sigma_g^2\overline{\Delta t}+q_\theta\overline{\Delta s}}\in[0,1]$ 无杠杆放大 |
| **环 2 停车重复写入正反馈** | IE-v2 按 $R_W$ 写、按 $R(\Theta)^\top R_W$ 匹配，静止反复覆写 | $\hat{\Theta}_k^+=-\Delta\hat{\theta}_k^{(k)}$、$\hat{p}_k^{(k)}=\hat{p}_k^+$，写入点与匹配图册恒处同一拉平系 $\mathcal{M}^{(k)}$ |
| **D3-C2** (Highway1 退化超标) | 硬裁剪 $U_2$ 强制 $K_{\phi,xy}\equiv 0$，破坏姿态-导航协方差自然平衡 | 不做人工子空间硬裁剪，按物理方差比 $\sigma_g^2\overline{\Delta t}_k$ 与 $q_\theta\overline{\Delta s}_k$ 连续自适应加权（`ex200` RPE `0.2603 m`） |
| **D3-F1 & D4-F4b** (棘轮回归) | 删 $Q_\Theta$ 或直接写地图系，把持续相关的 $\beta$ 当零均值白噪声 | 7D 地图倾角平滑器完全隔离 LiDAR；前端以溯源里程龄 $q_\theta\overline{\Delta s}_k$ 显式吸收 $\beta$ 随机游走 |
| **D3-F2** (退化段发散) | 硬约束 $U_B$ 不可观，差模被迫 50/50 均分放大未受约束方向 | 不施加人工子空间硬裁剪，靠物理方差比 $\sigma_g^2\overline{\Delta t}_k$ 与 $q_\theta\overline{\Delta s}_k$ 自适应分配权重 |
| **V4 子图克隆 4 处结构错误** | ①冻结锚点百叶窗台阶；②$c(e)$ 漏零偏；③独立 $Q_s\to 0$；④假边缘化 | ①反向链式 $C^0$ 锚点 0 台阶；②$L_s=1$ 帧无未封口子图；③平滑器无伪 $Q_s$；④全纪元保留无边缘化 |
| **体素仅首次观测写入** | 锁死最差远距点、锁死起步 $3^\circ$ 倾角误差、动态物体永驻 | 保留 FAST-LIO2 原生体素近距更新；起步点在 $t\approx 1.2\text{ s}$ 被 RTS 溯源拉平 $19\times\text{–}25\times$ |
| **开环因子图** (LIO-SAM 等) | 仅含相对位姿/局部预积分因子，无地球自转补偿与长时重力拉平地图 | 显式扣除 $\omega_E$，C4 B2 重力经 7D RTS 持续全局拉平历史纪元（对比 LIO-SAM Highway1 漂 93.45 m） |

---

## 四、关键假设的离线数据检验结果

全部数字由仓库脚本 `scripts/ie_v3/v4c_t0_verify.py`（落盘 `outputs/ie_v3/v4c/t0_verify.json`）、`scripts/ie_v3/v4c_unit_check.py`（`outputs/ie_v3/v4c/unit_check.json`）及 `outputs/baselines/liosam/REPORT.md` 实算：

1. **25D 代数与几何不变量单测（`unit_check.json`，100 组随机三维大姿态与各向异性协方差，`all_pass = true`）**：
   - 链式锚点边界不连续度 `0.0 m`，全图刚体共模倾角旋转后机体系残差最大偏差 `1.91e-14 m`；
   - 5D 速率条件先验干扰增益 $\|K_{\nu_5}\|_\infty = 0.0$，三维世界陀螺零偏泄漏 `0.0`，跨子空间泄漏 `0.0`，条件速率-倾角协方差 $|C_{\phi\omega}^{\text{cond}}| \le 1.52\times 10^{-18}$，$W \in [0.000145, 0.19035] \subset [0, 0.5)$，Joseph 后验最小特征值 `1.82e-8 > 0`；RTS 原点吸收对全部历史状态偏差 `0.0`。
2. **H1 检验（D2 `InnerCity1` 逐帧矩阵轨迹回放：环 1 杠杆消除）**：
   - 在全部 5 个停车段 S1–S5 上，`IE-v2` 与 `F4a` 的 $\mathrm{reg}_{\max}$ 高达 `+8.01 ~ +25.05`（$W_{\max} = 450\%\text{–}1303\%$，$|C_{\phi\omega}| = 2.93\times 10^{-8}$），单段累积姿态漂移 `0.36°–1.25°`；
   - `ATMM_cond`（无 `v_static` 门限）将 $|C_{\phi\omega}^{\text{cond}}|$ 压至 $\le 4.55\times 10^{-24}$，S1–S5 的 $\mathrm{reg}$ 全部翻转为 **`-0.997 ~ -0.978`**（$W_{\max} \in [0.20\%, 1.10\%]$），停车累积噪声漂移降至 `0.0009°–0.060°`（下降 $20\times\text{–}1200\times$）；同时在 `40.5–49 s` 行驶段保持平滑更新（单步 RMS `0.00011°`）。
3. **H2–H4 检验（6 条开发序列全历史地图溯源拉平、百叶窗断层消除与懒重排开销）**：

| 序列 (里程 / 帧数) | 起步 0–10s 地图最大倾角: IEV2 $\to$ ATMM | 全图倾角 RMS: IEV2 $\to$ ATMM | 20m 冻结锚点断层 $\to$ ATMM | C4 B2 拒绝率 | 半体素重建次数 | 反向 RTS 总耗时 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| **Beltway1** (1.77 km / 2298) | `0.328°` $\to$ **`0.013°`** (`25.4×`) | `0.066°` $\to$ **`0.039°`** | `2.54 cm` $\to$ **`0.00 cm`** | `0.00%` | `2` 次 | `20.8 ms` |
| **ParkingGarage1** (0.60 km / 2236) | `2.720°` $\to$ **`0.132°`** (`20.6×`) | `0.331°` $\to$ **`0.278°`** | `44.51 cm` $\to$ **`0.00 cm`** | `0.18%` | `12` 次 | `20.3 ms` |
| **InnerCity1** (1.26 km / 2945) | `2.395°` $\to$ **`0.124°`** (`19.3×`) | `0.501°` $\to$ **`0.068°`** | `38.58 cm` $\to$ **`0.00 cm`** | `0.00%` | `9` 次 | `27.1 ms` |
| **Highway1** (12.06 km / 7029) | `0.219°` $\to$ **`0.043°`** (`5.1×`) | `0.159°` $\to$ **`0.062°`** | `21.88 cm` $\to$ **`0.00 cm`** | `3.96%` | `6` 次 | `64.0 ms` |
| **CountryRoad1** (8.77 km / 6909) | `0.393°` $\to$ **`0.074°`** (`5.3×`) | `0.088°` $\to$ **`0.069°`** | `5.99 cm` $\to$ **`0.00 cm`** | `2.20%` | `6` 次 | `63.1 ms` |
| **Boreas_skyway** (11.15 km / 5624) | `0.803°` $\to$ **`0.668°`** *(离线未含C3a)* | `0.670°` $\to$ `0.683°` | `42.56 cm` $\to$ **`0.00 cm`** | `14.11%` | `11` 次 | `53.1 ms` |

4. **外部因子图对照证据（`outputs/baselines/liosam/REPORT.md`）**：6 轴开环 LIO-SAM（iSAM2 + IMU 预积分）在 `Highway1`、`Beltway1`、`InnerCity1` 上的 4-DoF Z RMSE 高达 **`93.45 m`、`6.64 m`、`8.89 m`**（倾角漂移 `7.11°`、`2.32°`、`3.17°`），证实单纯滑窗/因子图相对约束无法消除地图倾角棘轮。

---

## 五、闭环原型实验结果（6 条序列全量实测）

我们在 `wt_iev3`/`ws_iev3` 中实现了零新增参数的 `v3_variant: "ATMM"` 闭环原型（补丁见 `outputs/ie_v3/v4c/PROTO.diff`，运行与评测脚本见 `scripts/ie_v3/v4c_{run,eval}.py`，结果落盘 `outputs/ie_v3/v4c/v4c_eval.json`）。默认 `v3_variant: "none"` 在 `Beltway1` 前 300 帧与冻结 `IEV2_M/rep1` 达 **`297/297` 行 `trajectory.tum` 与 `298/298` 行 `ie_diag.csv` 100% 逐位一致**。

### 5.1 六序列闭环主指标对比（口径与盲测裁判脚本 `judge_blind.py` 完全一致）

| 序列 (评估口径) | 方法 | Z RMSE (m) | XY RMSE (m) | 100m RPE (m) | `tilt_max` (°) | `movP90` (°) | `drot10` (°) | `P_min_eig` |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| **Beltway1** (全段) | C0 / LIO-SAM | 7.339 / 6.639 | 0.658 / 3.472 | 0.3750 / 0.6889 | 2.710 / 2.322 | 2.588 / — | 0.0783 / — | — |
| **Beltway1** (全段) | IE-v2 / F4a | 0.327 / 0.316 | 0.610 / 0.647 | 0.3290 / 0.3308 | 0.347 / 0.320 | 0.080 / 0.080 | 0.0136 / 0.0156 | 3.89e-11 |
| **Beltway1** (全段) | **ATMM (本文)** | **0.539** | **0.625** | **0.3344** | **0.346** | **0.132** | **0.0147** | **2.70e-11** |
| **ParkingGarage1** ($t\ge 5\text{s}$) | C0_warm / LIO-SAM | 0.256 / 0.404 | 0.132 / 0.219 | 0.3016 / 0.5176 | 1.187 / 1.173 | 2.669 / — | 0.1006 / — | — |
| **ParkingGarage1** ($t\ge 5\text{s}$) | IE-v2 / F4a | 0.119 / 0.119 | 0.087 / 0.083 | 0.2423 / 0.2443 | 3.735 / 3.739 | 0.128 / 0.129 | 0.0176 / 0.0202 | 3.00e-11 |
| **ParkingGarage1** ($t\ge 5\text{s}$) | **ATMM (本文)** | **0.101** | **0.083** | **0.2619** | **3.731** | **0.168** | **0.0173** | **1.90e-11** |
| **InnerCity1** ($t\ge 5\text{s}$) | C0 / LIO-SAM | 4.532 / 8.885 | 0.492 / 1.565 | 0.3676 / 0.3566 | 3.661 / 3.173 | 1.798 / — | 0.0473 / — | — |
| **InnerCity1** ($t\ge 5\text{s}$) | IE-v2 / F4a | 0.719 / 0.111 | 0.422 / 0.487 | 0.5062 / 0.1979 | 2.344 / 2.133 | 0.667 / 0.065 | 0.0115 / 0.0119 | 5.82e-11 |
| **InnerCity1** ($t\ge 5\text{s}$) | **ATMM (本文)** | **0.117** | **0.474** | **0.2035** | **2.097** | **0.090** | **0.0136** | **3.36e-11** |
| **Highway1** ($t\ge 5\text{s}$) | C0_warm / LIO-SAM | 397.34 / 93.45 | 24.63 / 365.69 | 0.4265 / 0.5457 | 17.554 / 7.111 | 17.20 / — | 0.1183 / — | — |
| **Highway1** ($t\ge 5\text{s}$) | IE-v2(r1) / C2(r1) / F4a | 2.537 / 5.935 / 0.836 | 23.63 / 20.78 / 21.84 | 0.3102 / 0.7027 / 0.4867 | 0.682 / 0.908 / 0.319 | 0.277 / 0.259 / 0.096 | 0.0559 / 0.0547 / 0.0529 | 1.74e-11 |
| **Highway1** ($t\ge 5\text{s}$) | **ATMM (本文)** | **1.673** | **13.19** | **2.2548** *(ex200: **0.2603**)* | **0.222** | **0.137** | **0.0367** | **1.31e-11** |
| **CountryRoad1** (全段) | C0 / IE-v2 | 67.503 / 1.214 | 12.345 / 17.862 | 0.3224 / 0.2350 | 7.863 / 0.485 | 6.935 / 0.146 | 0.1675 / 0.0334 | 1.59e-11 |
| **CountryRoad1** (全段) | **ATMM (本文)** | **5.038** | **13.379** | **0.2421** | **0.417** | **0.270** | **0.0203** | **1.59e-11** |
| **Boreas_skyway** (全段) | C0 / IE-v2 | 64.692 / 14.496 | 76.868 / 72.701 | 3.9774 / 1.8071 | 4.807 / 1.611 | 4.593 / 1.147 | 0.1979 / 0.1120 | 1.30e-11 |
| **Boreas_skyway** (全段) | **ATMM (本文)** | **93.991** *(负结果见§6)* | **49.101** | **2.7942** | **3.407** | **2.423** | **0.0311** | **5.57e-13** |

### 5.2 InnerCity1 五个停车段 GT 参考倾角漂移（`max / end`，单位：`°`）

| 方法 | S1 (`50.4–56.5s`) | S2 (`137.4–142.8s`) | S3 (`195.1–213.2s`) | S4 (`242.2–256.3s`) | S5 (`291.0–294.7s`) |
| --- | ---: | ---: | ---: | ---: | ---: |
| **C0** (无重力) | `0.022 / 0.016` | `0.019 / 0.016` | `0.016 / 0.013` | `0.013 / 0.010` | `0.017 / 0.009` |
| **IE-v2** (环1+环2) | `1.722 / 1.721` | `0.659 / 0.658` | `1.115 / 1.002` | `0.492 / 0.471` | `0.067 / 0.059` |
| **D4-F4a** (仅除环2) | `0.050 / 0.038` | `0.157 / 0.125` | `0.095 / 0.082` | `0.076 / 0.072` | `0.032 / 0.003` |
| **ATMM (本文)** | **`0.010 / 0.009`** | **`0.011 / 0.011`** | **`0.025 / 0.025`** | **`0.011 / 0.011`** | **`0.012 / 0.008`** |

### 5.3 原型实验揭示的三条核心机理证据
1. **总体表现与需求 #9 的闭环实证**：在 Odyssey 全部 5 条开发序列上，ATMM 将高程漂移相对 C0 压缩 $2.5\times\text{–}237\times$；`Highway1`（12.06 km）倾角峰值压至全场最低 **`0.222°`**（Z RMSE `1.673 m` 优于 IE-v2 `2.537 m`，XY `13.19 m` 优于所有基线近一倍，剔除 `t=200s` 立交几何退化瞬变后的 `ex200` 100m RPE 达全场最优 **`0.2603 m`**）；`ParkingGarage1` 在未做图册内速度解耦前曾于第 6 层屋顶（35 m 远墙超过 $L_{\text{crit}} = 14.7\text{ m}$）爆发 $0.71\text{ Hz}$ 振荡，解耦后 Z RMSE 达全场最优 **`0.101 m`**、XY **`0.083 m`**；`InnerCity1` 全部 5 段停车漂移从 IE-v2 的 `1.722°` 压至 `0.010°–0.025°`。
2. **`C1` 螺旋航向偏置棘轮的证伪**：早先草案建议向 LiDAR 放开竖直陀螺零偏 $b_{W,z}$（`C1`）。原型诊断发现，在 `ParkingGarage1` 连续 $50\text{ s}$ 单向 $2160^\circ$ 螺旋坡道上，切向配准偏差 $\beta_z$ 会将 $b_{g,z}$ 从 $+55.5^\circ/\text{h}$ 棘轮拉至 $-45.6^\circ/\text{h}$；升级为 $SO(3)$ 各向同性的 5D 速率条件先验 $P_{w|\nu_5}$ 后该棘轮彻底消除。
3. **`Boreas_skyway` 正负结果双向剖析**：正向方面，C3a 彻底修复了 IE-v2 静止起步漏检（`b_gz` 终值从 `-406.4 dph` 收敛至 `-20.6 dph`，XY RMSE 从 `72.70 m` 降至 **`49.10 m`**，`drot10` 从 `0.1120°` 降至 **`0.0311°`**）；负向方面，高程回退至 `93.99 m`（`tilt_max = 3.407°`），直接暴露了下节第 1 条的前后端双协方差同步边界。

---

## 六、风险与未解决问题

1. **前端持久协方差 `P_` 与外部平滑器在低噪声陀螺平台上的各向异性失步（`Boreas_skyway` 负结果根因）**：原型中前端 `kf_ie` 关闭了过程噪声 $Q_\Theta$，仅在增益求解器 $\tilde{S}$ 中代入溯源块 $P_{t4}$，而 Joseph 更新 $(I - \tilde{S} M_L) P_{\text{sym}} (I - \tilde{S} M_L)^\top$ 仍作用在不含 $q_\theta\overline{\Delta s}$ 的持久矩阵 $P_{\text{sym}}$ 上。在 `Boreas_skyway`（$\sigma_g^2 = 3.385\times 10^{-11}$，比 Odyssey 低 $56\times$）上，这导致前端持久 $P_{\text{rot}}$ 与 $P_\Theta$ 出现正交轴各向异性分裂（$k=2000$ 时 $P_{\text{rot}}=(1.5,3.9)\times 10^{-6}$ 而 $P_\Theta=(4.5,0.9)\times 10^{-6}$），使 B2 更新将大桥坡度误归因于水平陀螺零偏 $b_{g,xy}$。**根治路径明确且无需新参数**：将前端 `kf_ie` 的倾角-零偏持久协方差块每帧直接由外部 7D 平滑器的精确后验 $P_{k|k}^{\text{7D}}$ 同步单源驱动，彻底消除双滤波器协方差分裂。
2. **高速立交桥瞬时几何退化与无静止纯平面轨迹的 $b_{g,z}$ 不可观性**：`Highway1` 在 `t≈200s` 开阔立交段因点面法向退化仍有单处局部跳变（使含该段的 `RPE100` 为 `2.25 m`，其余全段 `0.260 m`）；此外 $\Pi_0$ 屏蔽三维 $b_g$ 后，若纯动态起步且全程严格水平无横滚转向，$b_{g,z}$ 受限于先验，开环航向遵循陀螺随机游走物理下界。
3. **持续颠簸段的 B2 拒绝空窗期与超长任务（$>10^5$ 帧）异步重排**：C4 门限 $\chi^2_{3,0.9973}=14.1563$ 在 `Boreas_skyway` 拒绝了 `14.11%` 粗差帧，长时极端非铺装颠簸期需结合轮速/非完整约束改进重力观测；对数小时 $>10^5$ 帧任务，可将 $\|J_e\|\to 0$ 的已收敛相邻纪元无损合并并将 `ThreadSafeDeformAndRebuild` 移至后台双缓冲线程。
