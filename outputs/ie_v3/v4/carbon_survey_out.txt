### 1–2. 主流 LIO/LiDAR SLAM 地图管理框架对比
（注：滑窗局部地图按机理必须拆分为**3A 世界系淘汰型**与**3B 滑窗位姿绑定优化型**；另补充**4C 机器人中心系**。）
| 类别与代表方法 | 存储坐标系与位姿时刻 | 位姿事后修正时地图如何变 | 地图不确定度入配准权重 | 重力/倾角对地图的约束及作用层级 |
|---|---|---|---|---|
| **1. 带不确定度体素图**<br>VoxelMap [1]、PV-LIO [2]、VoxelMap++ [3]、FAST-LIVO2 [4] | **世界系 $\{W\}$**，按写入帧滤波器后验位姿 $\hat{T}_k$ 一次性投影（VoxelMap++ 在 $\{W\}$ 合并共面父平面） | **不变**。历史点/平面不重投影；且体素点数满额或平面协方差收敛后冻结更新，旧倾角误差仍被锁死 | **是**。传播点测距/角度噪声与**写入时位姿协方差 $\Sigma_{\hat{T}_k}$**（PV-LIO 含外参）至平面协方差 $\Sigma_{n,q}$ 加权残差 | **不作用于地图**。重力仅在 IESKF 前端作用；FAST-LIO2 [5]/FAST-LIVO2 甚至将 $\mathbf{g}^W\in S^2$ 入状态随歪地图旋转 |
| **2. 子图/关键帧位姿图**<br>Cartographer [6]、LIO-SAM [7]、hdl_graph_slam [8]；补充 D-LIOM [9]、LTA-OM [10] | **关键帧局部系 $\{B_k\}$**（LIO-SAM、hdl、LTA-OM）或**子图锚点系 $\{S_m\}$**（Cartographer、D-LIOM，子图内点相对锚点固定） | **动态重投影/刚体随动**。后端更新 $\{T_k\}$ 后，LIO-SAM 按最新位姿重拼局部图；LTA-OM 后台异步重建替换 ikd-Tree；子图随锚点刚体纠偏 | **否（或仅几何分布）**。LIO-SAM 等权/启发式；Cartographer 栅格概率；hdl 用 NDT 几何协方差（不含位姿不确定度） | **直接约束地图锚点层（因子图后端）**。LIO-SAM 用固定 $\mathbf{g}^W$ 预积分重优化历史帧倾角；Cartographer 3D/hdl/D-LIOM 对节点加重力方向一元边（hdl 另加地面水平边） |
| **3A. 滑窗-世界系缓存淘汰**<br>CT-ICP [11]、KISS-ICP [12]、iG-LIO [13] | **世界系 $\{W\}$**，按当前估计位姿 $\hat{T}_k$ 一次写入；超距（CT/KISS-ICP）或 LRU（iG-LIO）淘汰旧体素 | **不变**。窗口内已写体素静止在 $\{W\}$；旧体素虽随驶离丢弃，但淘汰前已把倾角误差传给新体素（棘轮仍在） | CT-ICP/KISS-ICP **否**；iG-LIO **仅几何表面分布协方差**（GICP），无写入位姿误差协方差 | CT-ICP/KISS-ICP 无重力；iG-LIO 重力仅在 IESKF 状态传播层，**不回溯修正已写体素** |
| **3B. 滑窗-位姿绑定优化**<br>LIO-Mapping [14]；补充 BALM2 [15]、Voxel-SLAM [16] | 活跃窗口帧点云存**各帧局部系 $\{B_k\}$**（BALM2/Voxel-SLAM 体素内绑定帧号动态投影 $\hat{T}_k p^B$）；出窗帧边缘化入历史/全局图 | **窗口内实时联动变形**。每次优化调整活跃帧位姿 $\{T_k\}$，点云簇与拟合平面同步重算（Voxel-SLAM 另含全局分层 BA） | LIO-Mapping 否；BALM2/Voxel-SLAM **是**（由点簇海森矩阵解析边缘化平面参数及不确定度） | **强约束滑窗地图层**。滑窗预积分固定 $\mathbf{g}^W$ 联合拉平窗口姿态与点云；LIO-Mapping 向全局图配准时用重力可观倾角作旋转先验防反噬 |
| **4A. 变形网格 Surfel**<br>ElasticFusion [17]；补充激光版 SuMa [18] | ElasticFusion 存**世界系 $\{W\}$ 并附创建时间戳 $t_s$**；SuMa 锚定关键帧局部视图 | **非刚性变形/视图随动**（ElasticFusion 按空间+时间戳变形图扭曲 Surfel；SuMa 随位姿图更新），**均依赖回环触发** | 仅距离/入射角启发式置信度，无位姿误差协方差进入配准权重 | **无重力约束**（纯视觉/纯激光，无回环开环长距离无法纠正倾角漂移） |
| **4B. 滤波器平面地标状态**<br>MSCKF [19]、LIPS [20]、LIC-Fusion 2.0 [21] | 滑窗克隆位姿入 EKF 状态；短跟踪特征零空间消元不落盘（MSCKF），长平面以**首观帧 $\{A\}$ 最近点 $\mathbf{p}_\pi^A$** 入状态 | **随 EKF 协方差自动同步更新**。状态维护位姿与平面交叉协方差 $P_{x,\pi}$，状态修正时通过卡尔曼增益同步更新锚点与平面 | **严格进入**。克隆位姿与平面状态协方差直接进入新息协方差 $S=HPH^T+R$ | **作用于滑窗克隆位姿层**。固定 $\mathbf{g}^W$ 的 IMU 传播约束所有克隆帧倾角，经 $P_{x,\pi}$ 自动拉平锚点平面（配 FEJ/OC 保可观性一致） |
| **4C. 机器人中心系（补充）**<br>LINS [22] | 状态与局部图存于**最新关键帧局部系 $\{B_k\}$**，每建新关键帧递推切换参考系 | 切帧时局部图刚体变换至新帧系，消除全局系大位姿线性化失配，但已固化的帧间相对误差不回溯 | 否（LOAM 线面残差固定噪声权重） | 局部重力 $\mathbf{g}^{B_k}$ 入机器人中心 IESKF 状态；全局倾角仍需后端（同 LIO-Mapping）对齐 |

### 3. 明确处理重力对齐与倾角漂移的机制总结
- **回溯拉平历史锚点（开环即生效，无需回环）**：LIO-SAM [7] 与 Voxel-SLAM [16] 固定 $\mathbf{g}^W=[0,0,-g]^T$，当加减速瞬态结束、加速度计恢复干净重力观测时，iSAM2 或滑窗 BA **事后回正前序关键帧的 Roll/Pitch**，绑定在 $\{B_k\}$ 上的局部地图随之同步回平，直接斩断棘轮。
- **位姿图重力一元边锚定子图**：Cartographer 3D [6]、hdl_graph_slam [8]、D-LIOM [9] 在后端位姿图中对各节点/子图直接施加 IMU 重力方向一元残差（hdl_graph_slam 可叠加地面水平约束边），强制所有子图垂向对齐重力。
- **全局配准时的旋转重力先验防反噬**：LIO-Mapping [14] 提出 **Rotation-Constrained Refinement**——滑窗向已固化的全局地图对齐时，将 IMU 重力定出的高置信 Roll/Pitch 作为旋转伪观测先验，禁止写歪的旧全局地图反过来把当前姿态拉歪。
- **FAST-LIO2 与 IE-v2 失效根源**：FAST-LIO2 [5]/FAST-LIVO2 [4] 把 $\mathbf{g}^W\in S^2$ 入状态，实质是**让重力向量旋转去迁就写歪的静态地图**；IE-v2 改加单一全局 $\Theta$，但不同时刻写入的局部图块携带分段异构的历史倾角 $\Theta(t_k)$，单一 2 维状态欠参数化，且停车时"匹配系与写入系微偏→反复写入改歪平面法向→$\Theta$ 更偏"构成自激正反馈。

### 4. 针对你们系统的 3 个最有希望的地图管理框架
**方案一：关键帧/短子图锚定局部系 + 后台局部重力因子图 + 双缓冲换图（工程首选）**
- **除根机理**：废除世界系一次死写；点云按位移/转角门控存入关键帧局部系 $\{B_k\}$（或每 3–5 帧聚为短子图 $\{S_m\}$，子图跨度极短、内部倾角近似恒定，恰好克服"单一 $\Theta$ 概括不了异构局部图"）；停车不生成关键帧，彻底消灭静止重复写入正反馈。
- **与重力结合**：用**各关键帧/子图锚点独立的 Roll/Pitch 自由度 $\{\Theta_k\}$** 替代全局单一 $\Theta$；后台运行局部因子图（帧间 IESKF 相对位姿因子 + 固定 $\mathbf{g}^W$ 的 IMU 预积分/重力一元因子）。重力将近期锚点回正后，后台用最新锚点位姿重拼近邻局部 `ikd-Tree`/体素图，双缓冲原子交换前端地图指针，并同步对齐 IESKF 当前位姿规范。
- **代价**：**100% 保留现有 IESKF 前端**；后台 1–2 Hz 优化数十个局部锚点并重拼局部树，CPU 增约 10%–20%，改动集中在"关键帧点云缓存 + 双缓冲树指针切换"。
- **查重**：LTA-OM [10] 已实现 **FAST-LIO2 + 后台异步重建替换 ikd-Tree**，但仅由回环触发；D-LIOM [9] 有子图重力因子但非 IESKF。开环无回环下用后台重力因子图持续回正 IESKF 双缓冲局部图，兼具实用性与差异化（是否已有完全相同开环双缓冲实现未核实）。

**方案二：体素保留帧索引的滑窗 LiDAR-IMU 束平差（Voxel-SLAM / BALM2 式）**
- **除根机理**：采用自适应哈希八叉树体素图，活跃滑窗（如近 10 个关键帧）内的点在体素中保留 `(frame_id, p_body)`，不提前坍缩为静态世界坐标；每次迭代点云随窗口内各帧位姿同步移动，从根源上取消"旧地图是无误差真值"的假设。
- **与重力结合**：无需引入 $\Theta$；固定 $\mathbf{g}^W$，滑窗联合最小化 IMU 预积分残差与 BALM2 点簇二阶平面残差；对接出窗固化体素时可叠加 LIO-Mapping [14] 式旋转重力先验防止旧图反噬。
- **代价**：**无法维持纯滤波器架构**（IESKF 仅作帧间前端初值，局部地图核心需重写为滑窗二阶海森优化）；每关键帧耗时约 10–25 ms，工程重构量大。
- **查重**：FAST-LIO2 原团队已在 BALM2 [15] 与 Voxel-SLAM [16] 完整发表并开源，直接照搬会完全重复。

**方案三：克隆位姿滑窗 EKF + 首观锚点平面地标状态（LIC-Fusion 2.0 / MSCKF 式）**
- **除根机理**：在滤波器内克隆近 $M$ 帧历史位姿；短跟踪平面经 MSCKF [19] 零空间消元化为纯多帧相对几何约束（绝不落盘锁死），长跟踪主平面以**首观锚点帧 $\{A\}$ 下的 3 维最近点向量 $\mathbf{p}_\pi^A$** 增广入状态，保留状态与地图的完整交叉协方差 $P_{x,\pi}$。
- **与重力结合**：无需全局 $\Theta$；固定 $\mathbf{g}^W$，后续干净重力观测通过卡尔曼增益与 $P_{x,\pi}$ **自动回溯修正克隆锚点姿态 $T_A$ 及绑定平面**；须配 FEJ/可观性约束防止线性化点漂移注入假信息。
- **代价**：**严格保持单滤波器框架**；百维级状态更新仅数毫秒，但依赖显式大平面提取与帧间关联，牺牲了 FAST-LIO2 直接配准非结构化稠密点云的优势。
- **查重**：LIPS [20] 与 LIC-Fusion 2.0 [21] 已完成该框架建模与可观性证明，学术重复度高。

### 5. 对"一个体素只在首次观测时写入"的评价
- **现有实践**：KISS-ICP [12] 与 CT-ICP [11] 设体素点数上限（设 `max_points_per_voxel=1` 即严格首观写入，默认 20 满额拒收）；VoxelMap [1]/FAST-LIVO2 [4] 在点数达上限或平面协方差收敛后冻结更新。
- **正面作用（仅能止静止正反馈之血）**：可切断停车/蠕行时"带偏位姿反复覆写同一体素→法向渐歪→位姿更歪"的正反馈并限制内存（但用**位移/转角关键帧写入门控**能无副作用地达到同一目的）。
- **三大根本缺陷（无法消除长距倾角棘轮）**：① **锁死最差观测**：新体素首次被扫到多处于**视场远端边缘、大入射角或加减速/转向瞬态**，测距噪声与姿态倾角误差最大，首观封存等于永久拒绝后续近距正视与匀速阶段的优质观测；② **行进棘轮照常运转**：前进时新体素的首观位姿仍由"已锁死倾角的旧体素"配准得来，误差沿轨迹逐级前传；③ **动态鬼影永驻**：首观若打在行人/车辆上，该体素被永久占据并排斥后续真实静态背景。

### 6. 推荐排序与理由
**推荐排序：方案一（关键帧/短子图锚定 + 后台局部重力因子图 + 双缓冲换图） > 方案二（Voxel-SLAM 式滑窗体素 BA） > 方案三（LIC-Fusion 2.0 式滑窗平面状态 EKF）**
- **理由**：你们的症结不在 IESKF，而在 `ikd-Tree` 抹掉了"地图点→写入时刻位姿"的可回溯绑定。**方案一**以最小代码侵入完整保留 FAST-LIO2 高频稠密直接配准前端，靠关键帧门控根除停车正反馈，靠分段锚点+重力因子在开环下持续回正历史局部图倾角，且避免了方案二（推倒重来且与 Voxel-SLAM [16] 重复）和方案三（退化回稀疏平面提取且与 LIC-Fusion 2.0 [21] 重复）的高昂代价。

### 参考文献出处
[1] Yuan et al., *Efficient and Probabilistic Adaptive Voxel Mapping for Accurate Online LiDAR Odometry*, 2022, https://arxiv.org/abs/2109.07082
[2] Tsoi, *PV-LIO* (开源项目，无独立同名论文), 2023, https://github.com/HViktorTsoi/PV-LIO
[3] Wu et al., *VoxelMap++: Mergeable Voxel Mapping Method for Online LiDAR(-Inertial) Odometry*, 2024, https://arxiv.org/abs/2308.02799
[4] Zheng et al., *FAST-LIVO2: Fast, Direct LiDAR-Inertial-Visual Odometry*, 2024, https://arxiv.org/abs/2408.14035
[5] Xu et al., *FAST-LIO2: Fast Direct LiDAR-inertial Odometry*, 2022, https://arxiv.org/abs/2107.06829
[6] Hess et al., *Real-Time Loop Closure in 2D LIDAR SLAM*, 2016, https://doi.org/10.1109/ICRA.2016.7487258 (3D: https://github.com/cartographer-project/cartographer)
[7] Shan et al., *LIO-SAM: Tightly-coupled Lidar Inertial Odometry via Smoothing and Mapping*, 2020, https://arxiv.org/abs/2007.00258
[8] Koide et al., *A portable three-dimensional LIDAR-based system for long-term and wide-area people behavior measurement*, 2019, https://doi.org/10.1177/1729881419841532
[9] Wang et al., *D-LIOM: Tightly-coupled Direct LiDAR-Inertial Odometry and Mapping*, 2023, https://doi.org/10.1109/TMM.2022.3168863
[10] Zou et al., *LTA-OM: Long-Term Association LiDAR–IMU Odometry and Mapping*, 2024, https://doi.org/10.1002/rob.22337
[11] Dellenbach et al., *CT-ICP: Real-time Elastic LiDAR Odometry with Loop Closure*, 2022, https://arxiv.org/abs/2109.12979
[12] Vizzo et al., *KISS-ICP: In Defense of Point-to-Point ICP – Simple, Accurate, and Robust Registration If Done the Right Way*, 2023, https://arxiv.org/abs/2209.15397
[13] Chen et al., *iG-LIO: An Incremental GICP-Based Tightly-Coupled LiDAR-Inertial Odometry*, 2024, https://doi.org/10.1109/LRA.2024.3349915
[14] Ye et al., *Tightly Coupled 3D Lidar Inertial Odometry and Mapping*, 2019, https://arxiv.org/abs/1904.06993
[15] Liu et al., *Efficient and Consistent Bundle Adjustment on Lidar Point Clouds* (BALM2), 2023, https://arxiv.org/abs/2209.08854
[16] Liu et al., *Voxel-SLAM: A Complete, Accurate, and Versatile LiDAR-Inertial SLAM System*, 2024, https://arxiv.org/abs/2410.08935
[17] Whelan et al., *ElasticFusion: Real-Time Dense SLAM and Light Source Estimation*, 2016, https://doi.org/10.1177/0278364916669237
[18] Behley & Stachniss, *Efficient Surfel-Based SLAM using 3D Laser Range Data in Urban Environments* (SuMa), 2018, https://doi.org/10.15607/RSS.2018.XIV.016
[19] Mourikis & Roumeliotis, *A Multi-State Constraint Kalman Filter for Vision-aided Inertial Navigation*, 2007, https://doi.org/10.1109/ROBOT.2007.364024
[20] Geneva et al., *LIPS: LiDAR-Inertial 3D Plane SLAM*, 2018, https://doi.org/10.1109/IROS.2018.8594463
[21] Zuo et al., *LIC-Fusion 2.0: LiDAR-Inertial-Camera Odometry with Sliding-Window Plane-Feature Tracking*, 2020, https://arxiv.org/abs/2008.07196
[22] Qin et al., *LINS: A Lidar-Inertial State Estimator for Robust and Efficient Navigation*, 2020, https://arxiv.org/abs/1907.02233
