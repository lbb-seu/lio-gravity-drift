# Claude 独立调研：LIO 地图管理与"地图误差被锁死"（2026-12-08，未看 Carbon 的结果）

## 问题框架：地图管理要回答的三件事
1. 地图点以哪个坐标系、哪一时刻的位姿存储？
2. 地图自身的误差，是否进入配准权重（即地图是否带不确定度）？
3. 位姿估计事后被修正时，地图能否跟着修正？

FAST-LIO2 对这三问的答案是：全局世界系、写入时的后验位姿、零不确定度、永不修正。棘轮正是由这三者合起来造成的：地图被当成无误差的真值，LiDAR 把姿态锁到地图上，写入时的误差再被新地图继承。
**IE-v2 的 Θ** 等于在第 3 问上打了一个折扣补丁：用一个全局 2 维修正量，修正整张局部地图。

## 各类做法
| 类别 | 代表 | 存储系 / 时刻 | 地图不确定度 | 事后可修正 | 重力 / 倾角 |
|---|---|---|---|---|---|
| 持久全局点云 | FAST-LIO2、Faster-LIO | 世界系，写入时位姿 | 无，平面当真值 | 否 | 重力作为自由状态（S2），会被地图带走 |
| 带不确定度的体素平面 | VoxelMap（RA-L 2022）、VoxelMap++、C3P-VoxelMap | 世界系，写入时位姿 | **有**：Σ_pW = RΣ_pLRᵀ + R⌊p_L⌋Σ_R⌊p_L⌋ᵀRᵀ + Σ_t，**写入时的位姿协方差进入点协方差**，再传播到平面，成为残差权重 R_i | 否：收敛（约 50 点）后丢弃旧点、冻结平面 | 未讨论。**与当前状态的相关性未建模**：R_i 视为独立噪声 |
| 子图 + 可修正锚点（平滑器） | Cartographer、GLIM（Koide 2022/2024）、LIO-SAM、hdl_graph_slam | 子图局部系 | 子图内当真值 | **是**：锚点位姿在图优化中修正，子图刚性跟随 | GLIM：IMU 因子进入全局图，"reduces trajectory drift in four DoFs"；Cartographer 要求子图足够小，使子图内漂移低于分辨率 |
| 滑动窗口 / 地图点作状态 | LIC-Fusion 2.0（平面锚定在克隆上）、MSC-LIO、无图 MSCKF-LIO | 锚定到窗口内克隆 | 平面作为状态，或通过克隆相关性严格处理 | 窗口内严格；窗口外不保留 | 与 VIO 一样，滚转和俯仰可观；没有持久地图，因此没有锁死 |
| 机器人中心局部图 | FR-LIO（robocentric voxels） | 随传感器移动的有界数组 | 无 | 否 | 未讨论 |
| 前端重力约束配准 | Kubelka 2022（4-DoF ICP） | 世界系，roll/pitch 取 IMU | 无 | 否 | 配准时 roll/pitch 不动，Z 漂移降低约 30%。作者说明：要求 IMU 姿态准确，外参误差会使结果比 6-DoF 更差 |

## 与我们问题的关系（文献核对结论）
- **没有找到把"地图写入误差被锁死 → 倾角/高程棘轮"作为机理分析并在滤波器内处理的文献。**
  - 2026 年 9 月的 arXiv 2609.13675（"Does Online Gravity Estimation Matter?"）专门研究 FAST-LIO2 的重力在线估计，结论是同 IMU 的重力方向因子"can worsen both metrics"，不宜作为通用的 Z 漂移补救。但它完全没有讨论地图倾角或地图管理。
  - 这说明我们的问题定位有新意，同时也提示：单纯加重力观测而不处理地图，确实可能变差。这与我们 noTheta 的结果一致。
- **VoxelMap 的做法最贴近"地图管理"层面的修正。** 地图点带有写入时的位姿不确定度，LiDAR 就不能把姿态锁得比地图本身更准，重力观测因此有了发言权。它有两个缺陷：
  1. 写入时的姿态误差对同一帧的所有点是**共模**的，平均不掉。VoxelMap 把点当独立噪声处理，平面协方差随点数增多而收缩，会低估地图的倾角误差；
  2. 地图误差与当前状态的相关性没有建模。在静止或回访时，这正是我们的环 1、环 2 发生的地方。
- **平滑器路线（GLIM、Cartographer）是唯一"事后修正地图"严格成立的做法。** 代价是脱离纯滤波器，需要后端。
- **滑动窗口 / MSCKF 路线说明了另一点**：如果没有持久地图，倾角就和 VIO 一样由重力绝对约束，不会有棘轮；代价是丢失长时地图约束，XY 和航向会多一些漂移。

## 我的初步看法（待与 Carbon 对照）
FAST-LIO2 的地图有三个缺陷：持久、零不确定度、不可修正。任何根本修法都必须至少改掉其中一个：
- **(a) 给地图不确定度**：VoxelMap 式，但须正确处理"同一写入时刻的共模倾角误差"；
- **(b) 给地图有界的记忆**：滑动窗口 / MSCKF 式；
- **(c) 让地图可修正**：子图锚点 + 平滑器，GLIM 式。

我们的 Θ 是 (c) 的最粗糙版本：一个全局修正量。克隆方案是 (c) 在滤波器里的近似，Carbon 审核证明它很难做对。
倾向的顺序：(a) 改动最局部、保留滤波器，但需要先想清楚共模误差的建模；(c) 最严格，但改变系统架构。

## 来源
- VoxelMap：https://arxiv.org/abs/2109.07082 ；VoxelMap++：https://arxiv.org/pdf/2308.02799 ；C3P-VoxelMap：https://arxiv.org/html/2406.01195v2
- GLIM：https://arxiv.org/abs/2407.10344 ；Koide ICRA 2022：https://arxiv.org/abs/2202.00242
- Cartographer 文档：https://google-cartographer.readthedocs.io/en/stable/terminology.html ；https://google-cartographer-ros.readthedocs.io/en/latest/faq.html
- LIC-Fusion 2.0：https://arxiv.org/abs/2008.07196 ；MSC-LIO：https://arxiv.org/pdf/2407.07589
- FR-LIO：https://arxiv.org/pdf/2302.04031
- Gravity-constrained registration（Kubelka 2022）：https://arxiv.org/abs/2203.13799
- Online gravity estimation（2026）：https://arxiv.org/abs/2609.13675
- D-LIOM：https://cslinzhang.github.io/home/files/D-LIOM.pdf ；GaRLIO：https://arxiv.org/html/2502.07703v2
