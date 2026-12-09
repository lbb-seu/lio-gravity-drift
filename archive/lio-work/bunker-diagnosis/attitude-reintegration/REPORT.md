# 保留每步传感器位移和 yaw 的离线姿态重积分

只用原三条长包 baseline TUM、90450 条原始 IMU 缓存及现有 RTK 小文件；没有读取 bag、重跑任何估计器、修改源码/配置/results/原TUM。所有新增产物只在本目录。不是将约束写入算法的实验。

## 预先固定的方法

区间起点定义：原 sensor-to-world `R_i`，`δs_i=R_iᵀ(p_{i+1}−p_i)`；用原ZYX yaw和新roll/pitch构成`R′_i`，`p′_{i+1}=p′_i+R′_i δs_i`。起点位置保留原值。原局部位移全部三分量保留，没有令传感器Z位移为零，没有修改步长、尺度、yaw或时间。初始化新world规定Z向上，与各算法原world间是人为的ZYX分解替换：FAST初world为IMU，DLIO约重力初始化，BIEVR又估gravity；原yaw在旧倾斜坐标的意义不同，因此本操作不等于一个已标定的真实姿态修复。

A（独立IMU构造）：原始specific force不减LIO估计ba，采用真实header时间上的分段线性信号**精确时间积分**，中心3秒均值，5秒预固定敏感性；静止force向上，`roll=atan2(fy,fz)`，`pitch=atan2(−fx,hypot(fy,fz))`，使`R′ f`指向world +Z。中心窗使用未来样本，是离线非因果诊断。边界裁短窗口，不外推信号，实际窗口宽度输出CSV/JSON。转弯、加减速、竖向动态、bias会污染meanacc；未用RTK构造或选A参数。

B（明确为RTK-assisted diagnostic）：使用既有RTK每时刻±1秒二阶OLS的**完整ENU**加速度，再中心3秒积分均值，`f_corr=meanacc−R_originalᵀ a_RTK_mean`后按A求姿态。使用原R转ENU加速度而非将纵向a减IMU x，未假定vehicle-to-sensor。原R可能错误，且平滑时姿态变化使此单次近似并非严格传感器运动方程解；没有迭代或真值调参。B消费GT，有真值泄漏，不能作为独立精度或可部署修法；杆臂、时钟、bias未知也未补偿。B仅作条件敏感性，不能因此证明动态已正确扣除。

A3中点敏感性以相邻原四元数的中点SLERP定义原R、原yaw和局部δs；同一中点的新R应用于整段位移。它保留**中点**原yaw，区别于主方法的起点yaw。导出TUM的每行姿态用于该行的出发区间；中点版为区间代表姿态而非原pose时刻姿态，末行姿态没有出发位移，仅填最后时刻IMU tilt及原yaw。所有导出TUM均为派生诊断，不是估计器输出。

## 公平评测

为包含B且完全禁止外推，先取IMU与有效RTK导数范围内连续原pose，各算法所有版本使用完全相同的RTK配对。最近距离≤0.05秒，候选按距离排序贪心一一唯一关联；无时间偏移/尺度优化。yaw+XYZ translation对齐只绕Up转，不拟合roll/pitch；主报ZRMSE及有符号末残差，同时保存均值/最大绝对值/首残差、无平移拟合的首尾ΔZ误差。Z均值因全程平移拟合约为0，不能解释为无系统误差。SE3 ATE仅JSON补充。各算法之间匹配子集略不同，不作算法排名。

|算法|匹配数|原baseline ZRMSE m|A3s m|A5s m|A3s中点 m|B RTK-assisted m|
|---|---:|---:|---:|---:|---:|---:|
|dlio|8304|823.269|34.108|33.927|33.393|36.246|
|fastlio2|8993|655.052|34.233|34.010|33.532|36.128|
|bievr-lio|9026|968.605|36.177|35.957|35.455|38.376|

原整段既有DLIO/FAST/BIEVR ZRMSE约823.943/655.668/969.369m，与上表差异来自本次共同覆盖截取/配对，不能直接混列作完全相同样本。3/5秒和起点/中点结果相近，不是挑选最优窗；B在本设置并未进一步改善。

|算法|版本|最大绝对Z残差 m|末Z残差 m|首尾ΔZ误差 m|路径长 m|
|---|---|---:|---:|---:|---:|
|dlio|baseline|1232.365|1232.327|2303.024|8005.348|
|dlio|A_meanacc_3s|68.755|44.769|113.511|8005.348|
|dlio|A_meanacc_5s|68.401|44.558|112.945|8005.348|
|dlio|A_meanacc_3s_midpoint|67.354|43.830|111.170|8005.348|
|dlio|B_RTK_assisted_originalR_singlepass_3s|66.173|47.302|111.242|8005.348|
|fastlio2|baseline|994.357|994.350|1812.763|8001.400|
|fastlio2|A_meanacc_3s|68.012|45.904|113.901|8001.400|
|fastlio2|A_meanacc_5s|67.592|45.611|113.189|8001.400|
|fastlio2|A_meanacc_3s_midpoint|66.648|44.967|111.600|8001.400|
|fastlio2|B_RTK_assisted_originalR_singlepass_3s|64.318|48.841|110.926|8001.400|
|bievr-lio|baseline|1317.787|1317.783|2625.768|8012.035|
|bievr-lio|A_meanacc_3s|71.856|48.337|120.181|8012.035|
|bievr-lio|A_meanacc_5s|71.443|48.048|119.478|8012.035|
|bievr-lio|A_meanacc_3s_midpoint|70.428|47.379|117.794|8012.035|
|bievr-lio|B_RTK_assisted_originalR_singlepass_3s|68.916|52.369|119.244|8012.035|

## 判读与限制

用相同局部位移及yaw、更换meanacc倾斜后，三原版轨迹在此段的高程残差显著缩小至约34–36m。它表明**已有局部位移与此种姿态选择的组合在这段更兼容RTK高程**，支持继续研究姿态/重力/bias耦合。不能证明原局部位移正确、姿态是唯一根因或实际加入约束会同样改善：原姿态和位移共同估计，速度/侧向/高程误差可能相关并抵消。传感器系约6.4°运动方向不是位移真值证据。A仍有几十米残差且动态/标定未分离，B有GT泄漏及原姿态循环依赖，不能据此宣布已修复算法或硬件。

`*-timeseries.png`包含原新高程、原新Z残差、roll/pitch及meanacc norm；`*-geometry.png`给RTK与原/A/B的XZ、YZ和XYZ，平面同米比例，3D各轴相同数值跨度。ENU叠图经过各版本自身的yaw+translation拟合，不能解释为原坐标直接相等。CSV记录逐区间姿态、force norm、实际窗口宽度。

## 可复算与验证

```sh
docker exec -e OMP_NUM_THREADS=1 -e OPENBLAS_NUM_THREADS=1 lio-lab python3 /workspace/work/bunker-diagnosis/attitude-reintegration/analyze.py
```

脚本只读缓存/小文件，使用已有numpy/matplotlib，无新依赖。输入SHA256、size、mtime及前后哈希一致记录在summary.json。合成任意roll/pitch/yaw的specific force符号恢复、纯转动零位移检查通过；各TUM时间严格递增/有限；不修正的重积分恢复原轨迹至数值误差；每步位移模长及代表时刻yaw保持断言通过。全部计算在单线程设置，未运行算法。硬件坐标重合是用户单位外参假设，metadata、vehicle外参、真实bias/姿态、RTK杆臂和时间偏移仍待确认。

补充放大图 `*-corrected-detail.png` 单独展示A/B与RTK，避免baseline千米尺度遮蔽几十米残差。项目要求 `npm run docs:build`、`bash -n start.sh`、`git diff --check` 及脚本编译全部exit 0，详见validation.json和docs-build.log。
