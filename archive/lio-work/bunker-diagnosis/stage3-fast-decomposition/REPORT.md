# FAST旋转predict/update只读分解

**源码步序近似重建支持：最终pitch变化大部分发生在IMU预测步骤，更新全程净同向但较小；既不支持“全由雷达更新推歪”，也不支持“更新始终将预测拉回”。这不是根因证明。** 从第一条已有后验到最后一条，ZYX逐步pitch变化：predict **−17.507141°**，update **−3.428772°**，合计 **−20.935913°**。约83.6%/16.4%仅为此状态路径与欧拉表示下的代数份额，不能当IMU/雷达因果占比。若用户候选机制强调“预测主导累计pitch变化”，数值支持该描述；若强调真实bias主因或雷达几何错误，仍未定。

## 数据与源码步序

只读取全部90450条已有IMU缓存、9042条FAST TUM和同数mat_pre备份、9046扫描时间、既有KISS及RTK派生缓存。未读取bag、运行估计器、点云或地图；未修改源代码、results、参数。所有读入文件SHA256见analysis.json，末尾重新核对一致。复算：`docker exec lio-lab python3 /workspace/work/bunker-diagnosis/stage3-fast-decomposition/analyze.py`。

- laserMapping.cpp:368–424同步扫描；等待最新IMU覆盖scan_end，按原序消费<=scan_end；while使用旧imu_time判断的等时边界已检查，本数据没有IMU header恰等scan_end，故可用searchsorted复现分组。
- IMU_Processing.hpp:217–228在新组前插上次last_imu；:254–284逐对均值gyro，tail<last_lidar_end则跳过；首跨界对dt截为tail−last_lidar_end，**不重新插值gyro均值**；:300–309最后沿用最后一次均值以abs(scan_end−lastIMU)外推，并保存last_imu及scan_end。所有当前lastIMU均<=scan_end，因此这里外推时间为正。
- use-ikfom.hpp:46–60的旋转导数gyro−bg，bg导数0。因此当前pre bg是本扫描预测全程常数，等于前次更新后的bg（依据源码，日志没有独立post bg用于逐值验证）。积分`D=product Exp((pair_mean−bg_current_pre)*dt)`，`Rpred=Rprevpost D`，`U=RpredᵀRpost`。只算旋转，不传播协方差、不重做去畸变和更新。
- laserMapping.cpp:871–877跳首scan；IMU Process:348–388初始化后返回，:919建图后continue；日志前还可能因空点/<5点continue。实际9042条TUM严格对应scan index4…9045且连续，开始4帧没有可用后验日志，不能从日志证明其每个初始化/建图分支实际执行次数；第一条后验不追溯重建，**从第二条可用后验开始，共9041区间**。此后无未publish扫描夹在相邻日志之间。
- laserMapping.cpp:939–940的Euler是旧缓存，:962后才更新；当前mat_pre Euler对上一后验匹配误差最大0.000501°（SO3ToEuler使用57.3换度）。日志index由scan_end精确匹配和该缓存双重检查。**真实Rpred未保存，无法精确证明本重建等于原运行真实Rpred**。日志pre position/vel并非独立predR观测，未扩展成完整EKF。

输入IMU dt median .009999990s、mean .010001051s、max .010118961s；帧dt median .100024700s、mean .099999947s、max .144813776s。每帧积分dt合计严格匹配后验间隔；末段外推median .005188227s、max .009999514s。重建读取完整缓存且无下采样，分组覆盖所分析时段，首尾余下缓存不属于这些后验区间。**原运行是否接收了全部bag IMU，现有日志不能独立逐条证实；本重建假设原运行按缓存header顺序接收且没有丢输入。后验scan连续全覆盖不能替代IMU实际接收证明。**原始IMU记录header为积分时间，未用record时间。时序范围、分组端点、每步dt统计见JSON/CSV。

## pitch与旋转向量分开报告

`frames.csv`保存local predict/update SO3 log xyz及同一ZYX分支的prev/pred/post pitch；逐步差wrap到[−π,π)，本数据远离pitch奇异点。逐步pitch差相加严格等于后验pitch变化；SO3 log的Y分量不等于Euler pitch变化。local轴累计predict=[15.694, −91.187, −72.503]°、update=[−1.059, −4.456, .297]°，仅诊断，禁止将−91.187°当pitch漂移。几何回代`Rprev D U=Rpost`矩阵最大误差2.56e−15；这是数值/约定验证，并非真实predR验证。

|首IMU相对段/s|predict pitch变化°|update pitch变化°|净变化°|
|---|---:|---:|---:|
|0–150|−0.467|−2.045|−2.512|
|150–300|4.635|−0.956|3.679|
|300–450|−14.282|−1.931|−16.213|
|450–600|−11.256|0.176|−11.080|
|600–750|31.807|−1.204|30.602|
|750–结束|−27.944|2.532|−25.413|

更新有时反向修正（如450–600s），有时同向（如300–450s）。分步预测仍从每次已被历史更新改变的状态起算；不能将“预测阶段累计较大”解释成完全独立的IMU误差。更新也包含先验/协方差/线性化/惯性去畸变影响，不能等同纯雷达几何错误。

![decomposition](decomposition.png)

## 精度、边界与KISS对照

TUM四元数每个分量实际9位小数，归一化前范数误差max7.25e−10；归一化后重新编码/还原旋转差max7.58e−8°。半末位导致单端点角保守量级<2.3e−7°；即便按9041区间双端完全同向累积也约.0042°量级，不能解释17°分解。此上界用于量级核查，并非随机独立误差模型。

mat_pre不是固定6位小数，而是ostream默认**6位有效数字**（没有setprecision）。实际bg XYZ的半量化间隔max=[5e−8,5e−7,5e−9]rad/s；对每帧所有轴同时+/-半最小位，累计predict pitch分别偏移−/+0.0248775°。这是固定符号敏感性，不是对任意逐时量化误差的统计CI；Y单轴半末位×904s约.0259°。精度足以辨识十几度量级，不能据此声称小角修正逐值真实。

固定另算法在全扫描边界线性插值gyro、用截断边界梯形积分，累计predict pitch **−17.034738°**，与源码步序差+.472404°；单帧旋转差median .003789°、max .057652°。该替代只作敏感性，**不能宣称与FAST相同**。原步序沿用上一均值进行末段外推是主要需保留的实现细节。

`kiss-blocks.csv`按非重叠5/10帧（约.5/1s）在精确相同端点SO3插值KISS，保存KISS有限SO3增量、FAST真实post增量、predict/update local乘积（仅诊断）及将各步旋转向量运输到FAST块起点body系后的和。后者与KISS起点body轴对比，轴共置I为既有假设；运输和近似有限旋转，不能把不同body系local log直接相加称严格块旋转。0.5/1s预测−KISS平均Y速率分别−.0007563/−.0007535rad/s；Y RMS .003703/.002431rad/s。更新与该差点积为负的块占61.3%/65.6%，表现为多数块反向修正，但不是全程单方向保证；全程欧拉pitch更新仍净负，两项表达不矛盾。JSON保留XYZ均值/RMS。KISS是纯雷达姿态估计参考，**不是姿态GT**，不同world倾斜不能通过直接相减两种Euler消除；同端点相对旋转才用于这里对照。此对照不能判定预测误差和更新误差哪个真实。

验证：已通过known-bias抵消、非交换旋转composition、SO3 exp/log roundtrip、实际9位四元数往返，有限/单调/数量/扫描覆盖及源hash复核；py_compile、bash -n、git diff --check通过。npm run docs:build通过，日志及退出码见本目录validation.json；未运行算法业务测试，因为只新增离线分析产物，无估计器行为变更。没有2×2实验、++noise、metadata或硬件结论。
