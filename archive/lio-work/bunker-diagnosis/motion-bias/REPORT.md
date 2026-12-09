# 长包运动分解与已有状态日志核算

只读取 20260720_151037 的既有结果，不运行估计器、不更改参数。可重跑：`docker exec lio-lab python3 /workspace/work/bunker-diagnosis/motion-bias/analyze.py`，再运行同目录 `bias.py`。使用容器已有 numpy/matplotlib，没有新增依赖。JSON保存实际读取文件SHA256；CSV保存全时序。脚本仅向本目录写文件。

## 1. 姿态与运动方向

以实际姿态时间 t 为中心，用线性插值位置 p(t±W/2) 做总宽 W=0.5、1.0s 差分；中心直接使用同一条原始四元数，无需姿态插值，也不把端点姿态当中点。计算 `v_s=R(t)^T v_world`，剔除速度≤2m/s、窗口跨越>0.25s轨迹缺口和端点不足的样本。距离用完整RTK三维折线累积，在姿态时刻插值，四段等里程。输出系DLIO为sensor，FAST/BIEVR为IMU，KISS为LiDAR；没有vehicle_to_sensor，不把x命名为已确定的车前向。

方向倾角定义 `atan2(v_sz,hypot(v_sx,v_sy))`；有符号z/x比仅在abs(v_sx)>2m/s时报告于JSON四段。所有轴的统计、样本数、百分位、首末值均在motion.json。**这不是姿态真值比较。**

|算法|1s v_s x/y/z中位 m/s|倾角中位 °|倾角5–95% °|0.5s中位 °|四里程段倾角中位 °|
|---|---|---:|---|---:|---|
|DLIO|9.456 / -0.218 / 1.062|6.388|6.129–6.608|6.392|6.422,6.397,6.383,6.355|
|FAST|9.454 / -0.219 / 1.058|6.389|6.124–6.631|6.391|6.414,6.387,6.379,6.377|
|BIEVR|9.462 / -0.203 / 1.066|6.430|6.165–6.677|6.434|6.466,6.441,6.411,6.410|
|KISS|9.454 / -0.213 / 1.053|6.363|6.004–6.728|6.363|6.386,6.367,6.357,6.347|

四算法的运动方向在各自输出传感器系高度相似，约+6.4°，随里程基本不变，绝非仅三LIO出现的大幅不同方向。v_s z约1.06m/s不能称近零，但也不能单凭它证明LIO垂向速度积分发散：KISS也同样，安装倾角/坐标轴未知，固定传感器安装姿态可产生非零v_s z。相同估计R/p高度相关，姿态倾斜与位置速度误差不能作为两个独立观测；这两类机制可共同存在。稳定的传感器系方向同时伴随LIO世界姿态显著变化，为继续追查世界姿态/重力状态提供证据，不能唯一定位原因。

|算法|起始roll/pitch °|末端roll/pitch °|
|---|---|---|
|DLIO|0.607 / 4.390|-7.805 / -25.549|
|FAST|-0.021 / -0.022|-20.409 / -20.958|
|BIEVR|0.477 / 4.297|-43.185 / -23.543|
|KISS|0 / 0|-2.699 / -1.406|

roll/pitch用ZYX欧拉角，从原始姿态和既有仅yaw+translation对ENU旋转后的姿态分别计算，两者数值一致（检查<1e-8°）；没有使用full SE3把倾斜消掉。仅yaw坐标表达不能保证world原本重力对齐：DLIO初始化旋转加速度到+Z并使用固定标量gravity；BIEVR初始姿态也有约4.3° pitch，但后续优化gravity_dir，world的-Z未必一直等于重力。FAST源码IMU_init设初始rot=I、gravity=-mean_acc/|mean_acc|*g，初始world实为初始IMU方向，gravity一开始就偏离-Z约4.33°；KISS以初始LiDAR为world，不使用IMU重力。因而FAST/KISS原始Z与RTK Up比较还混入初始安装倾角，不能笼统把三LIO world都称严格gravity aligned。

RTK固定10m/30m窗口以高度差除以三维路径距离再atan，按中心速度>2m/s、窗口平均速度>2m/s筛选，得到中位-0.449/-0.454°，5–95%为[-2.223,1.543]/[-2.101,1.502]°。它是经过窗口平滑的**天线轨迹坡度量**（小角度近似路面坡度），不是车身pitch或姿态GT；RTK杆臂、安装角、车体俯仰动态未知。10m与30m不是额外估计器实验。原始累计路程含RTK抖动，未对累计路程去噪。所有RTK相邻间隔小于0.25s，当前窗口没有跨GT时间缺口。

图 motion.png、rtk-grade.png；原始与yaw-only姿态相等所以只画一组，未将RTK坡度当姿态真值叠加。

## 2. 偏置与重力：现存日志实证

DLIO/BIEVR日志包含逐dashboard bias，分别提取9014/9043组；时间为dashboard自己的Elapsed Time/Elapsed（不是强行关联成逐pose同一状态）。DLIO打印8位小数，BIEVR dashboard只有3位小数，gyro缓慢变化可能被量化掩盖。FAST是**扫描更新前的预测状态**，不是后验状态。

|算法|ba起始→末端 [m/s²]|bg起始→末端 [rad/s]|
|---|---|---|
|DLIO|[-.004686,.000506,.059631] → [-5,1.320923,1.062671]|[-.083702,-.120602,.005552] → [-.082132,-.119953,.005796]|
|FAST|[0,0,0] → [-.962432,.873779,.097096]|[-.083076,-.119465,.005393] → [-.081964,-.119456,.005512]|
|BIEVR|[-.003,0,.041] → [.101,-.043,.079]|[-.083,-.120,.006] → [-.082,-.120,.006]|

DLIO ba各轴范围x[-5,4.634]、y[-5,5]、z[-.0255,2.847]m/s²，实际触及±5。odom.cc:1347对ba作逐轴限幅，当前归档rosparams的abias_max=5，符合饱和而非可解释为“小bias”。FAST ba范围x[-3.762,.250]、y[-1.514,2.330]、z[-.0289,.491]；BIEVR x[-.620,.295]、y[-.637,.658]、z[-.011,.111]。完整趋势见bias.png及CSV/JSON；不能从末端较小值推断中间一直小。

FAST runtime_pos_log_enable=false关闭mat_out/pos_log，但laserMapping.cpp:939无条件写Log/mat_pre.txt，列为elapsed、Euler、position、extrinsicEuler、extrinsicTranslation、velocity、bg、ba、gravity，共25列。现存mat_pre有9042行，与长包TUM相同，elapsed .399697→904.5s，mtime始末与12:38启动/12:53结束相符；逐行预测position与对应TUM后验position差中位.0159m、95%.0582m、最大.1285m，确认归属本次长包，不能因开关false就断言没有FAST bias日志。pos_log/imu/mat_out当前确为空。

FAST记录gravity从[.733647,-.102650,-9.78099]变为[-1.41546,-3.45789,-9.06951]m/s²，对world -Z夹角4.331→22.390°，95%分位21.350°。这是状态中gravity方向变化的直接证据，比只由轨迹猜测强；仍不能唯一证明它是根因或分离bias/姿态/约束的因果贡献。DLIO以固定9.80665标量gravity作用world Z，没发现独立gravity向量时序；BIEVR源pipeline.cpp确实优化gravity_dir，但dashboard未打印其向量，不能从pose唯一反推它，现有归档日志不足以核算BIEVR gravity时间序列。KISS不使用IMU，没有gyro/accel bias或重力状态可核算。

初始化gyro bias约[-.084,-.121,.006]rad/s被算法估计，不能直接把原始gyro均值当未补偿角速度。重力方向、姿态与加速度bias在运动约束不足时会耦合；9.8sin(16°)≈2.70m/s²只能说明量级，不能断言滤波器必然把这一值吸收到ba或唯一对应16°错误。

## 验证与限制

刚体合成运动已检查Qᵀ(Qv)=v，最大误差<1e-12；每条速度满足旋转前后范数一致<1e-8，时间严格递增、数组有限、每段统计非空。0.5/1s敏感性结果如表，非瞬时差分噪声造成的单窗现象。没有姿态GT、vehicle_to_sensor、实测LiDAR–IMU标定或独立bias真值，不声称完成根因识别。

完成检查：两份JSON列出的13个输入引用SHA256在分析后复核仍相同；本代理仅新建motion-bias目录产物，未编辑results/源码/参数。`npm run docs:build`、`bash -n start.sh`、`git diff --check`全部通过。分析脚本及刚体数值校验通过。未重跑任何算法；BIEVR gravity时序无记录，未验证。

## 补充：Z残差增长与速度/高频幅值关联

读取ground-vibration既有90个10秒窗口，源码确认起点为首个IMU header+offset_s，同绝对header时间线关联TUM/RTK，不读取bag。窗口端点位置线性插值，以估计ΔZ−RTK ΔUp除以10s得到dz/dt，除以窗口RTK三维路程得到dz/ds；yaw与平移不改变ΔZ。仅保留完整端点覆盖、窗口中位速度≥2m/s且RTK路程>20m的窗口。以下为有符号残差增长率的描述性Pearson r，无显著性检验。

|算法|N|速度 vs dz/dt|速度 vs dz/ds|acc HF RMS vs dz/ds|gyro HF RMS vs dz/ds|
|---|---:|---:|---:|---:|---:|
|dlio|88|0.294|-0.006|-0.157|-0.156|
|fastlio2|88|0.270|-0.039|-0.144|-0.141|
|bievr-lio|88|0.380|0.098|0.011|0.013|
|kiss-icp|88|0.025|-0.220|-0.276|-0.271|

HF取既有>=10Hz向量RMS。这些相关没有消除随时间变化的平滑漂移、路段、速度与振动互相关，且窗口样本存在时序相关，不能推导振动引起Z漂移或独立速度效应；每米增长率避免单纯速度乘法关系，但仍受分母与车速耦合。FAST/KISS world轴限制仍适用。窗口记录与r/N见correlation.json。为防未来运行覆盖，FAST原始mat_pre完整只读复制到source-mat_pre.txt，原路径/mtime_ns/两份一致SHA256见source-mat_pre-identity.json；源文件未改。
