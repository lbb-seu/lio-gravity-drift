# 原始点时间与接缝可测性审计（仅长包）

本次仅从只读 bag 定点读取8帧，未运行配准/估计器、未改参数/源码/原结果，不保存点云。`raw-audit.json` 保存布局、标量、每ring时间排序后的方位诊断及源SHA；`audit.py` 可复核。bag读取前后size/mtime_ns一致，未对大包全量hash。

选样在查看点云几何前固定：首IMU header起2.5s静止候选；既有RTK直行窗口125/240/495/815s的中点；RTK有效二次导数、水平速度≥2m/s、offset10..885s内按绝对heading-rate降序且相隔≥30s取3帧（862.99156/613.09156/665.49156s）。静止候选仅为候选，不宣称全场静态。

## 可以确认

8帧全部为organized 64×1024，point_step=48、row_step=49152、小端；ring为uint8且0..63，t为uint32。XYZ全部有限，但有限不代表有效回波（零点仍需排除）。t_min=0，max=99.684608..100.357632ms，1024个unique t；扁平数组63次t负跳变对应跨行，不是时间倒流。首末数组点的t恰为min/max，但属于不同ring，不能将这两点的XYZ距离当接缝误差。

每ring按t排序并排除≤1m点后，XYZ方位展开的主斜率约-3600deg/s，支持用时间而非笼统首末列识别扫描方向。部分ring近时间边界无>1m有效点，最早/最晚有效点的方位空缺可很大；报告中的early/late azimuth是各ring前/后10个有效点均值，不是同一表面接缝，也不是错误量。不能把大方位空缺或欧氏距离称1m断裂。观测record-header=114.063..125.264ms，header..header+max(t)有10个IMU样本；数值覆盖不证明驱动硬同步、时钟来源或header厂商定义。

## 源语义与实际参数

- FAST：`algorithms/fastlio2/src/FAST_LIO/src/preprocess.cpp:255-279` Ouster取每4点及4m过滤，t乘单位系数放入curvature(ms)；`laserMapping.cpp:366-399` end取**过滤后未排序back()**时间，过短时历史mean回退；`IMU_Processing.hpp:232-234,323-335`之后排序并以末状态补偿到扫描末LiDAR frame，使用内部IMU姿态、速度、加速度和外参。真实长包`results/bunker/20261110T123823+0800-fastlio2-20260720_151037/rosparams.yaml`：lidar_type3、timestamp_unit3、blind4、point_filter_num4、time_sync_en=false、offset0。
- DLIO：`algorithms/dlio/src/direct_lidar_inertial_odometry/src/dlio/odom.cc:510-529`以字段名称识别传感器；`:610-619` Ouster时间=header+t*1e-9f；`:664-678` computeTimeOffset将首个unique点时间移至header、取unique时间中位作scan_stamp，并非估计IMU时钟偏差。`:694-728`由prev_scan_stamp、内部pose/vel积分各点，点先入world frame，中位帧为prior；积分失败返回统一T_prior变换且deskew_status=false。`:450-455`发布云header沿用输入header、frame_id为odom；不能误当扫描末sensor frame。实际长包`results/bunker/20261110T122250+0800-dlio-20260720_151037/rosparams.yaml` deskew=true、computeTimeOffset=true。
- KISS v1.3.0：`algorithms/kiss-icp/kiss-icp-1.3.0/cpp/kiss_icp/core/Preprocessing.cpp:58-86`按传入有效点t的minmax归一化，exp((u-1)*log(last_delta))变换到末帧，再范围过滤；`python/kiss_icp/kiss_icp.py:45,71-72`使用上一帧delta，处理当前帧后才更新delta。`scripts/kiss-icp/run.py:32-43`按stride解码t/XYZ、有限过滤、TUM=header+max(t)*1e-9。实际全包`results/kiss-icp/20261111T125919-20260720_151037/config.json`默认deskew=true。TUM连续位姿差可恢复先前delta代理，但四元数/文本精度且缺实际内存中间量，若重建必须标注reconstructed KISS reference，不能称实际FAST/DLIO云。后续受限代理见下节。

## 不能确认与下一步

当前三算法历史逐帧实际deskew云未保存；DLIO地图不等于逐帧deskew云，FAST此前PCD清理不应恢复或补造。TUM+IMU/bias日志不足恢复FAST/DLIO原始内部速度、加速度、prior/path状态，所以不能由离线重建验证实际去畸变。

先行标量审计没有尝试表面检测；下述补充才实际测试候选。不能将未测试等同“不可测”。仍不能报告raw-vs-actual或cm误差真值；真实算法输出需要后续有限短时诊断capture。可在获准后的同8帧附近、足够初始化上下文重放中，对实际输出在内存统计：统一到扫描参考frame，同ring邻域与跨ring局部面一侧拟合/另一侧预测，先检查二维覆盖、法向稳定、遮挡/量程跳变并报全部拒绝数；只保存标量和小2D图，不dump云文件。受限回放不是当前授权，此次未执行。

## 预去畸变+全t0的可行性风险（未执行）

FAST冷启动全t0使历史mean一直0，从而end从真实扫描末变header；无现成native deskew开关，需显式隔离适配/插桩，保持真实begin/end并跳过逐点补偿，不能简单清t。DLIO只要t字段存在仍识别Ouster，不会因全0触发detect失败；会只剩一个unique时间，参考变header；删t/改名才导致UNKNOWN并关闭deskew。显式deskew=false也在odom.cc:550改用header，因此需将输入header统一至预去畸变所选参考且同步轨迹时标。KISS当前adapter拒绝零时间跨度，官方native minmax零跨度也不可直接使用；需显式deskew=false并保留独立真实输出时间。以上均需避免双deskew，不能将t0实验当只改变几何、其他时间语义不变的单变量实验。


## 补充：两帧实际连续表面候选检测与KISS数学代理

按成本上限仅测试既定静止候选2.5s与首直行127.5s，不增加择样。`proxy.py`调用现有KISS venv官方native preprocess（未装依赖、未调用registration），使用当前帧i之前的`inverse(T[i-2]) @ T[i-1]`，当前i的pose只用于时间匹配，不用于delta。两帧相邻pose时间间隔分别99.894/99.876ms与99.824/100.123ms，header+max(t)匹配误差<10µs；delta平移分别约[-.002566,.001071,.000434]m和[1.264591,-.030911,.151641]m。TUM文本精度与原内存精度不同，明确标记**reconstructed KISS reference**，不是历史actual输出，更不是FAST/DLIO验证。

为保持索引，native计算时仅将范围阈值临时传为min=-1/max=1e9，再对原始/代理两云取共同有效mask；数学deskew本身仍是锁定源的exp((u-1)log(delta))。分析mask要求原始和代理均1..100m（其中1m是本诊断排无效近点门槛）；这不是运行baseline的min_range改参。检查identity delta synthetic输出不变，所有结果有限；云仅在内存。

实际尝试固定8个ring带（每带8线）×首/末各8时间列，双向一侧拟合另一侧预测。门槛在程序中固定，不按cross残差筛选：每侧≥24有效点；≥4对边界ring且方位gap≤8°；侧内相邻有效距离跳变≤0.5+0.05range；协方差lambda1≥0.0025m²、lambda1/lambda2≥.02、lambda0/lambda1≤.05、lambda0≤.01m²。拒绝记录保留全部，不能将跨不同表面的残差作为误差。

两帧各8候选，**实际合格均0/8**。静止候选有7带出现侧内量程边缘、7带不够平面、3带rank/coverage不足、1带点数/边界方向不足；直行分别5/5/4/4带（拒绝可重叠）。`proxy-audit.json`保留候选点数、法向|z|、特征值及未通过patch的双向预测诊断；这些未通过值不作为可比误差分布发布。动态未能独立排除，因此即使通过几何门槛也只能称continuity proxy。

这个结果只说明两帧固定局部窗口在本保守几何门槛下没有合格连续面，**不说明整包接缝不可测，也不支持raw与KISS谁更准**。没有合格法向集合，无法宣称检验对水平运动可观；若只有ground法向则主要只敏感垂直变形。没有根据残差放宽门槛或换点找误差。用户讨论的是首末时间列，本报告的flatten首末说明仅是数据存储陷阱，不推断用户拿错点。
