# 第二阶段：已有状态时序与实际配置只读核对

结论：已有状态没有显示稳定的“bg变化加快→固定延迟后tilt增长”关系；5/10秒敏感性相关很弱且最强lag不稳定。DLIO ba触±5时倾角并未普遍停止变化。FAST在线外参在实际长包归档中已经false，“关闭在线外参”没有可实施的开关变化。本阶段没有改参数或运行估计器。

只读取既有TUM、RTK、dashboard CSV、FAST完整mat_pre备份、scan-times缓存以及归档参数与源码。`analyze.py`在容器numpy/matplotlib运行，输出`analysis.json`记录所有数值输入SHA256，结束复核哈希不变。`state-distance.png`为统一RTK三维累计里程5×3面板（bg、ba、姿态/FASTg、tilt增长率、Z residual每米增长率）。KISS未当姿态GT。每算法5/10s CSV包含有效掩码与完整时序，all-axis clip运行及前中后统计见JSON和`clip-runs.csv`。

## 时间、定义与固定规则

DLIO源码odom.cc:771 first_scan_stamp取首点云header，:678 scan_stamp取中位点时刻，:840 elapsed=scan_stamp−first_scan_stamp，:1910只打印2位小数。首header来自既有scan-times，为1784535039.0004845。TUM经ROS odom header输出的时间却是imu_stamp（:324），**不是精确同一scan_stamp**；逐行TUM−dashboard elapsed−首scan header为50.7–167.9ms（dashboard量化与异步debug/publish也在其中），不能把同数量9014行当逐值同状态。本图将bias按自己的dashboard绝对scan时间、姿态按自身TUM/IMU header绘于共同RTK轴；5/10s窗口远长于该时间偏差，但不能解释亚秒因果。

BIEVR utils.cpp:65–68 elapsed为当前header减首dashboard header，pipeline.cpp:176同次header输出；9043行与TUM一致，elapsed+首TUM时间重建header有3位小数量化。FAST9042行与TUM/既有FAST scan end逐行一致；elapsed是scan begin减first_lidar_time，不能直接当scan end。FAST本分析直接用逐行TUM scan-end header配bg/ba/g_pre。Euler缓存上一后验姿态，故未用mat_pre Euler；图用真正TUM后验姿态，g是本次pre状态，明确不是精确同状态R_pre/g_pre。前阶段已核实前帧Euler误差约0.000501°。

几何tilt=acos(Rzz)为sensor/IMU z轴对world Z夹角，非pitch绝对值；roll/pitch为ZYX欧拉角。FAST world初始化R=I、g=−mean(a)/norm(a)*g，初始world不保证重力对齐；其g对−Z从4.33°增到22.39°仅是状态变化证据。DLIO先对齐重力，之后使用固定标量9.80665；BIEVR优化gravity_dir而没有日志向量，world-Z tilt不能等同重力方向误差。

事先固定总宽5/10s中心端点差分（线性插值，不外推），剔除窗口平均RTK速度≤2m/s、端点缺覆盖、跨>0.25s姿态间隔；Z residual增长=(ΔZ_est−ΔUp_RTK)/ΔRTK三维里程。初始位置平移不影响差分。bg变化用三轴差分范数；固定事件为bg变化率>2e−5rad/s²或abs(tilt率)>.05°/s持续≥5s，完整事件列表保存在JSON，不为对齐任何事件修改阈值。lag固定搜索−30…30s，1s格；正lag指tilt落后bg。窗口高度重叠、未作独立性或显著性检验；仅描述状态间相关，绝非gyro残余驱动因果检验。

|算法|tilt首→末 °|5/10s bg变化范数 vs有符号tilt率r|5/10s最强abs相关lag,r|5/10s最大bg变化与最大abs tilt率时间差 s|
|---|---|---|---|---|
|DLIO|4.43→26.64|.151 / −.037|−2,.158 / −26,.221|−27.3 / −25.0|
|FAST|.03→28.93|.012 / .035|−4,.111 / −16,−.092|177.5 /177.6|
|BIEVR|4.32→48.05|.121 / .008|1,.122 /22,−.110|593.0 /567.8|

BIEVR bg仅打印.001rad/s，平滑导数受量化强烈影响。表不支持共同固定延迟机制；弱相关也不能否定真实未观测bias残余。raw初bias大不能独自证明硬件正常或损坏。

## DLIO全部触限段

odom.cc:1346–1347逐轴min/max限制ba（实际abias_max=5），打印8位小数，使用半个末位5e−9容差检出全部121个axis/sign连续运行段，其中41段持续≥1s。每段取限前10s、限内、限后10s有效样本的5/10s平滑导数中位；短段的中心窗跨出触限区，不把它当区间内独立瞬时导数。JSON与CSV逐段保留零/不足样本数，不丢掉首次短触限。轴不同或重叠触限不可当独立实验。

首次x=−5发生475.15–475.95s；5s倾角率前/中/后为−.022/.376/.243°/s，Z增长.502/.548/.535m/m。首次持续≥1s是484.95–485.95s：.254/−.027/.052°/s，Z增长.535/.543/.569m/m。另492.85–494.15s限内倾角率+.444°/s，514.65–516.25s+.569°/s，已反例否定“触限后tilt总停止”。最长y=+5在735.65–793.95s，限内tilt率−.163°/s而roll+.272、pitch−.362°/s，Z仍+.255m/m；几何tilt减少也不等于姿态各轴固定或恢复真实重力。asin(5/9.8)约31°仅单分量静态量级，不是此逐轴observer限幅带来的硬倾角界限。

## 实际长包配置与源码语义

来源均为`results/bunker/*-算法-20260720_151037/rosparams.yaml`；BIEVR另有同目录params.yaml（实际加载路径见运行归档），不能以启动脚本的可选默认代替run值。源码路径在algorithms/对应算法/src下。

|算法/字段|本次值|代码含义、单位与位置|
|---|---|---|
|FAST acc_cov / gyr_cov|.1 / .1（逐轴）|laserMapping.cpp:777–778读取、:821–822 setter；IMU_Processing.hpp:280–283直接赋Q对角，非std、不平方。输入加计m/s²、gyro rad/s，对应瞬时测量噪声协方差量纲；连续噪声密度语义未在参数文档严格标定，不能套硬件datasheet值。|
|FAST b_acc_cov / b_gyr_cov|.0001 / .0001|laserMapping:779–780、823–824；Q直接赋对角，是bias导数噪声协方差，非std。IKFoM esekfom.hpp:378/381用(dt G)Q(dt G)ᵀ，等效本步增量含dt²，不是自动连续谱密度Qdt。ba导数量纲m/s³，bg导数rad/s²，Q为其平方；不能不顾离散化按通用random walk数值直接对照。|
|FAST初始bg/ba/gravity P|bg各轴1e−4、ba各轴1e−3、gravity切空间两维1e−5|IMU_Processing.hpp:204–211；状态排序use-ikfom.hpp:13–21，协方差非std。gravity是S2流形切空间，不能把此两维数直接当xyz m²/s⁴。滤波器其余初P默认为I（esekfom.hpp:138）。|
|FAST外参/时间|I/0，extrinsic_est_en=false；time_sync_en=false、offset=0s|归档实际值；laserMapping.cpp:770、789。已经关闭在线外参，无“再关闭”的变更。|
|DLIO测量noise / bias RW /初始P|无等价EKF配置|非线性几何observer；odom.cc:1335–1353以dt乘状态误差反馈更新bias，不按Q传播。不能把增益叫IMU noise std或randomwalk。初始ba/bg由3秒静态校准，非已配置高斯先验协方差。|
|DLIO Kab / Kgb / ba, bg max|2.25 /1；5m/s²、.5rad/s|实际归档；odom.cc:299–302读取，1346–1353更新并逐轴clip。Kab/Kgb为observer反馈增益，非RW。拟议abias_max=3或.3均未实施。|
|DLIO外参/时间/重力|I/0固定；computeTimeOffset=true；approximateGravity=true，9.80665m/s²|:193、666–667把点内首点时间对齐到sweep header，是每帧点时间处理，不是估计可优化IMU–LiDAR offset；没有在线外参状态。|
|BIEVR measurement noise / bias RW /初始bias P|无等价字段|inertial_factor.cpp:24–27直接积分误差，未发现协方差白化；pipeline.cpp:307–325窗口共享ba/bg和gravity，固定pose仅优化速度/bias/g；不能把窗口共享参数当逐时bias RW。初始化t_init=.2s，窗口10s来自归档params。|
|BIEVR gravity prior|5（源码固定默认，经加载器无覆盖项）|pipeline.h:39、pipeline.cpp:329–333每次优化以当前gravity_dir构造prior，prior_factor.cpp:10–12直接 residual=5*(value−prior)，平方成本权重25，非协方差或RW。无等价初始g协方差。|
|BIEVR外参/时间|I/0固定；未发现在线外参或offset优化字段|stage1-metadata已核对；metadata与实际驱动时钟配置未知，不等于证明传感器同步正确。|

FAST若将.0001协方差“降低100倍”，对应标准差降低10倍；若标准差降低100倍，对应协方差降低10000倍。两者不是同一提议，本次均未实施。硬件具体型号/metadata尚未知，不能拿OS1 generic datasheet作实值判定。

源码未发现现存完整逐帧registration退化指标可与事件直接结合；FAST runtime_pos_log_enable=false，不伪造有效点/残差时间序列。未读取点云、未算新退化指标；是否另有stdout有效点文本由主任务独立核对。静止初3s RTK前阶段已支持static；平台车型没有metadata，不能由Bunker目录断言履带。

本分析支持姿态/重力/bias耦合异常仍需研究；既有状态相关与限幅现象不决定根因。需要后续授权的固定对照实验才能判断参数机制/外参/时间/退化的因果贡献。本次业务源码/参数未变，业务算法测试不适用；项目构建与shell/diff检查由主任务统一执行。
