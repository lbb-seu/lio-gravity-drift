# FAST 有效 A：Y gyro bias 与重力方向只读核对

只用既有缓存和结果，未读 bag、未运行估计器、未修改原结果/配置/源码。重算：`docker exec lio-lab python3 /workspace/work/bunker-diagnosis/fast-a-bias-gravity/analyze.py`。脚本限制 BLAS/OMP 单线程。本目录保存脚本、CSV、JSON、图和重算日志。

唯一 A 输入为 `20261112T043121+0800-corrected-A-fastlio2-20260720_151037`；FINAL-VALIDATION.json 确认其 intervention 有效，历史六个 A/AG 无效，不参与计算。独立 log-schema.json 的110列映射读取17位精度真实 pre/post 状态；C++ effective 文件为 ba Q=1e-6、bg Q=1e-4，并核对三个轴成员值。降低ba随机游走不是硬幅值冻结。

## 60秒 gyro Y 对照

原固定60秒回归 `raw=k*KISS+b` 的正向截距作为参考，沿用 stage3-residual-integral 的0.5/1秒离散化与覆盖端点；没有重拟合或挑选窗口。B由source-mat_pre的bg_y（第18列）读取，先以真实TUM与scan end精确对应，核验elapsed原点由scan header减elapsed得到；不使用缓存Euler作预测姿态。A使用真实pre bg_y及scan_end。每段B/A均在该回归实际覆盖首末端点，用分段线性函数梯形精确积分求均值。两种宽度的有效段数不同，末段覆盖/N逐条见bias-60s.csv；不冒充完整60秒。A post bg不作为这项预测bias主对照。

|参考小窗|B MAE rad/s|A MAE rad/s|B RMS rad/s|A RMS rad/s|A更近|
|---|---:|---:|---:|---:|---:|
|0.5秒|0.00086870|0.00061200|0.00094086|0.00068767|15/16|
|1秒|0.00083159|0.00057765|0.00090283|0.00065761|14/15|

B−截距全为正，平均0.000869/0.000832 rad/s；因此本协议下不能概括为“约0.0004”。A平均有符号差0.000518/0.000471 rad/s，描述上更接近该回归截距，但仍有偏离。截距受运动参考、尺度、时延、旋转外参、拟合稀释等影响，**不是bias真值**。这种比较不能证明A通过ba约束因果性地学到了更真实bg，也不证明gyro差异是姿态变化的唯一来源。

![三曲线对照](bias-60s.png)

## 原始加速度、ba修正与真实同状态反投影

沿用90450条原始IMU缓存，固定首IMU起点的125/240/495/815秒四个5秒窗，直接读取旧selection.json，不改变门槛。按每条IMU的最近scan_end状态配对，限制≤90ms、不外推、不插值四元数；窗口内均值单位方向再归一。raw=`-normalize(mean(acc))`；corrected=`-normalize(mean(acc)-mean(ba))`。pre使用pre R、pre g和pre ba，post独立使用post全部状态；绝不混用。gravity-5s.csv保存最近时间差、raw/corrected/pred mean方向、ba均值、预测方向和逐条修正specific force方向的95%分散角。

|窗起点/秒|B raw近似/°|B corrected近似/°|A pre raw/°|A pre corrected/°|A post corrected/°|
|---|---:|---:|---:|---:|---:|
|125|4.377|2.597|4.194|4.171|4.163|
|240|7.092|3.740|6.617|5.278|5.266|
|495|19.997|4.897|16.685|14.119|14.119|
|815|14.336|3.048|10.334|7.657|7.655|

B沿用stage1的同扫描后验R+preG近似，原日志没有真preR，因此B不是精确同状态基线。A真实pre/post修正后的角仍约4–14°，这组严格窗不支持“有效A中ba修正后均与Rᵀg高度重合”的说法。它也不是完整innovation：运动加速度、观测时序、状态建模仍未消除，没有姿态或bias真值，不能直接解释为滤波器拒绝IMU。世界g自身相对−Z由4.331°变为19.877°，这是固定该次运行坐标系下日志状态变化的证据；不能以事后任意重定向全局坐标消除此随时间变化，但也不能将其直接当重力GT误差。真实pre/post首末四元数和姿态净旋转角保存在analysis.json，未借用旧Euler。

即使其他段出现很小夹角，也只支持模型内部方向相容，不能证明世界frame不漂或ba是真实硬件偏置。

![全程诊断](gravity-5s.png)

全程180个5秒窗逐条提供曲线，四个严格窗用黑点标记；其余窗有车辆运动specific force污染，**仅作诊断，不把一致或不一致当独立重力真值**。四窗本身也仍受RTK噪声、平滑、杆臂及未标定安装关系限制，沿用旧报告局限。

## 验证与限制

缓存重算和Python语法编译exit 0。110列、90450条IMU、时间递增、有限值、四元数单位长度、有效C++参数、B scan end精确配对断言通过。任意旋转+已知ba的合成specific force测试验证负号/逆旋转/单位方向；不均匀时间常bias精确均值测试通过。所有读取源文件分析前后SHA256一致，hash表在analysis.json；这是本次运行读取的源文件检查，不是全仓库不变声明。项目docs/start/diff统一检查由父代理执行。未运行算法测试，因为未修改算法或业务代码；没有新实验或gyro干预。
