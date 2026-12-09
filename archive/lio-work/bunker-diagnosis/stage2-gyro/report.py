import pathlib,json,csv
P=pathlib.Path(__file__).parent;r=json.loads((P/'regression.json').read_text());rows=list(csv.DictReader((P/'gyro-residual-windows.csv').open()))
def vec(w,key):return ', '.join(f'{float(w[key+"_"+a+"_radps"]):.7f}' for a in 'xyz')
s='''# 第二阶段：gyro与既有KISS旋转只读检验

固定4窗运动扣除后的 `raw−FAST bg−KISS motion` Y均为负，但并非恒定5e-4 rad/s；当前证据支持继续关注偏置与姿态耦合，不能识别真实残余bias或认定25°漂移主因。全程回归XY斜率明显随0.5/1s窗宽变化，因此不能称为工厂尺度标定。

重跑：`docker exec lio-lab python3 /workspace/work/bunker-diagnosis/stage2-gyro/analyze.py`，再在主机 `python3 work/bunker-diagnosis/stage2-gyro/report.py`。仅读90450条既有IMU缓存、既有轨迹/状态和RTK派生缓存；没有读bag、改参数/源码/results或重跑估计器。所有读入源SHA256在脚本末复核不变，详regression.json。

## 固定窗

125–130、240–245、495–500、815–820s沿用stage1，不修改门槛；绝对起点为首IMU header加offset。原始设备坐标不是vehicle。设备轴均值包含真实旋转、偏航向XY投影、地球自转、bias和噪声；不能把RTK缓坡或低航向率等同车体pitchrate=0。

FAST pre elapsed原点通过同一行扫描header−pre elapsed关联，扫描末与TUM配对已在stage1确认；源字段精度导致origin约1ms范围。FAST是预测bg，pitch是日志前一后验Euler而非真实R_pre。DLIO源码elapsed=scan_stamp−首pc header；BIEVR以首次dashboard current_time为原点；既有dashboard CSV不含绝对header，未严格核定首次状态对应的header，此处不强行配成同窗bias。BIEVR三位小数本身也不足以分辨5e-4。

KISS TUM为R_world_LiDAR，采用R(t_start)^T R(t_end)的SO3 log/5s；边界在相邻真实pose上SO3插值，非最近后帧。假设LiDAR与IMU轴旋转I，缺metadata/实测外参，KISS是纯LiDAR估计参考而非真值。5秒有限角增量也有非恒body frame与非交换误差，不是严格所有运动真值扣除。

|offset/s|N|raw XYZ mean rad/s|raw XYZ sample std rad/s|FAST bg XYZ rad/s|KISS motion XYZ rad/s|校正前raw−bg XYZ rad/s|校正后raw−bg−KISS XYZ rad/s|FAST logged pitch首→末 °|
|---|---:|---|---|---|---|---|---|---|
'''
for w in rows[:4]:s+=f"|{w['start_offset_s']}|{w['N']}|{vec(w,'raw')}|{vec(w,'std')}|{vec(w,'FAST_bg')}|{vec(w,'kiss_motion')}|{vec(w,'raw_minus_bg')}|{vec(w,'motion_corrected_minus_bg')}|{float(w['pitch_start_deg']):.3f}→{float(w['pitch_end_deg']):.3f}|\n"
s+='\nCSV同时保存所有XYZ差值rad/s与deg/s、有效N、绝对边界。5e-4 rad/s=0.028648°/s，904s累积25.90°仅为量纲；Euler pitch导数不等于body gyroY，不能直接据此预测pitch。四窗pitch自身演化也含真实运动和滤波器更新。地球自转幅度7.292115e-5 rad/s应考虑，但静态init bg可能已吸收它，无证据不重复扣除，也不是所有比较不可突破的误差下限。\n'
s+='\n附加停车筛选事先定义为首IMU起点每5s非重叠、至少45个RTK点、全部拟合有效且水平速度≤0.5m/s，不用gyro或KISS筛选。符合offset：'+', '.join(w['start_offset_s'] for w in rows[4:])+'s。它们只表示低平移速度；航向在低速不可定义，不能从heading缺失宣称零旋转。完整同样统计见CSV。\n'
s+='''
## 截距回归与时延

定义逐轴 `raw_gyro = slope × lidar_reference + intercept`，XYZ均报告。KISS每5/10帧非重叠区间约0.5/1s，用真实dt和R_i^T R_j log；IMU按完全相同真实边界，分段线性插值gyro后精确积分梯形（累积原函数），不以IMU nominal频率代替时间。有限SO3 log是起点body系，而gyro均值是随体分量算术均值，存在近似。另按固定假设bias[-.084,-.121,.006]将gyro积分为SO3 composition，与算术积分比较敏感性；该bias不是新标定，也不消除LiDAR误差/外参不确定性。

|窗宽|轴|slope|intercept rad/s|r|reference std rad/s|design condition|RMSE rad/s|
|---|---|---:|---:|---:|---:|---:|---:|
'''
for k in ['0.5s','1.0s']:
 for v in r[k]['global_fit']:s+=f"|{k}|{v['axis']}|{v['slope']:.6f}|{v['intercept']:.8f}|{v['r']:.6f}|{v['reference_std']:.6f}|{v['condition']:.2f}|{v['rmse']:.6f}|\n"
 s+='\n'+k+'算术积分与SO3 composition绝对差95% XYZ rad/s：'+str(r[k]['arithmetic_vs_SO3_abs_p95_radps'])+'；最大：'+str(r[k]['arithmetic_vs_SO3_abs_max_radps'])+'。\n'
s+='\n参考标准差XY远小于Z；设计condition取原始有量纲[x,1]，仅用于提示激励，不能与标准化condition混用。OLS IID SE只作诊断字段，不当时间相关样本的有效CI。采用预定0–450s训练/450s以后验证与150s固定段反映不稳定性，不用全程最优参数冒充外推。\n\n|窗宽|段起点/s|intercept XYZ rad/s|FAST bg XYZ mean rad/s|\n|---|---:|---|---|\n'
for k in ['0.5s','1.0s']:
 for v in r[k]['segments']:s+=f"|{k}|{v['start']}|"+', '.join(f"{a['intercept']:.7f}" for a in v['fit'])+'|'+', '.join(f'{a:.7f}' for a in v['FAST_bg_mean'])+'|\n'
s+='\n截距变化可能混入参考运动误差/激励变化/外参/时延与尺度耦合，不能将bg估计变化称真实残余。前后半fit、训练模型在后半RMSE保存在JSON。\n\n时延定义为把IMU积分区间平移lag：比较KISS[a,b]与raw[a+lag,b+lag]。固定[-.2,.2]s、10ms网格，只用前半去均值Pearson相关挑峰，后半仅验证相关；没用绝对bias挑offset。\n\n|窗宽|轴|train peak lag ms|r|相邻次峰 lag ms/r|边界峰|holdout r|\n|---|---|---:|---:|---|---|---:|\n'
for k in ['0.5s','1.0s']:
 for v in r[k]['lag_peaks']:s+=f"|{k}|{v['axis']}|{v['lag_s']*1000:.0f}|{v['correlation']:.6f}|{v['runnerup_lag_s']*1000:.0f}/{v['runnerup_correlation']:.6f}|{v['boundary']}|{v['holdout_correlation']:.6f}|\n"
s+='''
XY峰在−20至−40ms，Z近0，相邻峰差很小，不能据此识别唯一时间偏移。窗宽依赖和轴差异也可能来自纯雷达离散位姿、去畸变使用last_delta及LiDAR旋转误差，不能都归因IMU时钟。没有参数搜索后重新运行算法。

![gyro reference](gyro-reference.png)

验证：数组有限、时间单调/覆盖、FAST行数、固定4窗、源hash前后相同断言通过。独立合成正负body旋转SO3 log/exp、已知三轴scale+bias回归、常速SO3累积均通过；合成验证的是方向/公式，不代表现实轴对齐、噪声模型或参考无误。未取得姿态GT、vehicle_to_sensor、硬件metadata，未识别真实bias/工厂尺度/唯一time lag，未完成漂移因果证明。项目全局docs/start/diff检查由父代理统一执行。
'''
(P/'REPORT.md').write_text(s)
