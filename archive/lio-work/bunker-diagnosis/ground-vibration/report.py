import json,pathlib,numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
P=pathlib.Path('/workspace/work/bunker-diagnosis/ground-vibration');d=json.loads((P/'diagnostics.json').read_text())
lines=['# 原始地面候选与IMU振动只读核算','', '只读取三包各固定3帧原始点云（不保存点云）和首3秒IMU；长包另读全量Ouster IMU。未运行或修改算法、配置及现有results。源bag size/mtime与抽样数据hash记录在JSON；不是全bag hash。','', '## 时间、ROI与拟合协议','', 'IMU首3秒定义为首条IMU header的[t0,t0+3)。点云目标为首条cloud header后0/1.4/2.8秒首个不早于目标的扫描；实际偏移见表和JSON（时间浮点比较会选到下一帧）。各帧原始点不做去畸变。','', '候选ROI：水平半径3–12m、z∈[-4,-0.7]m，排除传感器近处车体主区域；另分x>3、x<-3、y>3、y<-3四个独立重叠扇区，均为sensor轴方向而非已知车辆前后。每ROI均匀确定性降采样至≤6000点。RANSAC350次，限制|nz|>0.8以排除墙，阈值6cm；SVD三轮精化、法向朝+z。该预设假设sensor z大致向上，不保证所选就是道路；没有用IMU方向约束拟合。','', '2D图显示XY/XZ/YZ候选点，高度着色；红线是全ROI拟合平面在另一水平坐标=0的截线，不是全部点投影应落于的直线。','', '|bag|实际帧偏移 s|全ROI夹角 °|支撑/候选|残差RMS cm|原点至平面 m|扇区夹角范围 °|','|---|---:|---:|---:|---:|---:|---:|']
fig,axs=plt.subplots(1,3,figsize=(12,4))
for ax,b in zip(axs,d['bags']):
 for frame in b['cloud_frames']:
  fs=frame['fits'];p=fs['all'];ang=[v['imu_up_angle_deg']for v in fs.values()if v['usable']];lines.append('|%s|%.3f|%.3f|%d/%d|%.2f|%.3f|%.2f–%.2f|'%(b['bag'],frame['offset_from_first_cloud_s'],p['imu_up_angle_deg'],p['support'],p['n_roi'],100*p['residual_rms_m'],p['origin_distance_m'],min(ang),max(ang)))
  for name,v in fs.items():
   if v['usable']:
    n=np.array(v['normal_up']);ax.scatter(*np.degrees(np.arctan2(n[:2],n[2])),s=20,label=name if frame==b['cloud_frames'][0] else None)
 a=np.array(b['initial_3s']['acc_mean']);a/=np.linalg.norm(a);ax.scatter(*np.degrees(np.arctan2(a[:2],a[2])),marker='x',c='black',s=80,label='IMU mean');ax.set(title=b['bag'],xlabel='atan2(nx,nz) deg',ylabel='atan2(ny,nz) deg');ax.grid();ax.legend(fontsize=7)
fig.tight_layout();fig.savefig(str(P/'normal-directions.png'),dpi=140)
lines+=['','初步目视：候选点覆盖车外多米环状地面，主要平面约在传感器下1–2m，支持地面候选而非车顶/引擎盖主平面的解释；但道路弯曲、路缘/草地/物体混入和多片平面均可能。ROI间方向差异不能忽略，不能把全ROI一个数当标定结果。','', '夹角定义 acos(n_up·mean_acc/|mean_acc|)，标称I下直接比较os_sensor和os_imu轴；specific force在静止时向上，未减加计bias。JSON另给atan2(nx,nz)、atan2(ny,nz)减IMU对应投影角（方向分量，不是ZYX欧拉外参）；没有可辨识yaw。即使此差值稳定，也混合地面坡度、安装姿态、加计bias和地面选择；仅在额外“当地面水平/静止/加计无偏”等假设成立时才能作为roll/pitch候选，不能直接识别外参错误。','', '## IMU采样与振动','', '标准sensor_msgs契约单位作为数值解释（m/s²、rad/s），没有设备metadata独立验证。用每窗header中位间隔作fs，线性重采样，FFT理想高通保留>=10Hz；向量RMS=sqrt(mean(sum(axis_residual²)))。PSD为Hann窗Welch、每段≤256点、50%重叠、去均值，单边PSD；保存首3s各轴完整PSD。FFT周期边界产生泄漏，尤其3秒窗，故只作诊断。原始加速度RMS包含重力，不等于振动；并报告norm std和高频指标。','', '|bag|IMU数|dt min/median/max ms|>15ms间隔|初3s加计高频向量RMS m/s²|初3s陀螺高频向量RMS rad/s|','|---|---:|---:|---:|---:|---:|']
for b in d['bags']:
 v=b['timing'];lines.append('|%s|%d|%s|%d|%.4f|%.5f|'%(b['bag'],b['imu_count'],'/'.join('%.4f'%(1000*x)for x in v['dt_min_median_max_s']),v['intervals_gt_15ms'],b['initial_3s']['acc_highpass_vector_rms'],b['initial_3s']['gyro_highpass_vector_rms']))
b=d['bags'][-1];ws=b['windows'];lines+=['', '长包预先固定完整10秒不重叠窗，RTK相邻位置差分速度按中点插值到IMU并取窗中位；<=0.5m/s为low，>=2m/s为moving，其余intermediate。RTK噪声未平滑，分类不等价严格静止证明。','', '|分类|窗数|加计高频向量RMS中位/范围 m/s²|陀螺高频向量RMS中位/范围 rad/s|','|---|---:|---:|---:|']
for label in ['low','intermediate','moving']:
 arr=[w for w in ws if w['motion_label']==label]
 if arr:
  aa=np.array([w['acc_highpass_vector_rms']for w in arr]);ww=np.array([w['gyro_highpass_vector_rms']for w in arr]);lines.append('|%s|%d|%.4f / %.4f–%.4f|%.5f / %.5f–%.5f|'%(label,len(arr),np.median(aa),aa.min(),aa.max(),np.median(ww),ww.min(),ww.max()))
lines+=['', '窗中位速度与加计高频RMS的Pearson r=%.4f。相关性不等于因果；速度、路况、转弯、加减速和姿态变化均可能混淆。每窗raw RMS/std、去低频指标及RTK速度已存JSON，可用于与既有Z误差增长率关联；本子项未独立计算该关联。'%b['speed_acc_hf_pearson'],'', '所有轴min/max及精确极值重复次数见JSON。实际量程未知；不能因未达到猜测量程而断言无饱和。浮点离散化、偶发极值或重复值本身也不证明硬件夹断。约100Hz采样只能分析到约50Hz；不能凭此证实更高频机械振动或混叠源，更不能从目录名判断车辆是否履带。','', '## 核验和局限','', '脚本断言header严格递增；精化法向统一nz>0；所有JSON有限且禁止NaN。脚本仅写本目录。地面是否水平、真实车体/IMU轴、IMU标定、设备量程、原始高频采样及帧变换仍待确认。下一步应取得驱动metadata/工厂T_imu_sensor及静止标定数据，不能把本检查替代标定；本次不执行外参扰动重跑。']
(P/'REPORT.md').write_text('\n'.join(lines)+'\n'+'\n长包全部6轴的精确全局最小/最大值均各出现1次，没有“精确全局极值重复平台”的证据；加计各轴范围[-5.636,3.359]、[-7.051,5.437]、[5.509,14.880]m/s²；陀螺[-.3039,.1975]、[-.3507,.1434]、[-.4408,.4953]rad/s。此检查不能排除短时近似平顶、驱动缩放后的限幅或别处局部平台；未做全序列相邻值游程与量化步长推断，未据此认定无饱和。\n\n长包全ROI三帧夹角1.552/1.556/1.557°，各扇区约1.23–1.84°，精化残差RMS约1.1–2.1cm。它在同一静止姿态下稳定，支持存在小幅方向差异，但没有支持将累计Z漂移等效13–19°直接当作此处静态法向差。\n')
print('\n'.join(lines[-17:]))
