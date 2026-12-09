"""Use existing header-time vibration windows and trajectories, without bag reads."""
exec((__import__('pathlib').Path(__file__).parent/'analyze.py').read_text().split('gt=read')[0])
import shutil
original=ROOT/'algorithms/fastlio2/src/FAST_LIO/Log/mat_pre.txt';snapshot=OUT/'source-mat_pre.txt';shutil.copyfile(original,snapshot)
identity={'original_path':str(original),'original_mtime_ns':original.stat().st_mtime_ns,'sha256':hashlib.sha256(original.read_bytes()).hexdigest(),'copy_sha256':hashlib.sha256(snapshot.read_bytes()).hexdigest()};assert identity['sha256']==identity['copy_sha256'];(OUT/'source-mat_pre-identity.json').write_text(json.dumps(identity,indent=2))
f=ROOT/'work/bunker-diagnosis/ground-vibration/diagnostics.json';sources[str(f.relative_to(ROOT))]=hashlib.sha256(f.read_bytes()).hexdigest();b=json.loads(f.read_text())['bags'][-1];assert b['bag']=='20260720_151037';wins=b['windows']
g=read(ROOT/'results/bunker/ground_truth/20260720_151037-enu-positions.txt');s=np.r_[0,np.cumsum(np.linalg.norm(np.diff(g[:,1:4],axis=0),axis=1))]
def cor(x,y):return {'r':float(np.corrcoef(x,y)[0,1]),'N':len(x)}
result={};lines=[]
for alg in ['dlio','fastlio2','bievr-lio','kiss-icp']:
 run=list(ROOT.glob('results/bunker/*-'+alg+'-20260720_151037'))[0] if alg!='kiss-icp' else ROOT/'results/kiss-icp/20261111T125919-20260720_151037'
 a=read(run/'trajectory.tum');records=[]
 for w in wins:
  lo=b['imu_header_start']+w['offset_s'];hi=lo+10
  if not(a[0,0]<=lo and hi<=a[-1,0] and g[0,0]<=lo and hi<=g[-1,0]):continue
  distance=float(np.interp(hi,g[:,0],s)-np.interp(lo,g[:,0],s))
  if w['median_rtk_speed_mps']<2 or distance<=20:continue
  dz=float(np.interp(hi,a[:,0],a[:,3])-np.interp(lo,a[:,0],a[:,3])-(np.interp(hi,g[:,0],g[:,3])-np.interp(lo,g[:,0],g[:,3])))
  records.append([lo,hi,w['median_rtk_speed_mps'],w['acc_highpass_vector_rms'],w['gyro_highpass_vector_rms'],dz/10,dz/distance])
 z=np.array(records);assert np.isfinite(z).all();d={'columns':['header_start','header_end','median_rtk_speed_mps','acc_hf_vector_rms_mps2','gyro_hf_vector_rms_radps','dz_residual_dt_mps','dz_residual_ds_mpm'],'records':records,'pearson':{}}
 for key,i,j in [('speed_dzdt',2,5),('speed_dzds',2,6),('acc_hf_dzds',3,6),('gyro_hf_dzds',4,6)]:d['pearson'][key]=cor(z[:,i],z[:,j])
 result[alg]=d;lines.append('|'+alg+'|'+str(len(z))+'|'+ '|'.join('%.3f'%d['pearson'][k]['r'] for k in ['speed_dzdt','speed_dzds','acc_hf_dzds','gyro_hf_dzds'])+'|')
(OUT/'correlation.json').write_text(json.dumps({'protocol':'Same nonoverlap 10s absolute IMU-header windows as ground-vibration; endpoint linear interpolated trajectory z minus RTK up. Yaw/translation leaves delta-z unchanged. Filter median speed>=2m/s, RTK distance>20m, full trajectory/GT endpoint coverage. Signed residual growth; Pearson descriptive only; no p-values. RTK 3D cumulative path denominator.','sources_sha256':sources,'algorithms':result},indent=2))
p=OUT/'REPORT.md';p.write_text(p.read_text()+'\n## 补充：Z残差增长与速度/高频幅值关联\n\n读取ground-vibration既有90个10秒窗口，源码确认起点为首个IMU header+offset_s，同绝对header时间线关联TUM/RTK，不读取bag。窗口端点位置线性插值，以估计ΔZ−RTK ΔUp除以10s得到dz/dt，除以窗口RTK三维路程得到dz/ds；yaw与平移不改变ΔZ。仅保留完整端点覆盖、窗口中位速度≥2m/s且RTK路程>20m的窗口。以下为有符号残差增长率的描述性Pearson r，无显著性检验。\n\n|算法|N|速度 vs dz/dt|速度 vs dz/ds|acc HF RMS vs dz/ds|gyro HF RMS vs dz/ds|\n|---|---:|---:|---:|---:|---:|\n'+'\n'.join(lines)+'\n\nHF取既有>=10Hz向量RMS。这些相关没有消除随时间变化的平滑漂移、路段、速度与振动互相关，且窗口样本存在时序相关，不能推导振动引起Z漂移或独立速度效应；每米增长率避免单纯速度乘法关系，但仍受分母与车速耦合。FAST/KISS world轴限制仍适用。窗口记录与r/N见correlation.json。为防未来运行覆盖，FAST原始mat_pre完整只读复制到source-mat_pre.txt，原路径/mtime_ns/两份一致SHA256见source-mat_pre-identity.json；源文件未改。\n')
print('\n'.join(lines))
