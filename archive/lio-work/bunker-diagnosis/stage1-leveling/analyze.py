"""Stage 1 only: topic-filtered cache, fixed RTK selection, existing-state comparison."""
import pathlib,json,hashlib,csv
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
ROOT=pathlib.Path('/workspace'); OUT=ROOT/'work/bunker-diagnosis/stage1-leveling'; sources={}
def ident(p,hash=True):
 p=pathlib.Path(p);st=p.stat();d=dict(size=st.st_size,mtime_ns=st.st_mtime_ns)
 if hash:d['sha256']=hashlib.sha256(p.read_bytes()).hexdigest()
 sources[str(p)]=d
 return p
def read(p):return np.loadtxt(ident(p))
def dump(name,x): (OUT/name).write_text(json.dumps(x,indent=2,allow_nan=False)+'\n')
def unit(x):return x/np.linalg.norm(x,axis=-1,keepdims=True)
def angle(x,y):return np.degrees(np.arccos(np.clip(np.sum(unit(x)*unit(y),axis=-1),-1,1)))
def stats(x):
 x=np.asarray(x);return dict(n=len(x),median=np.median(x,axis=0).tolist(),p95=np.percentile(x,95,axis=0).tolist(),max=np.max(x,axis=0).tolist(),min=np.min(x,axis=0).tolist(),first=x[0].tolist(),last=x[-1].tolist())
def mats(q):
 x,y,z,w=unit(q).T
 return np.stack([1-2*(y*y+z*z),2*(x*y-z*w),2*(x*z+y*w),2*(x*y+z*w),1-2*(x*x+z*z),2*(y*z-x*w),2*(x*z-y*w),2*(y*z+x*w),1-2*(x*x+y*y)],1).reshape(-1,3,3)
def nearest(t,query):
 j=np.clip(np.searchsorted(t,query),1,len(t)-1);j-=abs(query-t[j-1])<abs(query-t[j]);return j
bag=ident('/mnt/nvme/Bunker/20260720_151037.bag',False);cache=OUT/'imu-raw.npz'
if not cache.exists():
 import rosbag
 rows=[]
 with rosbag.Bag(str(bag)) as b:
  for _,m,r in b.read_messages(topics=['/os_cloud_node/imu']):rows.append([m.header.stamp.to_sec(),r.to_sec(),*[getattr(m.linear_acceleration,k) for k in 'xyz'],*[getattr(m.angular_velocity,k) for k in 'xyz']])
 np.savez_compressed(cache,imu=np.asarray(rows))
imu=np.load(ident(cache))['imu'];it=imu[:,0];acc=imu[:,2:5];t0=it[0];assert np.all(np.diff(it)>0) and np.isfinite(imu).all()
gt=read(ROOT/'results/bunker/ground_truth/20260720_151037-enu-positions.txt');t=gt[:,0];p=gt[:,1:4];s=np.r_[0,np.cumsum(np.linalg.norm(np.diff(p,axis=0),axis=1))]
# Fixed independent local quadratic position fit +/-1 second. Derivatives at each RTK timestamp.
v=np.zeros_like(p);a=np.zeros_like(p);valid=np.zeros(len(t),bool)
for i,ti in enumerate(t):
 mask=abs(t-ti)<=1.000001
 if ti-t[0]<1 or t[-1]-ti<1:continue
 dt=t[mask]-ti
 coef=np.linalg.lstsq(np.c_[np.ones(len(dt)),dt,dt*dt],p[mask],rcond=None)[0];v[i]=coef[1];a[i]=2*coef[2];valid[i]=np.max(np.diff(t[mask]))<.25
speed=np.linalg.norm(v[:,:2],axis=1);along=np.sum(a[:,:2]*v[:,:2],axis=1)/np.maximum(speed,1e-12);yawrate=np.degrees((v[:,0]*a[:,1]-v[:,1]*a[:,0])/np.maximum(speed**2,1e-12));grade=np.degrees(np.arctan2(v[:,2],speed))
np.savetxt(OUT/'rtk-derivatives.csv',np.c_[t,s,v,a,speed,along,yawrate,grade,valid],delimiter=',',header='timestamp,rtk_distance_m,vE,vN,vU,aE,aN,aU,speed_horizontal,along_acc,yawrate_deg_s,antenna_grade_deg,valid')
windows=[];candidates=[]
for start in np.arange(0,np.floor((t[-1]-t0)/5)*5,5):
 lo=t0+start;hi=lo+5;m=(t>=lo)&(t<hi);reasons=[]
 if m.sum()<45 or not valid[m].all():reasons.append('coverage_or_fit_boundary')
 if m.sum():
  if np.min(speed[m])<=2:reasons.append('speed')
  if np.max(abs(along[m]))>=.2:reasons.append('longitudinal_acc')
  if np.max(abs(yawrate[m]))>=1:reasons.append('heading_rate')
 else:reasons.append('empty')
 row=dict(start_offset_s=float(start),end_offset_s=float(start+5),n_rtk=int(m.sum()),accepted=not reasons,reasons=reasons, speed_min=float(speed[m].min()) if m.any() else 0,along_abs_max=float(abs(along[m]).max()) if m.any() else 0,yawrate_abs_max=float(abs(yawrate[m]).max()) if m.any() else 0)
 candidates.append(row)
 if not reasons:windows.append((lo,hi,'moving',row))
windows.insert(0,(t0,t0+3,'initial_3s_reference',{}));dump('selection.json',dict(protocol='fixed 5s nonoverlap from first IMU header; RTK position quadratic OLS +/-1s; all fitted samples meet speed>2, abs a_long<0.2, abs heading_rate<1deg/s; no IMU/algorithm selection',candidates=candidates,accepted=sum(c['accepted'] for c in candidates),rejection_counts={k:sum(k in c['reasons'] for c in candidates) for k in ['coverage_or_fit_boundary','speed','longitudinal_acc','heading_rate','empty']},metrics={k:stats([c[k] for c in candidates]) for k in ['speed_min','along_abs_max','yawrate_abs_max']}))
models={};timing={}
for alg in ['dlio','bievr-lio','fastlio2']:
 tr=read(list(ROOT.glob('results/bunker/*-'+alg+'-20260720_151037/trajectory.tum'))[0]);R=mats(tr[:,4:8]);tt=tr[:,0]
 if alg=='fastlio2':
  pre=read(ROOT/'work/bunker-diagnosis/motion-bias/source-mat_pre.txt');assert len(pre)==len(tr)
  # Euler logged before update is stale previous-posterior, not current prediction. Use paired same-row posterior as explicitly approximate sensitivity.
  pred=np.einsum('nji,nj->ni',R,unit(pre[:,22:25]));models['FAST_posteriorR_preG_approx']=(tt,pred)
  prevR=np.concatenate([R[:1],R[:-1]]);models['FAST_previousR_preG_approx']=(tt,np.einsum('nji,nj->ni',prevR,unit(pre[:,22:25])))
  eulerprev=np.c_[np.arctan2(prevR[:,2,1],prevR[:,2,2]),np.arcsin(np.clip(-prevR[:,2,0],-1,1)),np.arctan2(prevR[:,1,0],prevR[:,0,0])]*57.3
  timing['FAST_loggedEuler_vs_previousTUM_deg']=stats(np.linalg.norm(pre[1:,1:4]-eulerprev[1:],axis=1))
  timing['FAST_pairing_direction_difference_deg']=stats(angle(models['FAST_posteriorR_preG_approx'][1],models['FAST_previousR_preG_approx'][1]))
  scan=json.loads(ident(ROOT/'results/bunker/20260720_151037-scan-times.json').read_text());scan=np.asarray(scan['rows']);j=nearest(scan[:,2],tt);offset=scan[j,1]-pre[:,0]
  timing['FAST_elapsed_origin_from_scan_header']=stats(offset);timing['FAST_pose_vs_scan_end_abs_s']=stats(abs(scan[j,2]-tt));timing['FAST_previous_pose_age_s']=stats(np.diff(tt))
 else:models[alg if alg=='dlio' else 'BIEVR_fixedZ_proxy']=(tt,-R[:,2,:])
rows=[];ref=unit(-acc[(it>=t0)&(it<t0+3)].mean(0));pred_disp={}
for lo,hi,kind,sel in windows:
 mask=(it>=lo)&(it<hi);mt=it[mask];aa=acc[mask];raw=unit(-aa.mean(0));rt=(t>=lo)&(t<hi)&valid&(speed>2)
 row=dict(kind=kind,start_offset_s=lo-t0,end_offset_s=hi-t0,distance_m=float(np.interp((lo+hi)/2,t,s)),imu_n=int(mask.sum()),raw_g_x=raw[0],raw_g_y=raw[1],raw_g_z=raw[2],raw_change_deg=float(angle(raw,ref)),raw_tilt_xz_deg=float(np.degrees(np.arctan2(-raw[0],-raw[2]))),raw_tilt_yz_deg=float(np.degrees(np.arctan2(-raw[1],-raw[2]))),acc_mean_x=aa[:,0].mean(),acc_mean_y=aa[:,1].mean(),acc_mean_z=aa[:,2].mean(),acc_norm_mean=float(np.linalg.norm(aa,axis=1).mean()),acc_norm_std=float(np.linalg.norm(aa,axis=1).std()),acc_std_x=aa[:,0].std(),acc_std_y=aa[:,1].std(),acc_std_z=aa[:,2].std(),rtk_grade_deg=float(np.median(grade[rt])) if rt.any() else None,rtk_full_acc_max=float(np.linalg.norm(a[rt],axis=1).max()) if rt.any() else None)
 if row['rtk_full_acc_max'] is not None:row['acc_contamination_bound_deg']=float(np.degrees(np.arcsin(min(row['rtk_full_acc_max']/9.80665,1))))
 else:row['acc_contamination_bound_deg']=None
 for label,(tt,gg) in models.items():
  ii=nearest(tt,mt);dt=abs(tt[ii]-mt);good=(mt>=tt[0])&(mt<=tt[-1])&(dt<=.09)
  if not good.any():row[label+'_angle_deg']=None;row[label+'_dispersion_deg']=None;row[label+'_nearest_max_s']=None;continue
  mean=unit(gg[ii[good]].mean(0));row[label+'_angle_deg']=float(angle(raw,mean));row[label+'_dispersion_deg']=float(np.percentile(angle(gg[ii[good]],mean),95));row[label+'_nearest_max_s']=float(dt[good].max())
 # Bias-corrected sensitivity uses estimator's own pre ba; not independent gravity truth or innovation.
 if 'pre' in globals():
  ft=models['FAST_posteriorR_preG_approx'][0];fi=nearest(ft,mt);ok=(mt>=ft[0])&(mt<=ft[-1])&(abs(ft[fi]-mt)<=.09)
  if ok.any():
   ba=pre[fi[ok],19:22].mean(0);bc=unit(-(aa[ok].mean(0)-ba));row['FAST_ba_mean_x']=float(ba[0]);row['FAST_ba_mean_y']=float(ba[1]);row['FAST_ba_mean_z']=float(ba[2])
   for label in ['FAST_posteriorR_preG_approx','FAST_previousR_preG_approx']:
    row[label+'_biascorrected_angle_deg']=float(angle(bc,unit(models[label][1][fi[ok]].mean(0))))
  else:
   for k in ['FAST_ba_mean_x','FAST_ba_mean_y','FAST_ba_mean_z','FAST_posteriorR_preG_approx_biascorrected_angle_deg','FAST_previousR_preG_approx_biascorrected_angle_deg']:row[k]=None
 rows.append(row)
with (OUT/'windows.csv').open('w') as f:
 w=csv.DictWriter(f,fieldnames=rows[0].keys());w.writeheader();w.writerows(rows)
moving=rows[1:];summary={k:stats([r[k] for r in moving if r[k] is not None]) for k in rows[0] if (k.endswith('_angle_deg') or k=='raw_change_deg') and any(r[k] is not None for r in moving)}
# Synthetic sign/inverse test: specific force=-R^Tg must yield zero angle.
Q=mats(np.array([[.1,.2,.3,.9]]))[0];g=np.array([0.,0.,-1.]);test=float(angle(unit(-(-Q.T@g)),Q.T@g));assert test<1e-5
for r in rows:
 for x in r.values():
  if isinstance(x,(float,np.floating)):assert np.isfinite(x)
for src in ['algorithms/fastlio2/src/FAST_LIO/src/laserMapping.cpp','algorithms/fastlio2/src/FAST_LIO/include/use-ikfom.hpp']:ident(ROOT/src)
dump('analysis.json',dict(protocol={'units':'sensor_msgs contract m/s2,rad/s; not metadata verified','gravity_raw':'-mean(specific force)/norm, downward sensor-frame direction; no bias subtraction','orientation':'TUM xyzw sensor/IMU-to-world; nearest actual pose <=90ms, no linear quaternion interpolation','FAST':'pre gravity is predicted; logged Euler is previous posterior (euler_cur updated only after update). Both current and previous posterior R approximations shown; true same-prediction R unavailable. FAST never uses fixed world -Z.','BIEVR':'fixed -Z attitude proxy, NOT actual optimized gravity_dir','rtk':'antenna ENU, unknown lever arm; raw direction/RTK grade not attitude truth; acceleration bound indicative, not certified due to fit/noise/bias'},timing=timing,summary=summary,windows=rows,synthetic_zero_angle_deg=test,sources=sources))
fig,ax=plt.subplots(figsize=(12,5))
for k in ['dlio_angle_deg','FAST_posteriorR_preG_approx_angle_deg','BIEVR_fixedZ_proxy_angle_deg','raw_change_deg']:
 ax.plot([r['distance_m']/1000 for r in moving],[r[k] for r in moving],'.-',label=k,lw=.8)
ax.set(xlabel='RTK cumulative distance [km]',ylabel='sensor-frame direction angle [deg]');ax.grid();ax.legend(fontsize=8);fig.tight_layout();fig.savefig(OUT/'gravity-consistency.png',dpi=150);plt.close(fig)
fig,axs=plt.subplots(2,1,figsize=(12,7),sharex=True)
for k in ['raw_tilt_xz_deg','raw_tilt_yz_deg']:axs[0].plot([(r['start_offset_s']+r['end_offset_s'])/2 for r in rows],[r[k] for r in rows],'.-',label=k)
axs[1].plot(t[valid]-t0,grade[valid],lw=.6,label='RTK antenna velocity elevation (not body pitch)')
for ax in axs:ax.grid();ax.legend(fontsize=8)
axs[0].set_ylabel('specific-force projection [deg]');axs[1].set(ylabel='RTK grade [deg]',xlabel='seconds from first IMU header');fig.tight_layout();fig.savefig(OUT/'raw-tilt-rtk-grade.png',dpi=150)
print(json.dumps(dict(accepted=len(moving),summary=summary,timing=timing),indent=2))
