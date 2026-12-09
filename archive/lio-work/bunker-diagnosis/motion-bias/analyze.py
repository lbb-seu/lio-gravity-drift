"""Read existing outputs only. Run: docker exec lio-lab python3 /workspace/work/bunker-diagnosis/motion-bias/analyze.py"""
import pathlib,json,hashlib,re
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
ROOT=pathlib.Path('/workspace'); OUT=ROOT/'work/bunker-diagnosis/motion-bias'
sources={}
def read(p):
 p=pathlib.Path(p); sources[str(p.relative_to(ROOT))]=hashlib.sha256(p.read_bytes()).hexdigest(); return np.loadtxt(p)
def stats(x):
 x=np.asarray(x); return dict(n=len(x),mean=np.mean(x,axis=0).tolist(),median=np.median(x,axis=0).tolist(),p05=np.percentile(x,5,axis=0).tolist(),p95=np.percentile(x,95,axis=0).tolist(),min=np.min(x,axis=0).tolist(),max=np.max(x,axis=0).tolist(),first=x[0].tolist(),last=x[-1].tolist())
def mats(q):
 q=q/np.linalg.norm(q,axis=1)[:,None];x,y,z,w=q.T
 return np.stack([1-2*(y*y+z*z),2*(x*y-z*w),2*(x*z+y*w),2*(x*y+z*w),1-2*(x*x+z*z),2*(y*z-x*w),2*(x*z-y*w),2*(y*z+x*w),1-2*(x*x+y*y)],1).reshape(-1,3,3)
gt=read(ROOT/'results/bunker/ground_truth/20260720_151037-enu-positions.txt'); gs=np.r_[0,np.cumsum(np.linalg.norm(np.diff(gt[:,1:4],axis=0),axis=1))]
res={};fig,axs=plt.subplots(4,3,figsize=(16,15)); colors=['tab:blue','tab:orange']
for row,alg in enumerate(['dlio','fastlio2','bievr-lio','kiss-icp']):
 pattern='results/bunker/*-'+alg+'-20260720_151037' if alg!='kiss-icp' else 'results/kiss-icp/20261111T125919-20260720_151037'
 run=list(ROOT.glob(pattern))[0]; a=read(run/'trajectory.tum');t=a[:,0];p=a[:,1:4];R=mats(a[:,4:8]); assert np.all(np.diff(t)>0)
 metric=run/'rtk-metrics.json'; sources[str(metric.relative_to(ROOT))]=hashlib.sha256(metric.read_bytes()).hexdigest(); m=json.loads(metric.read_text()); yaw=(m['yaw_translation_position_alignment']['yaw_degrees'] if alg!='kiss-icp' else np.degrees(np.arctan2(m['yaw_rotation'][1][0],m['yaw_rotation'][0][0]))); ang=np.radians(yaw);Z=np.array([[np.cos(ang),-np.sin(ang),0],[np.sin(ang),np.cos(ang),0],[0,0,1]]);RR=Z@R
 euler=np.degrees(np.c_[np.arctan2(R[:,2,1],R[:,2,2]),np.arcsin(np.clip(-R[:,2,0],-1,1))]); euler2=np.degrees(np.c_[np.arctan2(RR[:,2,1],RR[:,2,2]),np.arcsin(np.clip(-RR[:,2,0],-1,1))]);assert np.max(np.abs(euler-euler2))<1e-8
 s=np.interp(t,gt[:,0],gs);res[alg]={'frame':'sensor' if alg=='dlio' else ('lidar' if alg=='kiss-icp' else 'imu'),'attitude_roll_pitch_deg':stats(euler),'yaw_alignment_deg':yaw,'windows':{}}
 for col,h in enumerate([.5,1.]):
  # Centers are actual pose timestamps: midpoint attitude needs no approximation/interpolation.
  lo=t-h/2;hi=t+h/2;v=np.stack([(np.interp(hi,t,p[:,j])-np.interp(lo,t,p[:,j]))/h for j in range(3)],1);vs=np.einsum('nji,nj->ni',R,v);speed=np.linalg.norm(v,axis=1)
  gap=np.r_[0,np.cumsum((np.diff(t)>.25).astype(int))]; il=np.maximum(np.searchsorted(t,lo)-1,0);ih=np.minimum(np.searchsorted(t,hi),len(t)-1)
  mask=(lo>=t[0])&(hi<=t[-1])&(speed>2)&(gap[ih]==gap[il])&(lo>=gt[0,0])&(hi<=gt[-1,0]);incl=np.degrees(np.arctan2(vs[:,2],np.linalg.norm(vs[:,:2],axis=1)))
  assert np.isfinite(vs).all(); assert np.max(np.abs(np.linalg.norm(vs,axis=1)-speed))<1e-8
  st={'velocity_sensor_xyz_mps':stats(vs[mask]),'direction_inclination_deg':stats(incl[mask]),'abs_vz_lt_0.2_fraction':float(np.mean(abs(vs[mask,2])<.2)),'quarters':[]}
  for k in range(4):
   mm=mask&(s>=gs[-1]*k/4)&(s<=(gs[-1]*(k+1)/4) if k==3 else s<gs[-1]*(k+1)/4)
   ratio=mm&(abs(vs[:,0])>2);st['quarters'].append({'distance_m':[gs[-1]*k/4,gs[-1]*(k+1)/4],'vs_xyz':stats(vs[mm]),'inclination_deg':stats(incl[mm]),'attitude_roll_pitch_deg':stats(euler[mm]),'vz_over_vx_abs_vx_gt2':stats(vs[ratio,2]/vs[ratio,0])})
  res[alg]['windows'][str(h)]=st
  axs[row,0].plot(s[mask]/1000,incl[mask],label=str(h)+'s',alpha=.7,lw=.6,color=colors[col]);axs[row,1].plot(s[mask]/1000,vs[mask,2],label=str(h)+'s',alpha=.7,lw=.6,color=colors[col])
  if h==1: np.savetxt(OUT/(alg+'-motion.csv'),np.c_[t[mask],s[mask],vs[mask],incl[mask],euler[mask]],delimiter=',',header='timestamp,rtk_distance_m,vs_x_mps,vs_y_mps,vs_z_mps,inclination_deg,roll_deg,pitch_deg')
 axs[row,2].plot(s/1000,euler[:,0],label='roll');axs[row,2].plot(s/1000,euler[:,1],label='pitch')
 for j,label in enumerate(['velocity direction in output frame [deg]','output-frame vz [m/s]','raw = yaw-only roll / pitch [deg]']):axs[row,j].set_title(alg+' '+label);axs[row,j].grid();axs[row,j].legend();axs[row,j].set_xlabel('RTK distance [km]')
fig.tight_layout();fig.savefig(OUT/'motion.png',dpi=140);plt.close(fig)
# RTK grade over fixed distance windows, excluding center speed <=2 m/s and timestamp gaps.
fig,ax=plt.subplots(); grades={};speed=np.gradient(gs,gt[:,0])
for width in [10.,30.]:
 lo=gs-width/2;hi=gs+width/2;zlo=np.interp(lo,gs,gt[:,3]);zhi=np.interp(hi,gs,gt[:,3]);tl=np.interp(lo,gs,gt[:,0]);th=np.interp(hi,gs,gt[:,0]); mask=(lo>=0)&(hi<=gs[-1])&(speed>2)&((th-tl)<width/2)
 g=np.degrees(np.arctan2(zhi-zlo,width));grades[str(width)]=stats(g[mask]);ax.plot(gs[mask]/1000,g[mask],label=str(width)+'m',lw=.7)
ax.set(xlabel='RTK distance [km]',ylabel='RTK height / path-distance angle [deg]');ax.legend();ax.grid();fig.savefig(OUT/'rtk-grade.png',dpi=140);plt.close(fig)
# Known rigid motion: rotated straight-line displacement must recover specified sensor velocity.
a=.43;Q=np.array([[np.cos(a),0,np.sin(a)],[0,1,0],[-np.sin(a),0,np.cos(a)]]);vv=np.array([4.,.3,-.2]);err=float(np.max(abs(Q.T@(Q@vv)-vv)));assert err<1e-12
(OUT/'motion.json').write_text(json.dumps({'method':{'window_total_seconds':[.5,1.],'center':'actual pose timestamps; symmetric linear-interpolated positions; exact center quaternion','speed_min_mps':2,'max_allowed_trajectory_gap_s':.25,'distance':'full RTK 3D cumulative distance','quarter_boundaries_m':np.linspace(0,gs[-1],5).tolist()},'rigid_motion_test_max_error':err,'rtk_grade':grades,'algorithms':res,'sources_sha256':sources},indent=2))
