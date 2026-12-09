"""Read-only route concentration; no bag reads or registration."""
from pathlib import Path
import json,hashlib
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
ROOT=Path('/workspace'); OUT=ROOT/'work/bunker-diagnosis/tilt-route-events'; sources={}
def read(p,**kw):
 sources[str(p.relative_to(ROOT))]=hashlib.sha256(p.read_bytes()).hexdigest()
 a=np.loadtxt(p,**kw); assert np.isfinite(a).all(); return a
def mats(q):
 q=q/np.linalg.norm(q,axis=1)[:,None]; x,y,z,w=q.T
 return np.stack([1-2*(y*y+z*z),2*(x*y-z*w),2*(x*z+y*w),2*(x*y+z*w),1-2*(x*x+z*z),2*(y*z-x*w),2*(x*z-y*w),2*(y*z+x*w),1-2*(x*x+y*y)],1).reshape(-1,3,3)
def log(r):
 ang=np.arccos(np.clip((np.trace(r,axis1=1,axis2=2)-1)/2,-1,1)); v=np.stack([r[:,2,1]-r[:,1,2],r[:,0,2]-r[:,2,0],r[:,1,0]-r[:,0,1]],1); return v*(ang/(2*np.maximum(np.sin(ang),1e-12)))[:,None]
gt=read(ROOT/'results/bunker/ground_truth/20260720_151037-enu-positions.txt'); gs=np.r_[0,np.cumsum(np.linalg.norm(np.diff(gt[:,1:4],axis=0),axis=1))]
rt=read(ROOT/'work/bunker-diagnosis/stage1-leveling/rtk-derivatives.csv',delimiter=','); origin=gt[0,0]; grid=np.arange(np.ceil(gt[0,0]),np.floor(gt[-1,0])+1); dist=np.interp(grid,gt[:,0],gs); bins=np.arange(0,gs[-1]+200,200)
algos=['dlio','fastlio2','bievr-lio','kiss-icp']; poses={a:read((ROOT/'results/kiss-icp/20261111T125919-20260720_151037/trajectory.tum') if a=='kiss-icp' else next(ROOT.glob('results/bunker/*-'+a+'-20260720_151037'))/'trajectory.tum') for a in algos}
# Component interpolation followed by normalization is adequate at 1s sampling; enforce quaternion hemisphere continuity.
def interpR(a):
 q=a[:,4:8].copy()
 for i in range(1,len(q)):
  if np.dot(q[i-1],q[i])<0:q[i]*=-1
 return mats(np.stack([np.interp(grid,a[:,0],q[:,j]) for j in range(4)],1))
Rs={a:interpR(v) for a,v in poses.items()}; rk=Rs['kiss-icp']; result={'method':{'bin_m':200,'smoothing_s':[5,10],'sampling_s':1,'min_speed_mps':2,'origin_unix':origin,'concentration':'largest 20% of covered 1m distance cells ranked by abs tilt change per metre; partial last cell weighted','selection':'top 3 nonadjacent full 200m bins by sum of within-bin absolute tilt change across 3 LIOs, 10s smoothing; controls lowest-change nonadjacent bins ranked by normalized speed/yaw-rate difference'},'algorithms':{}}
fig,ax=plt.subplots(4,1,figsize=(15,13),sharex=True); table=[]; score=np.zeros(len(bins)-1)
for alg in algos:
 a=poses[alg]; R=Rs[alg]; tilt=np.degrees(np.arccos(np.clip(R[:,2,2],-1,1))); roll=np.degrees(np.unwrap(np.arctan2(R[:,2,1],R[:,2,2]))); pitch=np.degrees(np.arcsin(np.clip(-R[:,2,0],-1,1)))
 # World-Z swing log in body coordinates, invariant to left multiplication by world yaw.
 n=R[:,2,:]; swing=np.stack([-n[:,1],n[:,0]],1); swing*=np.radians(tilt)[:,None]/np.maximum(np.linalg.norm(swing,axis=1),1e-12)[:,None]; swing=np.degrees(swing)
 align=int(np.searchsorted(grid,max(a[0,0],poses['kiss-icp'][0,0]))); C=rk[align]@R[align].T; rel=np.transpose(rk,(0,2,1))@C@R; relvec=np.degrees(log(rel)); valid=(grid>=max(a[0,0],poses['kiss-icp'][0,0]))&(grid<=min(a[-1,0],poses['kiss-icp'][-1,0]))
 for i,v in enumerate([tilt,pitch,roll,np.linalg.norm(relvec,axis=1)]):ax[i].plot(dist/1000,v,label=alg)
 ar={'relative_KISS_alignment_unix':float(grid[align]),'first_last_tilt_deg':[float(tilt[valid][0]),float(tilt[valid][-1])],'windows':{}}
 for width in [5,10]:
  # Fixed centered boxcar smoothing, then 1s increments. Boundaries invalidated.
  smooth=np.convolve(tilt,np.ones(width)/width,mode='same'); dt=np.diff(smooth); ds=np.diff(dist); mid=(dist[1:]+dist[:-1])/2; good=valid[1:]&valid[:-1]&(grid[1:]>a[0,0]+width)&(grid[1:]<a[-1,0]-width)&(ds>2)
  relative_angle=np.linalg.norm(relvec,axis=1); relative_smooth=np.convolve(relative_angle,np.ones(width)/width,mode='same'); relative_dt=np.diff(relative_smooth); increments=np.where(good,abs(dt),0); stats=[]
  for j,(lo,hi) in enumerate(zip(bins[:-1],bins[1:])):
   m=good&(mid>=lo)&(mid<hi); amount=float(np.sum(increments[m])); net=float(np.sum(dt[m])); speed=float(np.median(ds[m])) if m.any() else None; yaw=float(np.median(abs(np.interp(grid[1:][m],rt[:,0],rt[:,10])))) if m.any() else None
   stats.append({'distance_start_m':float(lo),'distance_end_m':float(min(hi,gs[-1])),'absolute_change_deg':amount,'net_change_deg':net,'relative_KISS_angle_absolute_change_deg':float(np.sum(abs(relative_dt[m]))),'relative_KISS_angle_net_change_deg':float(np.sum(relative_dt[m])),'covered_m':float(np.sum(ds[m])),'median_speed_mps':speed,'median_abs_yawrate_degps':yaw}); table.append([alg,width,lo,amount,net,np.sum(ds[m])])
   if width==10 and alg!='kiss-icp' and hi<=gs[-1]:score[j]+=amount
  # Allocate each increment uniformly over its travelled distance, then compute distance-weighted concentration.
  cells=np.arange(np.ceil(dist[0]),np.floor(dist[-1])); density=np.zeros(len(cells)); coverage=np.zeros(len(cells))
  for i in np.where(good)[0]:
   lo=max(0,int(np.floor(dist[i]-cells[0]))); hi=min(len(cells),int(np.ceil(dist[i+1]-cells[0])))
   jj=np.arange(lo,hi); overlap=np.maximum(0,np.minimum(cells[jj]+1,dist[i+1])-np.maximum(cells[jj],dist[i])); density[jj]+=abs(dt[i])/ds[i]*overlap; coverage[jj]+=overlap
  idx=np.where(coverage>0)[0]; idx=idx[np.argsort(-(density[idx]/coverage[idx]))]; budget=.2*sum(coverage); taken=np.minimum(coverage[idx],np.maximum(0,budget-np.r_[0,np.cumsum(coverage[idx])[:-1]])); share=float(np.sum(density[idx]/coverage[idx]*taken)/max(sum(density),1e-12)); peak=np.where(good)[0][np.argmax(abs(dt[good]))]
  ar['windows'][str(width)]={'relative_KISS_angle_absolute_total_deg':float(np.sum(abs(relative_dt[good]))),'relative_KISS_angle_moving_net_deg':float(np.sum(relative_dt[good])),'absolute_total_deg':float(sum(increments)),'net_deg':float(sum(dt[good])),'top20pct_distance_absolute_share':share,'peak_abs_rate':{'unix':float(grid[peak+1]),'elapsed_s':float(grid[peak+1]-origin),'distance_m':float(mid[peak]),'degps':float(dt[peak])},'bins':stats}
 np.savetxt(OUT/(alg+'-route.csv'),np.c_[grid,dist,valid,tilt,pitch,roll,swing,relvec],delimiter=',',header='unix,rtk_distance_m,valid,tilt_deg,pitch_deg,unwrapped_roll_deg,worldZ_swing_body_x_deg,worldZ_swing_body_y_deg,initially_aligned_relative_KISS_log_xyz_deg')
 result['algorithms'][alg]=ar
chosen=[]
for j in np.argsort(-score):
 if score[j]>0 and all(abs(j-k)>1 for k in chosen):chosen.append(int(j))
 if len(chosen)==3:break
windows=[]; used=chosen.copy()
for j in chosen:
 ref=result['algorithms']['fastlio2']['windows']['10']['bins'][j]; candidates=[]
 for k,v in enumerate(result['algorithms']['fastlio2']['windows']['10']['bins']):
  if v['median_speed_mps'] is not None and bins[k+1]<=gs[-1] and all(abs(k-z)>1 for z in used) and score[k]<=np.median(score[score>0]):candidates.append((abs(v['median_speed_mps']-ref['median_speed_mps'])/2+abs(v['median_abs_yawrate_degps']-ref['median_abs_yawrate_degps'])/2,k))
 control=min(candidates)[1] if candidates else None
 if control is not None:used.append(control)
 for kind,k in [('hotspot',j),('control',control)]:
  if k is None:continue
  lo,hi=bins[k:k+2]; ts=np.interp([lo,(lo+hi)/2,hi],gs,gt[:,0]); m=(grid>=ts[0])&(grid<=ts[2]); windows.append({'kind':kind,'paired_hotspot_bin':j,'bin':k,'distance_m':[lo,hi],'unix':ts.tolist(),'elapsed_s':(ts-origin).tolist(),'grade_median_deg':float(np.median(np.interp(grid[m],rt[:,0],rt[:,11]))),'abs_yawrate_median_degps':float(np.median(abs(np.interp(grid[m],rt[:,0],rt[:,10])))),'speed_median_mps':float(np.median(np.interp(grid[m],rt[:,0],rt[:,8])))})
result['selected_windows']=windows; result['sources_sha256']=sources
for axis,label in zip(ax,['geometric tilt [deg]','ZYX pitch [deg]','unwrapped ZYX roll [deg]','initially aligned relative KISS SO3 angle [deg]']):
 axis.set_ylabel(label); axis.grid(); axis.legend(ncol=4)
 for w in windows:
  if w['kind']=='hotspot':axis.axvspan(w['distance_m'][0]/1000,w['distance_m'][1]/1000,alpha=.1,color='red')
ax[-1].set_xlabel('RTK accumulated 3D distance [km]'); fig.tight_layout(); fig.savefig(OUT/'route.png',dpi=140);plt.close(fig)
fig,axes=plt.subplots(2,1,figsize=(14,8),sharex=True)
for alg in algos:
 for axis,width in zip(axes,[5,10]):
  bb=result['algorithms'][alg]['windows'][str(width)]['bins'];axis.plot([(v['distance_start_m']+v['distance_end_m'])/2000 for v in bb],[v['absolute_change_deg'] for v in bb],label=alg);axis.set_ylabel(str(width)+'s abs change / 200m [deg]');axis.grid();axis.legend()
axes[-1].set_xlabel('RTK distance [km]');fig.tight_layout();fig.savefig(OUT/'concentration.png',dpi=140);plt.close(fig)
assert all(hashlib.sha256((ROOT/p).read_bytes()).hexdigest()==v for p,v in sources.items());result['validation']={'finite_inputs':True,'strict_time_all_poses':all(bool(np.all(np.diff(v[:,0])>0)) for v in poses.values()),'hash_unchanged':True,'bag_reads':0}
(OUT/'analysis.json').write_text(json.dumps(result,indent=2)); (OUT/'selected-windows.json').write_text(json.dumps(windows,indent=2))
print(json.dumps({a:{w:{k:v for k,v in s.items() if k!='bins'} for w,s in r['windows'].items()} for a,r in result['algorithms'].items()},indent=2)); print(json.dumps(windows,indent=2))

fig,axes=plt.subplots(3,3,figsize=(15,10),sharex=True)
for col,alg in enumerate(algos[:3]):
 b=read(ROOT/('work/bunker-diagnosis/stage2-state-config/'+alg+'-10s.csv'),delimiter=',')
 for j in range(3):
  axes[0,col].plot(b[:,1]/1000,b[:,11+j],label='xyz'[j]); axes[1,col].plot(b[:,1]/1000,b[:,14+j],label='xyz'[j])
 axes[2,col].plot(b[:,1]/1000,b[:,3],label='tilt');axes[2,col].plot(b[:,1]/1000,b[:,5],label='pitch')
 if alg=='fastlio2':
  pre=read(ROOT/'work/bunker-diagnosis/motion-bias/source-mat_pre.txt');g=pre[:,22:25];ga=np.degrees(np.arctan2(np.linalg.norm(g[:,:2],axis=1),-g[:,2]));axes[2,col].plot(b[:,1]/1000,ga,label='g_pre vs -Z')
 for row,label in enumerate(['bg [rad/s]','ba [m/s2]','tilt/pitch/g [deg]']):
  axes[row,col].set_title(alg+' '+label);axes[row,col].grid();axes[row,col].legend(fontsize=7)
  for w in windows:
   if w['kind']=='hotspot':axes[row,col].axvspan(w['distance_m'][0]/1000,w['distance_m'][1]/1000,alpha=.1,color='red')
 axes[-1,col].set_xlabel('RTK distance [km]')
fig.tight_layout();fig.savefig(OUT/'states-route.png',dpi=130);plt.close(fig)
result['sources_sha256']=sources
assert all(hashlib.sha256((ROOT/p).read_bytes()).hexdigest()==v for p,v in sources.items())
(OUT/'analysis.json').write_text(json.dumps(result,indent=2))
