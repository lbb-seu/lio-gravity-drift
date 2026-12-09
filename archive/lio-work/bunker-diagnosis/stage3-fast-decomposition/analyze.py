"""Independent rotation-only reconstruction; reads caches, never invokes an estimator."""
import pathlib,json,hashlib,csv
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
ROOT=pathlib.Path('/workspace') if pathlib.Path('/workspace/results').exists() else pathlib.Path(__file__).resolve().parents[3]
O=ROOT/'work/bunker-diagnosis/stage3-fast-decomposition'; sources={}
def path(p):
 p=ROOT/p;sources[str(p.relative_to(ROOT))]=hashlib.sha256(p.read_bytes()).hexdigest();return p
def exp(v):
 a=np.linalg.norm(v);K=np.array([[0,-v[2],v[1]],[v[2],0,-v[0]],[-v[1],v[0],0]])
 return np.eye(3)+np.sinc(a/np.pi)*K+(0.5 if a<1e-8 else (1-np.cos(a))/a**2)*K@K
def log(R):
 v=np.array([R[2,1]-R[1,2],R[0,2]-R[2,0],R[1,0]-R[0,1]])/2;a=np.arccos(np.clip((np.trace(R)-1)/2,-1,1));return v*(1 if a<1e-7 else a/np.sin(a))
def mats(q):
 q=q/np.linalg.norm(q,axis=1)[:,None];x,y,z,w=q.T
 return np.stack([1-2*(y*y+z*z),2*(x*y-z*w),2*(x*z+y*w),2*(x*y+z*w),1-2*(x*x+z*z),2*(y*z-x*w),2*(x*z-y*w),2*(y*z+x*w),1-2*(x*x+y*y)],1).reshape(-1,3,3)
def euler(R):return np.array([np.arctan2(R[2,1],R[2,2]),np.arcsin(np.clip(-R[2,0],-1,1)),np.arctan2(R[1,0],R[0,0])])
def wrap(a):return (a+np.pi)%(2*np.pi)-np.pi
def stats(a):return dict(min=float(np.min(a)),median=float(np.median(a)),mean=float(np.mean(a)),max=float(np.max(a)))
imu=np.load(path('work/bunker-diagnosis/stage1-leveling/imu-raw.npz'))['imu'];it=imu[:,0];g=imu[:,5:8];t0=it[0]
fp=path(str(next(ROOT.glob('results/bunker/*-fastlio2-20260720_151037/trajectory.tum')).relative_to(ROOT)));f=np.loadtxt(fp);R=mats(f[:,4:8]);t=f[:,0]
pp=path('work/bunker-diagnosis/motion-bias/source-mat_pre.txt');pre=np.loadtxt(pp);tokens=[l.split() for l in pp.read_text().splitlines()];bg=pre[:,16:19]
# C++ ostream defaultfloat has six significant digits, not six digits after decimal.
def quantum(s):return 10.**(int(np.floor(np.log10(abs(float(s)))))-5) if float(s)!=0 else 1e-6
half=np.array([[quantum(s)/2 for s in row[16:19]] for row in tokens])
scan=np.asarray(json.loads(path('results/bunker/20260720_151037-scan-times.json').read_text())['rows']);idx=np.searchsorted(scan[:,2],t);assert np.max(abs(scan[idx,2]-t))==0;assert np.all(np.diff(idx)==1)
assert len(pre)==len(t)==9042 and len(it)==90450 and np.all(np.diff(it)>0)
# All sync_packages groups are determined by scan-end header and raw timestamp order.
assert not np.any(np.isin(it,scan[:,2])) # equality edge in source while condition absent in this input
endidx=np.searchsorted(it,t,side='right')-1
assert np.all(endidx>=0) and t[-1]<it[-1]
qp=np.array([[len(s.split('.')[-1]) for s in row.split()[4:8]] for row in fp.read_text().splitlines()]);assert np.all(qp==9)
rows=[];dtall=[];extra=[];maxerr=0.;maxspan=0.;linerrs=[];bounds=[]
for i in range(1,len(t)):
 a,b=t[i-1:i+1];j0,j1=endidx[i-1:i+1];steps=[]
 for j in range(j0,j1):
  if it[j+1]<a:continue
  steps.append(((g[j]+g[j+1])/2,it[j+1]-max(it[j],a)))
 assert steps
 steps.append((steps[-1][0],abs(b-it[j1])))
 spanerr=abs(sum(d for v,d in steps)-(b-a));maxspan=max(maxspan,spanerr);assert spanerr<1e-10
 D=np.eye(3);Dplus=np.eye(3);Dminus=np.eye(3)
 for v,d in steps:
  D=D@exp((v-bg[i])*d);Dplus=Dplus@exp((v-bg[i]-half[i])*d);Dminus=Dminus@exp((v-bg[i]+half[i])*d)
  dtall.append(d)
 P=R[i-1]@D;U=P.T@R[i];maxerr=max(maxerr,float(np.max(abs(R[i-1]@D@U-R[i]))))
 # Fixed alternative: linearly interpolate boundary gyro, trapezoidal steps.
 tt=np.r_[a,it[(it>a)&(it<b)],b];gg=np.stack([np.interp(tt,it,g[:,ax]) for ax in range(3)],1);L=np.eye(3)
 for v,d in zip((gg[:-1]+gg[1:])/2,np.diff(tt)):L=L@exp((v-bg[i])*d)
 le=log(D.T@L);linerrs.append(le)
 ep=euler(P);e0=euler(R[i-1]);e1=euler(R[i]);dp=wrap(ep-e0)[1];du=wrap(e1-ep)[1]
 sens=[wrap(euler(R[i-1]@X)[1]-ep[1]) for X in [Dplus,Dminus]];bounds.append(sens)
 row=[i,a,b,b-t0,b-a,j0,j1,abs(b-it[j1]),*log(D),*log(U),dp,du,e0[1],ep[1],e1[1],*le,*sens]
 rows.append(row);extra.append(b-it[j1])
rows=np.array(rows);assert np.isfinite(rows).all();deg=180/np.pi
names='row,prev_header,header,elapsed,frame_dt,imu_first_idx,imu_last_idx,extrapolation_dt,predict_x,predict_y,predict_z,update_x,update_y,update_z,predict_pitch_change,update_pitch_change,prev_pitch,pred_pitch,post_pitch,linear_diff_x,linear_diff_y,linear_diff_z,bg_plus_pitch_diff,bg_minus_pitch_diff'.split(',')
np.savetxt(O/'frames.csv',rows,delimiter=',',header=','.join(names),comments='')
# RTK distance is an existing derived cache, no bag reads.
rt=np.loadtxt(path('work/bunker-diagnosis/stage1-leveling/rtk-derivatives.csv'),delimiter=',');dist=rt[:,1];km=np.interp(rows[:,2],rt[:,0],dist)/1000
# KISS reference at exact FAST end points via SO3 interpolation.
k=np.loadtxt(path('results/kiss-icp/20261111T125919-20260720_151037/trajectory.tum'));KR=mats(k[:,4:8]);kt=k[:,0]
def kat(x):
 j=int(np.clip(np.searchsorted(kt,x)-1,0,len(kt)-2));assert kt[0]<=x<=kt[-1];return KR[j]@exp(log(KR[j].T@KR[j+1])*(x-kt[j])/(kt[j+1]-kt[j]))
ref=[]
for step in [5,10]:
 for start in range(0,len(rows)-step+1,step):
  end=start+step;a=rows[start,1];b=rows[end-1,2];Q=np.eye(3);V=np.eye(3);ps=np.zeros(3);us=np.zeros(3)
  for h in range(start,end):
   Q=Q@exp(rows[h,8:11]);V=V@exp(rows[h,11:14]);ps+=R[start].T@R[h]@rows[h,8:11];us+=R[start].T@(R[h]@exp(rows[h,8:11]))@rows[h,11:14]
  ref.append([step,a,b,*log(kat(a).T@kat(b)),*log(Q),*log(R[start].T@R[end]),*log(V),*ps,*us])
np.savetxt(O/'kiss-blocks.csv',ref,delimiter=',',header='frames,start,end,kiss_x,kiss_y,kiss_z,pred_product_x,pred_product_y,pred_product_z,post_x,post_y,post_z,update_product_x,update_product_y,update_product_z,pred_transport_sum_x,pred_transport_sum_y,pred_transport_sum_z,update_transport_sum_x,update_transport_sum_y,update_transport_sum_z',comments='')
segments=[]
for lo in range(0,900,150):
 m=(rows[:,3]>=lo)&(rows[:,3]<(lo+150 if lo<750 else 906));segments.append(dict(start_s=lo,N=int(m.sum()),predict_pitch_deg=float(rows[m,14].sum()*deg),update_pitch_deg=float(rows[m,15].sum()*deg),net_pitch_deg=float((rows[m,14]+rows[m,15]).sum()*deg)))
fig,axs=plt.subplots(3,1,figsize=(12,10),sharex=True)
for col,label in [(14,'predict pitch changes'),(15,'update pitch changes')]:axs[0].plot(km,np.cumsum(rows[:,col])*deg,label=label)
axs[0].plot(km,(rows[:,18]-rows[0,16])*deg,label='net post pitch');axs[0].set_ylabel('cumulative degrees')
for ax in range(3):axs[1].plot(km,np.cumsum(rows[:,8+ax])*deg,label='predict local '+'xyz'[ax]);axs[2].plot(km,np.cumsum(rows[:,11+ax])*deg,label='update local '+'xyz'[ax])
for ax in axs:ax.grid();ax.legend()
axs[-1].set_xlabel('RTK cumulative path km');fig.tight_layout();fig.savefig(O/'decomposition.png',dpi=140)
# Synthetic tests: known bias cancellation and noncommuting rotation composition, exp/log roundtrip.
v=np.array([.02,-.03,.04]);bias=np.array([-.084,-.121,.006]);assert np.max(abs(exp((v+bias-bias)*.1)-exp(v*.1)))<1e-14
assert np.max(abs(log(exp(v))-v))<1e-12
A=exp(v);B=exp(v[::-1]);C=exp(-v*.3);assert np.max(abs(A@B@(B.T@A.T@C)-C))<1e-14
q=f[:,4:8];normerr=abs(np.linalg.norm(q,axis=1)-1)
# Re-round normalized quaternion to actual 9-decimal encoding.
qr=np.round(q/np.linalg.norm(q,axis=1)[:,None],9);RR=mats(qr);qerr=np.array([np.linalg.norm(log(x.T@y)) for x,y in zip(R,RR)])
cache=np.array([euler(x) for x in R[:-1]])*57.3;cacheerr=np.linalg.norm(cache-pre[1:,1:4],axis=1)
for p in ['algorithms/fastlio2/src/FAST_LIO/src/IMU_Processing.hpp','algorithms/fastlio2/src/FAST_LIO/src/laserMapping.cpp','algorithms/fastlio2/src/FAST_LIO/include/use-ikfom.hpp','work/bunker-diagnosis/motion-bias/source-mat_pre-identity.json']:path(p)
reference_summary={}
ref=np.array(ref)
for step in [5,10]:
 z=ref[ref[:,0]==step];dur=z[:,2]-z[:,1];err=z[:,15:18]-z[:,3:6];u=z[:,18:21];reference_summary[str(step/10)+'s']=dict(N=len(z),pred_minus_kiss_rate_mean_radps=np.mean(err/dur[:,None],axis=0).tolist(),pred_minus_kiss_rate_rms_radps=np.sqrt(np.mean((err/dur[:,None])**2,axis=0)).tolist(),update_dot_pred_minus_kiss_fraction_negative=float(np.mean(np.sum(err*u,axis=1)<0)),note='Rotation-vector transport sums approximate finite block increments; KISS is not attitude GT. Negative dot means correction opposes reference difference.')
path(str(fp.parent.relative_to(ROOT)/'rosparams.yaml'))
result=dict(baseline_trajectory=str(fp.relative_to(ROOT)),analyzed_header_range=[float(t[0]),float(t[-1])],consumed_imu_index_range=[int(endidx[0]),int(endidx[-1])],reference_summary=reference_summary,N_frames=len(t),N_intervals=len(rows),imu_N=len(it),scan_indices=[int(idx[0]),int(idx[-1])],scan_contiguous=True,input_imu_dt=stats(np.diff(it)),frame_dt=stats(np.diff(t)),integration_dt=stats(dtall),extrapolation_dt=stats(extra),integration_span_error_max_s=maxspan,composition_max_matrix_error=maxerr,predict_pitch_sum_deg=float(rows[:,14].sum()*deg),update_pitch_sum_deg=float(rows[:,15].sum()*deg),net_pitch_deg=float((rows[-1,18]-rows[0,16])*deg),predict_local_rotvec_sum_deg=(rows[:,8:11].sum(0)*deg).tolist(),update_local_rotvec_sum_deg=(rows[:,11:14].sum(0)*deg).tolist(),linear_alternative_pitch_pred_sum_deg=float((rows[:,14]+np.array([wrap(euler(R[i]@exp(rows[i,8:11])@exp(rows[i,19:22]))[1]-rows[i,17]) for i in range(len(rows))])).sum()*deg),linear_rotation_difference_deg=stats(np.linalg.norm(linerrs,axis=1)*deg),bg_quantum_radps=half.max(0).tolist(),bg_signed_halfquantum_pitch_sum_change_deg=(np.sum(bounds,axis=0)*deg).tolist(),quaternion_norm_abs_error=stats(normerr),quaternion_roundtrip_rotation_error_deg=stats(qerr*deg),quaternion_conservative_endpoint_angle_bound_deg=float(4*np.sqrt(4)*.5e-9*deg),cached_prev_euler_error_deg=stats(cacheerr),segments=segments,tests='known bias, exp/log, noncommuting composition, nine-decimal quaternion roundtrip passed',sources_sha256=sources)
for p,h in sources.items():assert hashlib.sha256((ROOT/p).read_bytes()).hexdigest()==h
(O/'analysis.json').write_text(json.dumps(result,indent=2)+'\n');print(json.dumps({k:v for k,v in result.items() if k!='sources_sha256'},indent=2))
