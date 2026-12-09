"""Read cached IMU and existing trajectories only; no bag / estimator invocation."""
import pathlib,json,hashlib,csv
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
ROOT=pathlib.Path('/workspace'); O=ROOT/'work/bunker-diagnosis/stage2-gyro'; sources={}
def load(p,kind='txt'):
 p=ROOT/p;sources[str(p.relative_to(ROOT))]=hashlib.sha256(p.read_bytes()).hexdigest()
 return np.loadtxt(p,delimiter=',' if kind=='csv' else None) if kind in ('txt','csv') else (np.load(p)['imu'] if kind=='npz' else json.loads(p.read_text()))
def mats(q):
 q=q/np.linalg.norm(q,axis=1)[:,None];x,y,z,w=q.T
 return np.stack([1-2*(y*y+z*z),2*(x*y-z*w),2*(x*z+y*w),2*(x*y+z*w),1-2*(x*x+z*z),2*(y*z-x*w),2*(x*z-y*w),2*(y*z+x*w),1-2*(x*x+y*y)],1).reshape(-1,3,3)
def log(R):
 v=np.stack([R[...,2,1]-R[...,1,2],R[...,0,2]-R[...,2,0],R[...,1,0]-R[...,0,1]],-1)/2
 a=np.arccos(np.clip((np.trace(R,axis1=-2,axis2=-1)-1)/2,-1,1));return v*np.where(a<1e-7,1,a/np.maximum(np.sin(a),1e-15))[...,None]
def exp(v):
 a=np.linalg.norm(v);K=np.array([[0,-v[2],v[1]],[v[2],0,-v[0]],[-v[1],v[0],0]])
 return np.eye(3)+np.sinc(a/np.pi)*K+(0.5 if a<1e-8 else (1-np.cos(a))/a**2)*K@K
def fit(x,y):
 out=[]
 for k in range(3):
  A=np.c_[x[:,k],np.ones(len(x))];c=np.linalg.lstsq(A,y[:,k],rcond=None)[0];err=y[:,k]-A@c
  se=np.sqrt(np.diag(np.linalg.pinv(A.T@A))*np.sum(err**2)/max(len(x)-2,1))
  out.append(dict(axis='xyz'[k],slope=c[0],intercept=c[1],ols_se_iid_not_valid_CI=se.tolist(),r=float(np.corrcoef(x[:,k],y[:,k])[0,1]),reference_std=float(x[:,k].std()),condition=float(np.linalg.cond(A)),rmse=float(np.sqrt(np.mean(err**2)))))
 return out
imu=load('work/bunker-diagnosis/stage1-leveling/imu-raw.npz','npz');it=imu[:,0];g=imu[:,5:8];t0=it[0]
sel=load('work/bunker-diagnosis/stage1-leveling/selection.json','json');load('work/bunker-diagnosis/stage1-leveling/analysis.json','json')
k=load('results/kiss-icp/20261111T125919-20260720_151037/trajectory.tum');kt=k[:,0];R=mats(k[:,4:8]);assert len(k)==9046
f=load('work/bunker-diagnosis/motion-bias/source-mat_pre.txt');ft=load(str(next(ROOT.glob('results/bunker/*-fastlio2-20260720_151037/trajectory.tum')).relative_to(ROOT)))[:,0];assert len(f)==len(ft)
scan=load('results/bunker/20260720_151037-scan-times.json','json');scan=np.asarray(scan['rows']);idx=np.clip(np.searchsorted(scan[:,2],ft),1,len(scan)-1);idx-=abs(scan[idx-1,2]-ft)<abs(scan[idx,2]-ft);origin=np.median(scan[idx,1]-f[:,0]); ftime=origin+f[:,0]
rt=load('work/bunker-diagnosis/stage1-leveling/rtk-derivatives.csv','csv');wins=[(c['start_offset_s'],'fixed_moving') for c in sel['candidates'] if c['accepted']]
assert [w[0] for w in wins]==[125,240,495,815]
for s in np.arange(0,900,5):
 m=(rt[:,0]>=t0+s)&(rt[:,0]<t0+s+5)
 if m.sum()>=45 and np.all(rt[m,-1]==1) and np.all(rt[m,8]<=.5):wins.append((float(s),'low_speed_not_zero_rotation'))
def rotation_at(t):
 j=int(np.clip(np.searchsorted(kt,t)-1,0,len(kt)-2));return R[j]@exp(log(R[j].T@R[j+1])*(t-kt[j])/(kt[j+1]-kt[j]))
rows=[]
for s,kind in wins:
 lo=t0+s;hi=lo+5;m=(it>=lo)&(it<hi);b=(ftime>=lo)&(ftime<hi);j=np.searchsorted(kt,[lo,hi]);a,z=j;ref=log(rotation_at(lo).T@rotation_at(hi))/5;mean=g[m].mean(0);bg=f[b,16:19].mean(0)
 row=dict(start_offset_s=s,start_header=lo,end_header=hi,kind=kind,N=int(m.sum()),FAST_N=int(b.sum()),kiss_endpoint_error_s=float(max(abs(kt[j]-[lo,hi]))),pitch_start_deg=float(f[b,2][0]),pitch_end_deg=float(f[b,2][-1]))
 for v,name in [(mean,'raw'),(g[m].std(0,ddof=1),'std'),(bg,'FAST_bg'),(ref,'kiss_motion'),(mean-bg,'raw_minus_bg'),(mean-bg-ref,'motion_corrected_minus_bg')]:
  for ax,val in zip('xyz',v):row[name+'_'+ax+'_radps']=float(val);row[name+'_'+ax+'_degps']=float(np.degrees(val))
 rows.append(row)
with (O/'gyro-residual-windows.csv').open('w') as h:
 w=csv.DictWriter(h,rows[0].keys());w.writeheader();w.writerows(rows)
# Exact IMU timestamp interval trapezoid, interpolated boundaries; non-overlapping lidar blocks.
cumulative=np.vstack([np.zeros(3),np.cumsum(np.diff(it)[:,None]*(g[1:]+g[:-1])/2,axis=0)])
def primitive(q):
 j=np.clip(np.searchsorted(it,q,side='right')-1,0,len(it)-2);d=q-it[j];slope=(g[j+1]-g[j])/(it[j+1]-it[j])[:,None]
 return cumulative[j]+g[j]*d[:,None]+slope*d[:,None]**2/2
def means(edges,lag=0):
 v=primitive(edges+lag);return np.diff(v,axis=0)/np.diff(edges)[:,None]
res={};fig,axs=plt.subplots(3,1,figsize=(13,9),sharex=True)
for step in [5,10]:
 inds=np.arange(10,len(kt)-10,step);edges=kt[inds];mid=(edges[:-1]+edges[1:])/2;dt=np.diff(edges);x=log(np.transpose(R[inds[:-1]],(0,2,1))@R[inds[1:]])/dt[:,None];y=means(edges);half=mid<t0+450
 segments=[]
 for s in range(0,900,150):
  m=(mid>=t0+s)&(mid<t0+s+150);ff=fit(x[m],y[m]);bb=np.array([np.interp(mid[m],ftime,f[:,16+a]).mean() for a in range(3)])
  segments.append(dict(start=s,N=int(m.sum()),fit=ff,FAST_bg_mean=bb.tolist()))
 train=fit(x[half],y[half]);pred=np.array([q['slope'] for q in train])*x[~half]+np.array([q['intercept'] for q in train]);lags=np.arange(-.2,.20001,.01);corr=[]
 for lag in lags:
  yy=means(edges,lag);corr.append([np.corrcoef(x[half,a],yy[half,a])[0,1] for a in range(3)])
 corr=np.array(corr);peaks=[]
 for a in range(3):
  order=np.argsort(corr[:,a])[::-1];j=order[0];lag=lags[j];yy=means(edges,lag)
  peaks.append(dict(axis='xyz'[a],lag_s=float(lag),correlation=float(corr[j,a]),runnerup_lag_s=float(lags[order[1]]),runnerup_correlation=float(corr[order[1],a]),boundary=bool(j in (0,len(lags)-1)),holdout_correlation=float(np.corrcoef(x[~half,a],yy[~half,a])[0,1]),interpretation='grid peak only; broad near-equal adjacent peaks are not identifiable timing calibration'))
 # Sensitivity: bias-subtracted IMU SO3 composition vs arithmetic integral.
 composition_errors=[];assumed_bias=np.array([-.084,-.121,.006])
 for a,b,avg in zip(edges[:-1],edges[1:],y):
  tt=np.r_[a,it[(it>a)&(it<b)],b];gg=np.stack([np.interp(tt,it,g[:,ax]) for ax in range(3)],1)-assumed_bias;Q=np.eye(3)
  for vv,dd in zip((gg[:-1]+gg[1:])/2,np.diff(tt)):Q=Q@exp(vv*dd)
  composition_errors.append(log(Q)/(b-a)-(avg-assumed_bias))
 ce=np.abs(composition_errors)
 res[str(step/10)+'s']=dict(arithmetic_vs_SO3_sensitivity_assumed_bias=assumed_bias.tolist(),arithmetic_vs_SO3_abs_p95_radps=np.percentile(ce,95,axis=0).tolist(),arithmetic_vs_SO3_abs_max_radps=ce.max(0).tolist(),N=len(x),actual_dt_range=[dt.min(),dt.max()],global_fit=fit(x,y),segments=segments,first_half_fit=train,second_half_fit=fit(x[~half],y[~half]),train_model_holdout_rmse=np.sqrt(np.mean((y[~half]-pred)**2,axis=0)).tolist(),lag_peaks=peaks,lag_grid_s=lags.tolist(),lag_correlations=corr.tolist())
 np.savetxt(O/('regression-'+str(step)+'.csv'),np.c_[mid-t0,x,y],delimiter=',',header='elapsed,lidar_x,lidar_y,lidar_z,raw_x,raw_y,raw_z')
 for a in range(3):axs[a].plot(mid-t0,y[:,a]-x[:,a],alpha=.5,label=str(step/10)+'s raw-reference');axs[a].set_ylabel('xyz'[a]+' [rad/s]')
for a in range(3):axs[a].plot(ftime-t0,f[:,16+a],label='FAST bg');axs[a].legend();axs[a].grid()
axs[-1].set_xlabel('seconds since first IMU header');fig.tight_layout();fig.savefig(O/'gyro-reference.png',dpi=140)
# Independent synthetic rotation direction + constant body rate bias and diagonal scale regression.
t=np.arange(500)*.02;omega=np.c_[.03*np.sin(t),.02*np.cos(t*.7),.1*np.sin(t*.3)];Rs=np.array([exp(v*.02) for v in omega]);recover=log(Rs)/.02;scale=np.array([1.03,.98,1.01]);bias=np.array([-.084,-.121,.006]);syn=fit(recover,omega*scale+bias);assert np.max(abs(recover-omega))<1e-11
assert np.max(abs(np.array([a['slope'] for a in syn])-scale))<1e-9;assert np.max(abs(np.array([a['intercept'] for a in syn])-bias))<1e-9
constant=log(np.linalg.matrix_power(exp(np.array([.01,-.02,.03])*.01),100));assert np.max(abs(constant-[.01,-.02,.03]))<1e-12
assert np.all(np.diff(it)>0) and np.isfinite(imu).all();assert it[0]<kt[10] and kt[-11]<it[-1]
for p,h in sources.items():assert hashlib.sha256((ROOT/p).read_bytes()).hexdigest()==h
res['validation']=dict(synthetic_max_rate_error=float(abs(recover-omega).max()),synthetic_fit=syn,sources_sha256_before_after_equal=sources,imu_N=len(it),imu_origin=t0,FAST_header_elapsed_origin=origin,FAST_origin_spread_s=float(np.ptp(scan[idx,1]-f[:,0])),dimension_only_0005_integrated_904s_deg=float(np.degrees(.0005*904)))
(O/'regression.json').write_text(json.dumps(res,indent=2,allow_nan=False)+'\n');print(json.dumps({'windows':rows[:4],'fits':{k:v['global_fit'] for k,v in res.items() if k!='validation'}},indent=2))
