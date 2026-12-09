"""Offline full-common-coverage cached-IMU diagnostic; never reads bags or runs estimators."""
import pathlib,json,hashlib,csv
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
ROOT=pathlib.Path('/workspace'); O=ROOT/'work/bunker-diagnosis/stage3-residual-integral'; sources={}
def load(p,kind='txt'):
 p=ROOT/p;sources[str(p.relative_to(ROOT))]=hashlib.sha256(p.read_bytes()).hexdigest()
 return np.loadtxt(p,delimiter=',' if kind=='csv' else None) if kind in ('txt','csv') else np.load(p)['imu']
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
imu=load('work/bunker-diagnosis/stage1-leveling/imu-raw.npz','npz');it=imu[:,0];gyro=imu[:,5:8];t0=it[0]
k=load('results/kiss-icp/20261111T125919-20260720_151037/trajectory.tum');kt=k[:,0];KR=mats(k[:,4:8])
gt=load('results/bunker/ground_truth/20260720_151037-enu-positions.txt');gs=np.r_[0,np.cumsum(np.linalg.norm(np.diff(gt[:,1:4],axis=0),axis=1))]
f=load('work/bunker-diagnosis/motion-bias/source-mat_pre.txt')
poses={a:load(str(next(ROOT.glob('results/bunker/*-'+a+'-20260720_151037/trajectory.tum')).relative_to(ROOT))) for a in ['fastlio2','dlio']}
d=load('work/bunker-diagnosis/motion-bias/dlio-bias.csv','csv');bt={'fastlio2':poses['fastlio2'][:,0],'dlio':1784535039.0004845+d[:,0]};bg={'fastlio2':f[:,16:19],'dlio':d[:,4:7]}
assert len(f)==len(bt['fastlio2']) and len(imu)==90450
for t in [it,kt,gt[:,0],*bt.values()]:assert np.all(np.diff(t)>0)
for v in [imu,k,gt,f,d,*poses.values()]:assert np.isfinite(v).all()
# Leave 0.15 seconds at DLIO state boundaries for the predeclared timing sensitivity.
lo=max(it[0],kt[0],gt[0,0],bt['fastlio2'][0],bt['dlio'][0]+.15,*[v[0,0] for v in poses.values()]);hi=min(it[-1],kt[-1],gt[-1,0],bt['fastlio2'][-1],bt['dlio'][-1]-.15,*[v[-1,0] for v in poses.values()])
def rots_at(t,times,Rs):
 j=np.clip(np.searchsorted(times,t,side='right')-1,0,len(times)-2);u=(t-times[j])/(times[j+1]-times[j]);return np.array([Rs[q]@exp(log(Rs[q].T@Rs[q+1])*v) for q,v in zip(j,u)])
def integral(times,values,q):
 c=np.vstack([np.zeros(3),np.cumsum(np.diff(times)[:,None]*(values[1:]+values[:-1])/2,axis=0)]);j=np.clip(np.searchsorted(times,q,side='right')-1,0,len(times)-2);dt=q-times[j];s=(values[j+1]-values[j])/(times[j+1]-times[j])[:,None]
 assert q.min()>=times[0] and q.max()<=times[-1]
 return c[j]+values[j]*dt[:,None]+s*dt[:,None]**2/2

def csvwrite(name,arr,header):np.savetxt(O/name,arr,delimiter=',',header=header)
def regress(x,y):
 rows=[]
 for a in range(3):
  xx=x[:,a];yy=y[:,a];k,b=np.linalg.lstsq(np.c_[xx,np.ones(len(xx))],yy,rcond=None)[0];kr,br=np.linalg.lstsq(np.c_[yy,np.ones(len(xx))],xx,rcond=None)[0]
  rows.append(dict(axis='xyz'[a],N=len(xx),k=float(k),b=float(b),k_reverse=float(kr),b_reverse=float(br),inverse_k_reverse=float(1/kr),reference_std=float(xx.std()),raw_std=float(yy.std()),r=float(np.corrcoef(xx,yy)[0,1])))
 return rows
res={'coverage':{'start_header':lo,'end_header':hi,'start_offset_s':lo-t0,'end_offset_s':hi-t0,'duration_s':hi-lo,'distance_km':float((np.interp(hi,gt[:,0],gs)-np.interp(lo,gt[:,0],gs))/1000)},'widths':{}}
fig,ax=plt.subplots(5,2,figsize=(15,16),sharex=True);fig2,ax2=plt.subplots(3,2,figsize=(15,10),sharex=True)
for width in [.5,1.]:
 edges=np.r_[lo+np.arange(int((hi-lo)//width)+1)*width,hi];edges=np.unique(edges);dt=np.diff(edges);mid=(edges[1:]+edges[:-1])/2;R=rots_at(edges,kt,KR);rv=log(np.transpose(R[:-1],(0,2,1))@R[1:]);rawinc=np.diff(integral(it,gyro,edges),axis=0);x=rv/dt[:,None];y=rawinc/dt[:,None];wr={'global_regression':regress(x,y),'algorithms':{},'segments60s':[]}
 for start in np.arange(0,hi-t0,60):
  m=(edges[:-1]>=t0+start)&(edges[1:]<=t0+start+60)
  if m.sum()<5:continue
  row={'start_offset_s':float(start),'covered_start_offset_s':float(edges[:-1][m][0]-t0),'covered_end_offset_s':float(edges[1:][m][-1]-t0),'N':int(m.sum()),'regression':regress(x[m],y[m])}
  for alg in bg:
   # time-weighted mean over exact segment support
   endpoints=np.array([edges[:-1][m][0],edges[1:][m][-1]]); row[alg+'_bg_mean']=(np.diff(integral(bt[alg],bg[alg],endpoints),axis=0)[0]/np.diff(endpoints)[0]).tolist()
  wr['segments60s'].append(row)
 csvwrite('regression-'+str(width)+'s.csv',np.c_[edges[:-1]-t0,edges[1:]-t0,x,y],'start_offset_s,end_offset_s,reference_x,reference_y,reference_z,raw_x,raw_y,raw_z')
 for col,alg in enumerate(bg):
  binc=np.diff(integral(bt[alg],bg[alg],edges),axis=0);inc=rawinc-binc-rv;cum=np.vstack([np.zeros(3),np.cumsum(inc,axis=0)])
  # Transport each small residual vector using KISS interval-start rotation into its common initial frame.
  transport=np.einsum('nij,nj->ni',np.transpose(R[0])@R[:-1],inc);worldcum=np.vstack([np.zeros(3),np.cumsum(transport,axis=0)])
  ar=rots_at(edges,poses[alg][:,0],mats(poses[alg][:,4:8]));rel=ar[0].T@ar@np.transpose(R,(0,2,1))@R[0];relative=log(rel);relative_deg=np.degrees(relative)
  roll=np.degrees(np.unwrap(np.arctan2(ar[:,2,1],ar[:,2,2])));pitch=np.degrees(np.arcsin(np.clip(-ar[:,2,0],-1,1)));tilt=np.degrees(np.arccos(np.clip(ar[:,2,2],-1,1)));dist=np.interp(edges,gt[:,0],gs)/1000
  stats={'net_rad':cum[-1].tolist(),'net_deg':np.degrees(cum[-1]).tolist(),'absolute_increment_sum_rad':abs(inc).sum(0).tolist(),'absolute_increment_sum_deg':np.degrees(abs(inc).sum(0)).tolist(),'transport_KISS_initial_net_deg':np.degrees(worldcum[-1]).tolist(),'orientation_first_last_deg':{'roll':[float(roll[0]),float(roll[-1])],'pitch':[float(pitch[0]),float(pitch[-1])],'tilt':[float(tilt[0]),float(tilt[-1])]},'relative_change_log_final_deg':relative_deg[-1].tolist(),'quarters':[],'descriptive_KISS_initial_frame_shape':[]}
  for a in range(3):
   rr=np.corrcoef(worldcum[:,a],relative[:,a])[0,1];coef=np.linalg.lstsq(np.c_[worldcum[:,a],np.ones(len(cum))],relative[:,a],rcond=None)[0];half=edges<(lo+hi)/2;train=np.linalg.lstsq(np.c_[worldcum[half,a],np.ones(half.sum())],relative[half,a],rcond=None)[0];pred=np.c_[worldcum[~half,a],np.ones((~half).sum())]@train
   stats['descriptive_KISS_initial_frame_shape'].append({'axis':'xyz'[a],'r':float(rr),'scale':float(coef[0]),'intercept_rad':float(coef[1]),'first_half_scale':float(train[0]),'second_half_rmse_deg':float(np.degrees(np.sqrt(np.mean((pred-relative[~half,a])**2))))})
  for q in range(4):
   m=(mid>=lo+(hi-lo)*q/4)&(mid<lo+(hi-lo)*(q+1)/4);stats['quarters'].append({'quarter':q+1,'net_deg':np.degrees(inc[m].sum(0)).tolist(),'absolute_deg':np.degrees(abs(inc[m]).sum(0)).tolist()})
  if alg=='dlio':
   stats['bias_timing_shift_fixed_sensitivity']={}
   for shift in [-.15,.15]:
    shifted=rawinc-np.diff(integral(bt[alg],bg[alg],edges+shift),axis=0)-rv;scum=np.vstack([np.zeros(3),np.cumsum(shifted,axis=0)]);stats['bias_timing_shift_fixed_sensitivity'][str(shift)]={'net_deg':np.degrees(scum[-1]).tolist(),'max_abs_cumulative_change_deg':np.degrees(abs(scum-cum).max(0)).tolist()}
  wr['algorithms'][alg]=stats
  csvwrite(alg+'-integral-'+str(width)+'s.csv',np.c_[edges-t0,dist,cum,np.degrees(cum),worldcum,roll,pitch,tilt,relative_deg],'offset_s,RTK_km,cum_body_x_rad,cum_body_y_rad,cum_body_z_rad,cum_body_x_deg,cum_body_y_deg,cum_body_z_deg,cum_KISS_initial_x_rad,cum_KISS_initial_y_rad,cum_KISS_initial_z_rad,roll_deg,pitch_deg,tilt_deg,relative_log_x_deg,relative_log_y_deg,relative_log_z_deg')
  if width==.5:
   for val,label in [(roll,'roll'),(pitch,'pitch'),(tilt,'geometric tilt')]:ax[0,col].plot(dist,val,label=label)
   for a in range(3):ax[1,col].plot(dist,relative_deg[:,a],label='xyz'[a]);ax[3,col].plot(dist,np.degrees(worldcum[:,a]),label='xyz'[a])
  for a in range(2):ax[2,col].plot(dist,np.degrees(cum[:,a]),label='xyz'[a]+' '+str(width)+'s')
  ax[4,col].plot(dist,np.degrees(cum[:,2]),label='z '+str(width)+'s')
  for a in range(3):
   rows=wr['segments60s'];xx=[r['start_offset_s']+30 for r in rows];bb=[r['regression'][a]['b'] for r in rows];ax2[a,col].plot(xx,bb,'o-',label='intercept '+str(width)+'s')
   if width==.5:ax2[a,col].plot(xx,[r[alg+'_bg_mean'][a] for r in rows],'x-',label=alg+' time-mean bg')
 # Boundary phase sensitivity preserves identical lo/hi, with shorter first/last blocks.
 pe=np.unique(np.r_[lo,np.arange(lo+width/2,hi,width),hi]);pr=rots_at(pe,kt,KR);pv=log(np.transpose(pr[:-1],(0,2,1))@pr[1:]);pi=np.diff(integral(it,gyro,pe),axis=0)
 wr['half_window_boundary_phase_sensitivity_net_deg']={alg:np.degrees((pi-np.diff(integral(bt[alg],bg[alg],pe),axis=0)-pv).sum(0)).tolist() for alg in bg}
 res['widths'][str(width)]=wr
for col,alg in enumerate(bg):
 ax[0,col].set_title(alg)
 for row,label in enumerate(['posterior angles [deg]','initial-aligned relative SO3 log [deg]','changing body component integral XY [deg]','KISS initial-frame transported sum [deg]','changing body component integral Z [deg]']):ax[row,col].set_ylabel(label);ax[row,col].grid();ax[row,col].legend()
 ax[-1,col].set_xlabel('RTK cumulative distance [km]')
 for a in range(3):ax2[a,col].set_ylabel('xyz'[a]+' intercept / bg [rad/s]');ax2[a,col].grid();ax2[a,col].legend()
 ax2[0,col].set_title(alg);ax2[-1,col].set_xlabel('fixed 60-second segment midpoint since first IMU [s]')
fig.tight_layout();fig.savefig(O/'full-distance.png',dpi=140);fig2.tight_layout();fig2.savefig(O/'intercepts-60s.png',dpi=140)
# Independent sign/unit/time-integral/scale tests and explicit noncommutation counterexample.
st=np.array([0.,.13,.7,1.1,2.]);bias=np.array([-.084,-.121,.006]);omega=np.array([.01,-.02,.03]);sv=np.tile(omega+bias,(len(st),1));qq=np.array([.04,.61,1.91]);assert np.max(abs(np.diff(integral(st,sv,qq),axis=0)-np.diff(qq)[:,None]*(omega+bias)))<1e-14
assert np.max(abs(log(exp(omega*.5))/.5-omega))<1e-12
synx=np.c_[np.sin(st),np.cos(st),st];syn=regress(synx,synx*np.array([1.02,.97,1.01])+bias);assert max(abs(r['b']-bias[i]) for i,r in enumerate(syn))<1e-12
noncomm=float(np.linalg.norm(log(exp(np.array([.3,0,0]))@exp(np.array([0,.3,0])))-np.array([.3,.3,0])));assert noncomm>.04
for p,h in sources.items():assert hashlib.sha256((ROOT/p).read_bytes()).hexdigest()==h
res['validation']={'sources_sha256_before_after_equal':sources,'finite_inputs':True,'strict_monotonic_time':True,'coverage_no_extrapolation':True,'synthetic_constant_bias_rotation_integral_sign_time_units_pass':True,'synthetic_regression_pass':True,'noncommuting_two_rotations_vector_sum_error_rad':noncomm,'IMU_rows':len(it),'FAST_bg_period_s_quantiles':np.percentile(np.diff(bt['fastlio2']),[0,50,100]).tolist(),'DLIO_bg_period_s_quantiles':np.percentile(np.diff(bt['dlio']),[0,50,100]).tolist()}
(O/'analysis.json').write_text(json.dumps(res,indent=2,allow_nan=False)+'\n')
rows=[]
for w,wr in res['widths'].items():
 for r in wr['segments60s']:
  for v in r['regression']:rows.append(dict(width_s=w,start_offset_s=r['start_offset_s'],covered_start_offset_s=r['covered_start_offset_s'],covered_end_offset_s=r['covered_end_offset_s'],**v,FAST_bg_mean=r['fastlio2_bg_mean']['xyz'.index(v['axis'])],DLIO_bg_mean=r['dlio_bg_mean']['xyz'.index(v['axis'])]))
with (O/'regression-60s.csv').open('w') as h:w=csv.DictWriter(h,rows[0].keys());w.writeheader();w.writerows(rows)
print(json.dumps({'coverage':res['coverage'],'nets':{w:{a:v['net_deg'] for a,v in wr['algorithms'].items()} for w,wr in res['widths'].items()}},indent=2))
