"""Frozen 90-window cached diagnostic; no bag, estimator, or parameter writes."""
import os
os.environ['OPENBLAS_NUM_THREADS']='1'
import pathlib,json,hashlib,csv,ast
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
ROOT=pathlib.Path('/workspace');O=ROOT/'work/bunker-diagnosis/residual-regression90';src={}
def read(p,typ='txt'):
 p=ROOT/p;src[str(p.relative_to(ROOT))]=hashlib.sha256(p.read_bytes()).hexdigest()
 if typ=='json':return json.loads(p.read_text())
 if typ=='npz':return np.load(p)['imu']
 return np.loadtxt(p,delimiter=',' if typ=='csv' else None)
# Reuse only pure geometry/integral functions, never execute the source script.
p=ROOT/'work/bunker-diagnosis/stage3-residual-integral/analyze.py';src[str(p.relative_to(ROOT))]=hashlib.sha256(p.read_bytes()).hexdigest();tree=ast.parse(p.read_text());exec(compile(ast.Module(body=[n for n in tree.body if isinstance(n,ast.FunctionDef) and n.name in ['mats','log','exp','rots_at','integral']],type_ignores=[]),str(p),'exec'))
imu=read('work/bunker-diagnosis/stage1-leveling/imu-raw.npz','npz');it=imu[:,0];t0=it[0];g=imu[:,5:8]
k=read('results/kiss-icp/20261111T125919-20260720_151037/trajectory.tum');kt=k[:,0];KR=mats(k[:,4:8]);f=read('work/bunker-diagnosis/motion-bias/source-mat_pre.txt');d=read('work/bunker-diagnosis/motion-bias/dlio-bias.csv','csv');ft=read(str(next(ROOT.glob('results/bunker/*-fastlio2-20260720_151037/trajectory.tum')).relative_to(ROOT)))[:,0]
bt={'fastlio2':ft,'dlio':1784535039.0004845+d[:,0]};bg={'fastlio2':f[:,16:19],'dlio':d[:,4:7]}
diag=read('work/bunker-diagnosis/ground-vibration/diagnostics.json','json');wins=diag['bags'][-1]['windows'];assert len(wins)==90
rt=read('work/bunker-diagnosis/stage1-leveling/rtk-derivatives.csv','csv');rt=rt[rt[:,-1]>0];at=rt[:,0];av=np.tile(rt[:,9,None],(1,3))
for t in [it,kt,at,*bt.values()]:assert np.all(np.diff(t)>0)
for v in [imu,k,f,d,rt]:assert np.isfinite(v).all()
lo=max(it[0],kt[0],at[0],bt['fastlio2'][0],bt['dlio'][0]+.15);hi=min(it[-1],kt[-1],at[-1],*(t[-1] for t in bt.values()))
rows=[]
for width in [.5,1.]:
 for w in wins:
  off=w['offset_s'];a=max(t0+off,lo);b=min(t0+off+10,hi);edges=np.unique(np.r_[np.arange(a,b,width),b]);dt=np.diff(edges);rr=rots_at(edges,kt,KR);ref=np.sum(log(np.transpose(rr[:-1],(0,2,1))@rr[1:]),axis=0)/(b-a);raw=np.diff(integral(it,g,np.array([a,b])),axis=0)[0]/(b-a)
  hf2=w['acc_highpass_vector_rms']**2
  if b-a<9.999999:
   mask=(it>=a)&(it<b);tt=it[mask];aa=imu[mask,2:5];fs=1/np.median(np.diff(tt));grid=np.arange(tt[0],tt[-1],1/fs);aa=np.array([np.interp(grid,tt,aa[:,j])for j in range(3)]).T;freq=np.fft.rfftfreq(len(grid),1/fs);ha=np.fft.irfft(np.fft.rfft(aa,axis=0)*(freq>=10)[:,None],n=len(grid),axis=0);hf2=float(np.mean(np.sum(ha*ha,axis=1)))
  for alg in bg:
   bias=np.diff(integral(bt[alg],bg[alg],np.array([a,b])),axis=0)[0]/(b-a)
   rows.append(dict(algorithm=alg,width_s=width,offset_s=off,start_header=a,end_header=b,duration_s=b-a,full_10s=bool(abs(b-a-10)<1e-6),label=w['motion_label'],speed_mps=w['median_rtk_speed_mps'],hf_acc2=hf2,hf_acc2_original90=w['acc_highpass_vector_rms']**2,along_acc=np.diff(integral(at,av,np.array([a,b])),axis=0)[0,0]/(b-a),raw_y=raw[1],bg_y=bias[1],kiss_y=ref[1],residual_y=raw[1]-bias[1]-ref[1],yaw_kiss=ref[2],yaw_raw_init=raw[2]-np.mean(g[it<t0+3,2])))
with (O/'windows.csv').open('w') as h:
 wr=csv.DictWriter(h,rows[0]);wr.writeheader();wr.writerows(rows)
# Fixed models: constant, each predictor, all. No selection by result. Train first half by chronology.
rng=np.random.default_rng(20261112)
def fit(X,y):
 mu=X.mean(0);sd=X.std(0);z=(X-mu)/np.where(sd>0,sd,1);A=np.c_[np.ones(len(y)),z];c=np.linalg.lstsq(A,y,rcond=None)[0];coef=c[1:]/np.where(sd>0,sd,1);inter=c[0]-mu@coef;err=y-A@c;ss=np.sum((y-y.mean())**2);r2=1-np.sum(err**2)/ss
 return dict(intercept_radps=float(inter),coef_original=coef.tolist(),coef_per_predictor_sd=c[1:].tolist(),R2=float(r2),adjusted_R2=float(1-(1-r2)*(len(y)-1)/(len(y)-X.shape[1]-1)),rmse_radps=float(np.sqrt(np.mean(err**2))),standardized_condition=float(np.linalg.cond(A)),rank=int(np.linalg.matrix_rank(A)))
results=[]
for alg in bg:
 for width in [.5,1.]:
  for partial in [False,True]:
   rr=[r for r in rows if r['algorithm']==alg and r['width_s']==width and (partial or r['full_10s'])];y=np.array([r['residual_y'] for r in rr]);time=np.array([r['offset_s'] for r in rr])
   for yaw in ['yaw_kiss','yaw_raw_init']:
    names=[yaw,'hf_acc2','along_acc'];X=np.array([[r[n] for n in names]for r in rr]);corr=np.corrcoef(X.T);vif=[]
    for j in range(3):
     other=np.delete(X,j,1);aux=fit(other,X[:,j]);vif.append(float(1/max(1-aux['R2'],1e-15)))
    for inds in [[],[0],[1],[2],[0,1,2]]:
     xx=X[:,inds];m=fit(xx,y);mask=time<450;train=fit(xx[mask],y[mask]);pred=train['intercept_radps']+xx[~mask]@np.array(train['coef_original']);base=y[mask].mean();m.update(algorithm=alg,width_s=width,include_partial=partial,N=len(y),features=[names[i] for i in inds],predictor_correlation=corr.tolist(),VIF=vif,identifiability='collinearity warning' if max(vif)>5 else 'no severe linear collinearity by VIF>5 rule',holdout_N=int((~mask).sum()),holdout_rmse_radps=float(np.sqrt(np.mean((pred-y[~mask])**2))),holdout_constant_train_rmse_radps=float(np.sqrt(np.mean((base-y[~mask])**2))))
     # Moving blocks of three adjacent windows (30s), exploratory 500-replicate intervals.
     boots=[]
     for rep in range(500):
      starts=rng.integers(0,len(y)-2,size=int(np.ceil(len(y)/3)));ix=np.concatenate([np.arange(s,s+3)for s in starts])[:len(y)];ff=fit(xx[ix],y[ix]);boots.append([ff['intercept_radps'],*ff['coef_original']])
     m['exploratory_block30s_bootstrap_percentile95']=np.percentile(boots,[2.5,97.5],axis=0).tolist();results.append(m)
# Independent synthetic recovery, exact time integration, geometry sanity and immutable input hashes.
x=rng.normal(size=(90,3));c=np.array([.02,-.003,.004]);test=fit(x,.001+x@c);assert np.max(abs(np.array(test['coef_original'])-c))<1e-12 and abs(test['intercept_radps']-.001)<1e-12
assert np.max(abs(log(exp(np.array([.01,-.02,.03])))-np.array([.01,-.02,.03])))<1e-12
for p,h in src.items():assert hashlib.sha256((ROOT/p).read_bytes()).hexdigest()==h
stats={}
for alg in bg:
 rr=[r for r in rows if r['algorithm']==alg and r['width_s']==.5];mov=np.array([r['residual_y']for r in rr if r['label']=='moving']);stats[alg]=dict(low=[r for r in rr if r['label']=='low'],moving_residual_quantiles=np.percentile(mov,[0,25,50,75,100]).tolist(),moving_abs_residual_quantiles=np.percentile(abs(mov),[25,50,75]).tolist(),first_half_residual_median=float(np.median([r['residual_y']for r in rr if r['offset_s']<450])),second_half_residual_median=float(np.median([r['residual_y']for r in rr if r['offset_s']>=450])))
out=dict(protocol=dict(windows=90,full_covered=89,partial_offset0=True,shared_start_offset_s=lo-t0,shared_end_offset_s=hi-t0,excluded_full_coverage_offsets=[0],yaw_primary='KISS small-interval body Z reference',yaw_sensitivity='raw gyro Z minus first3s mean',a_long='cached +/-1s quadratic RTK ENU horizontal v dot a / |v|, valid fits only; low speed direction unstable',bootstrap='500 moving blocks length3, exploratory percentile not causal confidence',holdout='offset<450 train, >=450 test; all coefficients estimated on train only'),speed_predictor_correlation=dict(names=['speed_mps','yaw_kiss','hf_acc2','along_acc'],matrix=np.corrcoef(np.array([[r[n] for n in ['speed_mps','yaw_kiss','hf_acc2','along_acc']]for r in rows if r['algorithm']=='fastlio2' and r['width_s']==.5 and r['full_10s']]).T).tolist()),statistics=stats,models=results,validation=dict(synthetic_coefficient_recovery=True,geometry_sign=True,finite_inputs=True,time_monotonic=True,source_hashes_before_after_equal=src))
(O/'analysis.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')
fig,ax=plt.subplots(2,2,figsize=(12,7))
for col,alg in enumerate(bg):
 for width in [.5,1.]:
  rr=[r for r in rows if r['algorithm']==alg and r['width_s']==width];ax[0,col].plot([r['offset_s']for r in rr],[r['residual_y']for r in rr],label=str(width)+'s reference')
 rr=[r for r in rows if r['algorithm']==alg and r['width_s']==.5];ax[1,col].scatter([r['hf_acc2']for r in rr],[r['residual_y']for r in rr],c=[r['offset_s']for r in rr]);low=[r for r in rr if r['label']=='low'];ax[1,col].scatter([r['hf_acc2']for r in low],[r['residual_y']for r in low],marker='x',c='red',s=80);ax[0,col].set_title(alg);ax[0,col].legend();ax[0,col].set_xlabel('offset s');ax[1,col].set_xlabel('HF acceleration vector RMS squared m²/s⁴')
 for a in ax[:,col]:a.set_ylabel('Y residual rad/s');a.grid();a.axhline(0,c='gray')
fig.tight_layout();fig.savefig(O/'regression.png',dpi=140)
print(json.dumps({'statistics':stats,'primary_models':[m for m in results if m['width_s']==.5 and not m['include_partial'] and (not m['features'] or len(m['features'])==3) and ('yaw_raw_init' not in m['features'])]},indent=2))
