import os
os.environ.update(OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',MKL_NUM_THREADS='1')
from pathlib import Path
import numpy as np,json,csv,hashlib
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
ROOT=Path('/workspace');OUT=ROOT/'work/bunker-diagnosis/fast-a-bias-gravity';hashes={}
def source(p):
 p=ROOT/p;hashes[str(p)]=hashlib.sha256(p.read_bytes()).hexdigest();return p
def load(p,**kw):return np.loadtxt(source(p),**kw)
def unit(v):return v/np.linalg.norm(v,axis=-1,keepdims=True)
def angle(a,b):return np.degrees(np.arccos(np.clip(np.sum(unit(a)*unit(b),axis=-1),-1,1)))
def mats(q):
 q=unit(q);x,y,z,w=q.T
 return np.array([[1-2*(y*y+z*z),2*(x*y-z*w),2*(x*z+y*w)],[2*(x*y+z*w),1-2*(x*x+z*z),2*(y*z-x*w)],[2*(x*z-y*w),2*(y*z+x*w),1-2*(x*x+y*y)]]).transpose(2,0,1)
def near(t,v):
 j=np.clip(np.searchsorted(t,v),1,len(t)-1);return np.where(abs(t[j-1]-v)<abs(t[j]-v),j-1,j)
def meanint(t,v,a,b):
 assert t[0]<=a<b<=t[-1]
 ts=np.r_[a,t[(t>a)&(t<b)],b];return float(np.trapz(np.interp(ts,t,v),ts)/(b-a))
def writecsv(name,rows):
 with (OUT/name).open('w') as f:
  w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
run='results/fastlio2-covariance/20261112T043121+0800-corrected-A-fastlio2-20260720_151037/'
validation=json.loads(source('results/fastlio2-covariance/FINAL-VALIDATION.json').read_text());vr=[v for v in validation['runs'] if v['run']==Path(run).name][0];assert not vr['invalid_intervention'] and vr['effective_numeric_verified']
schema=json.loads(source('algorithms/fastlio2-covariance/config/log-schema.json').read_text());cols=schema['columns'];d=load(run+'states.csv',delimiter=',');assert d.shape[1]==len(cols)==110 and np.isfinite(d).all();c={k:d[:,i] for i,k in enumerate(cols)}
eff=load(run+'states.csv.effective.csv',delimiter=',');assert np.allclose(eff,[1e-6,1e-4]+[1e-6]*3+[1e-4]*3,atol=1e-15,rtol=0)
im=np.load(source('work/bunker-diagnosis/stage1-leveling/imu-raw.npz'))['imu'];it=im[:,0];acc=im[:,2:5];t0=it[0];assert len(im)==90450
bt=load(str(list(ROOT.glob('results/bunker/*-fastlio2-20260720_151037/trajectory.tum'))[0].relative_to(ROOT)))[:,0];bp=load('work/bunker-diagnosis/motion-bias/source-mat_pre.txt');sc=np.asarray(json.loads(source('results/bunker/20260720_151037-scan-times.json').read_text())['rows']);ix=near(sc[:,2],bt);assert max(abs(sc[ix,2]-bt))<1e-6 and len(bt)==len(bp);orig=sc[ix,1]-bp[:,0];assert np.ptp(orig)<.003
rt=load('work/bunker-diagnosis/stage1-leveling/rtk-derivatives.csv',delimiter=',');dist=lambda t:float(np.interp(t,rt[:,0],rt[:,1]))/1000
reg=list(csv.DictReader(source('work/bunker-diagnosis/stage3-residual-integral/regression-60s.csv').open()));rows=[]
for r in reg:
 if r['axis']!='y':continue
 a=t0+float(r['covered_start_offset_s']);b=t0+float(r['covered_end_offset_s']);B=meanint(bt,bp[:,17],a,b);A=meanint(c['scan_end'],c['pre_bg_y'],a,b);inter=float(r['b']);rows.append(dict(width_s=float(r['width_s']),start_offset_s=float(r['start_offset_s']),covered_start=a,covered_end=b,distance_km=dist((a+b)/2),N=int(r['N']),KISS_b=inter,B_bg_y=B,A_bg_y=A,B_minus_b=B-inter,A_minus_b=A-inter,A_closer=abs(A-inter)<abs(B-inter)))
writecsv('bias-60s.csv',rows);summary={}
for width in [.5,1.]:
 rr=[r for r in rows if r['width_s']==width];summary[str(width)]={}
 for label in ['B','A']:
  e=np.array([r[label+'_minus_b'] for r in rr]);summary[str(width)][label]=dict(MAE=float(abs(e).mean()),RMS=float(np.sqrt((e*e).mean())),mean_signed=float(e.mean()))
 summary[str(width)]['A_closer_windows']=sum(r['A_closer'] for r in rr);summary[str(width)]['windows']=len(rr)
fig,axs=plt.subplots(2,1,figsize=(10,7))
for ax,width in zip(axs,[.5,1.]):
 rr=[r for r in rows if r['width_s']==width]
 for k in ['KISS_b','B_bg_y','A_bg_y']:ax.plot([r['distance_km'] for r in rr],[r[k] for r in rr],'.-',label=k)
 ax.set(xlabel='RTK distance km',ylabel='rad/s',title=f'{width}s reference bins; fixed 60s regression segments');ax.legend();ax.grid()
fig.tight_layout();fig.savefig(OUT/'bias-60s.png',dpi=140);plt.close(fig)
sel=json.loads(source('work/bunker-diagnosis/stage1-leveling/selection.json').read_text());fixed=[v['start_offset_s'] for v in sel['candidates'] if v['accepted']];assert fixed==[125.,240.,495.,815.]
at=c['scan_end'];assert np.all(np.diff(at)>0)
gg={};ba={};state={}
for phase in ['pre','post']:
 q=np.column_stack([c[phase+'_q'+k] for k in 'xyzw']);assert max(abs(np.linalg.norm(q,axis=1)-1))<1e-9
 R=mats(q);g=np.column_stack([c[phase+'_g_'+k] for k in 'xyz']);ba[phase]=np.column_stack([c[phase+'_ba_'+k] for k in 'xyz']);gg[phase]=np.einsum('nji,nj->ni',R,unit(g));state[phase]=dict(quaternion_xyzw_first=q[0].tolist(),quaternion_xyzw_last=q[-1].tolist(),attitude_change_first_last_deg=float(np.degrees(2*np.arccos(np.clip(abs(q[0]@q[-1]),-1,1)))),g_angle_start=float(angle(g[0],[0,0,-1])),g_angle_end=float(angle(g[-1],[0,0,-1])),gravity_norm_range=[float(np.linalg.norm(g,axis=1).min()),float(np.linalg.norm(g,axis=1).max())])
out=[]
for start in range(0,900,5):
 mask=(it>=t0+start)&(it<t0+start+5);ts=it[mask];aa=acc[mask];j=near(at,ts);dt=abs(at[j]-ts);ok=(ts>=at[0])&(ts<=at[-1])&(dt<=.09)
 if not ok.any():continue
 aa=aa[ok];j=j[ok];raw=unit(-aa.mean(0));row=dict(start_offset_s=start,distance_km=dist(t0+start+2.5),strict_low_dynamic=start in fixed,imu_n=len(aa),nearest_max_s=float(dt[ok].max()),nearest_median_s=float(np.median(dt[ok])))
 for k,x in zip('xyz',raw):row['raw_'+k]=float(x)
 for phase in ['pre','post']:
  bm=ba[phase][j].mean(0);cor=unit(-(aa.mean(0)-bm));pred=unit(gg[phase][j].mean(0));row[phase+'_raw_angle_deg']=float(angle(raw,pred));row[phase+'_corrected_angle_deg']=float(angle(cor,pred));row[phase+'_pred_dispersion_p95_deg']=float(np.percentile(angle(gg[phase][j],pred),95));row[phase+'_corrected_sample_dispersion_p95_deg']=float(np.percentile(angle(unit(-(aa-ba[phase][j])),cor),95))
  for prefix,v in [('ba',bm),('pred',pred),('corrected',cor)]:
   for k,x in zip('xyz',v):row[phase+'_'+prefix+'_'+k]=float(x)
 out.append(row)
old=list(csv.DictReader(source('work/bunker-diagnosis/stage1-leveling/windows.csv').open()))
writecsv('gravity-5s.csv',out)
comparison=[]
for r in out:
 if not r['strict_low_dynamic']:continue
 br=[v for v in old if float(v['start_offset_s'])==r['start_offset_s']][0]
 comparison.append(dict(start_offset_s=r['start_offset_s'],B_raw_approx_deg=float(br['FAST_posteriorR_preG_approx_angle_deg']),B_corrected_approx_deg=float(br['FAST_posteriorR_preG_approx_biascorrected_angle_deg']),A_pre_raw_deg=r['pre_raw_angle_deg'],A_pre_corrected_deg=r['pre_corrected_angle_deg'],A_post_raw_deg=r['post_raw_angle_deg'],A_post_corrected_deg=r['post_corrected_angle_deg']))
writecsv('gravity-strict-comparison.csv',comparison)
fig,ax=plt.subplots(figsize=(10,4))
for phase in ['pre','post']:
 for typ in ['raw','corrected']:ax.plot([r['distance_km'] for r in out],[r[phase+'_'+typ+'_angle_deg'] for r in out],label=phase+' '+typ,lw=.8)
strict=[r for r in out if r['strict_low_dynamic']];ax.scatter([r['distance_km'] for r in strict],[r['pre_corrected_angle_deg'] for r in strict],color='black',s=40,label='fixed strict windows');ax.set(xlabel='RTK distance km',ylabel='angle deg',title='Other windows include dynamic specific force: diagnostic only');ax.grid();ax.legend();fig.tight_layout();fig.savefig(OUT/'gravity-5s.png',dpi=140)
# Synthetic arbitrary rotation and bias: f=-R^Tg+ba must recover down direction.
Q=mats(np.array([[.1,.2,.3,.9]]))[0];g=np.array([0,0,-9.80665]);b=np.array([.2,-.3,.1]);f=-Q.T@g+b;assert angle(unit(-(f-b)),unit(Q.T@g))<1e-5
assert abs(meanint(np.array([0.,.4,1.]),np.array([.3,.3,.3]),.1,.9)-.3)<1e-12
for rr in [rows,out]:
 for r in rr:
  assert all(np.isfinite(v) for v in r.values())
assert all(hashlib.sha256(Path(p).read_bytes()).hexdigest()==h for p,h in hashes.items())
result=dict(valid_run=Path(run).name,effective_cpp=eff.tolist(),bias_summary=summary,fixed_windows=strict,state=state,B_scan_end_max_error_s=float(max(abs(sc[ix,2]-bt))),B_elapsed_origin_range= [float(orig.min()),float(orig.max())],hashes_unchanged=True,source_sha256=hashes)
(OUT/'analysis.json').write_text(json.dumps(result,indent=2));print(json.dumps(dict(bias_summary=summary,strict=[{k:r[k] for k in ['start_offset_s','pre_raw_angle_deg','pre_corrected_angle_deg','post_raw_angle_deg','post_corrected_angle_deg']} for r in strict],state=state),indent=2))
