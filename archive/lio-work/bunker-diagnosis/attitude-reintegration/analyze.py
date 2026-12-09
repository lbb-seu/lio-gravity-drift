"""Offline, existing-data-only attitude replacement; never writes outside OUT."""
import pathlib,json,hashlib
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from mpl_toolkits.mplot3d import Axes3D
ROOT=pathlib.Path(__file__).resolve().parents[3]; OUT=pathlib.Path(__file__).resolve().parent
sources={}
def read(p,kind='txt'):
 p=pathlib.Path(p); sources[str(p)]=dict(sha256=hashlib.sha256(p.read_bytes()).hexdigest(),size=p.stat().st_size,mtime_ns=p.stat().st_mtime_ns)
 return np.load(p)['imu'] if kind=='npz' else np.loadtxt(p,delimiter=',' if kind=='csv' else None)
def unit(x):return x/np.linalg.norm(x,axis=-1,keepdims=True)
def mats(q):
 x,y,z,w=unit(q).T
 return np.stack([1-2*(y*y+z*z),2*(x*y-z*w),2*(x*z+y*w),2*(x*y+z*w),1-2*(x*x+z*z),2*(y*z-x*w),2*(x*z-y*w),2*(y*z+x*w),1-2*(x*x+y*y)],1).reshape(-1,3,3)
def euler(R):return np.c_[np.arctan2(R[:,2,1],R[:,2,2]),np.arcsin(np.clip(-R[:,2,0],-1,1)),np.arctan2(R[:,1,0],R[:,0,0])]
def quat(e):
 r,p,y=(e/2).T; cr,sr,cp,sp,cy,sy=np.cos(r),np.sin(r),np.cos(p),np.sin(p),np.cos(y),np.sin(y)
 return np.c_[sr*cp*cy-cr*sp*sy,cr*sp*cy+sr*cp*sy,cr*cp*sy-sr*sp*cy,cr*cp*cy+sr*sp*sy]
def tilt(f,yaw):return np.c_[np.arctan2(f[:,1],f[:,2]),np.arctan2(-f[:,0],np.hypot(f[:,1],f[:,2])),yaw]
def integral(t,x,q):
 # Exact integral of piecewise-linear measurements, with clipped boundaries only.
 c=np.vstack([np.zeros(x.shape[1]),np.cumsum((x[:-1]+x[1:])/2*np.diff(t)[:,None],axis=0)])
 j=np.clip(np.searchsorted(t,q,side='right')-1,0,len(t)-2);d=q-t[j]; slope=(x[j+1]-x[j])/np.diff(t)[j,None]
 return c[j]+x[j]*d[:,None]+slope*d[:,None]**2/2
def smooth(t,x,q,w):
 lo=np.maximum(q-w/2,t[0]);hi=np.minimum(q+w/2,t[-1]);assert np.all(hi>lo)
 return (integral(t,x,hi)-integral(t,x,lo))/(hi-lo)[:,None],hi-lo
def match(t,g):
 # Greedy nearest association sorted globally by distance, unique both sides, <= .05 s.
 j=np.clip(np.searchsorted(g,t),1,len(g)-1);c=[]
 for i in range(len(t)):
  for k in (j[i]-1,j[i]):
   if abs(t[i]-g[k])<=.05:c.append((abs(t[i]-g[k]),i,k))
 used=set();ug=set(); pairs=[]
 for d,i,k in sorted(c):
  if i not in used and k not in ug:used.add(i);ug.add(k);pairs.append((i,k))
 return np.asarray(sorted(pairs)).T
def align(p,g,full=False):
 x=p-p.mean(0);y=g-g.mean(0)
 if full:
  u,s,v=np.linalg.svd(x.T@y);D=np.eye(3);D[-1,-1]=np.linalg.det(v.T@u.T);r=v.T@D@u.T
 else:
  angle=np.arctan2(np.sum(x[:,0]*y[:,1]-x[:,1]*y[:,0]),np.sum(x[:,:2]*y[:,:2]));c,s=np.cos(angle),np.sin(angle);r=np.array([[c,-s,0],[s,c,0],[0,0,1]])
 return x@r.T+g.mean(0)
def metrics(p,g):
 a=align(p,g);err=a-g;z=err[:,2]
 return dict(z_rmse_m=float(np.sqrt(np.mean(z*z))),z_mean_m=float(z.mean()),z_max_abs_m=float(abs(z).max()),z_end_m=float(z[-1]),relative_endpoint_z_error_m=float((p[-1,2]-p[0,2])-(g[-1,2]-g[0,2])),z_start_m=float(z[0]),horizontal_rmse_m=float(np.sqrt(np.mean(np.sum(err[:,:2]**2,axis=1)))),se3_ate_m=float(np.sqrt(np.mean(np.sum((align(p,g,True)-g)**2,axis=1))))),a,z
imu=read(ROOT/'work/bunker-diagnosis/stage1-leveling/imu-raw.npz','npz');it=imu[:,0];acc=imu[:,2:5]
gt=read(ROOT/'results/bunker/ground_truth/20260720_151037-enu-positions.txt')
drv=read(ROOT/'work/bunker-diagnosis/stage1-leveling/rtk-derivatives.csv','csv');valid=drv[:,-1]>0;at=drv[valid,0];aa=drv[valid,5:8]
assert np.all(np.diff(it)>0) and np.isfinite(imu).all()
# Synthetic sign, arbitrary Euler inverse, yaw and pure-rotation checks.
se=np.array([[.1,.2,.4],[-.2,.3,-1.2]]);sr=mats(quat(se));sf=sr[:,2,:]*9.80665
assert np.max(abs(tilt(sf,se[:,2])-se))<1e-12
assert np.max(abs(mats(quat(tilt(sf,se[:,2])))[:,2,:]-unit(sf)))<1e-12
assert np.max(abs(np.einsum('nij,nj->ni',sr,np.zeros((2,3)))))==0 # pure rotation has zero translation
summary=[]; diagnostics=[]
for alg in ['dlio','fastlio2','bievr-lio']:
 tr=read(next(ROOT.glob('results/bunker/*-'+alg+'-20260720_151037/trajectory.tum')));t=tr[:,0];p=tr[:,1:4];q=unit(tr[:,4:8]);R=mats(q);eu=euler(R)
 assert np.all(np.diff(t)>0) and np.isfinite(tr).all()
 # Common interval for every variant including no-extrapolation RTK-assisted smoothing.
 keep=(t>=max(it[0],at[0]))&(t<=min(it[-1],at[-1]));t,p,q,R,eu=t[keep],p[keep],q[keep],R[keep],eu[keep]
 pairs=match(t,gt[:,0]);pi,gi=pairs;g=gt[gi,1:4];elapsed=t-it[0]
 delta=np.diff(p,axis=0);ds=np.einsum('nji,nj->ni',R[:-1],delta)
 identity=np.vstack([p[0],p[0]+np.cumsum(np.einsum('nij,nj->ni',R[:-1],ds),axis=0)])
 identity_error=float(abs(identity-p).max());assert identity_error<1e-7
 bas,bplot,bz=metrics(p[pi],g);allcurves={'baseline':(bplot,bz)};rows={}
 for name,w,mid,assist in [('A_meanacc_3s',3,False,False),('A_meanacc_5s',5,False,False),('A_meanacc_3s_midpoint',3,True,False),('B_RTK_assisted_originalR_singlepass_3s',3,False,True)]:
  query=(t[:-1]+t[1:])/2 if mid else t[:-1]
  qq=q[:-1].copy()
  if mid:
   qnext=q[1:].copy();qnext[np.sum(qq*qnext,axis=1)<0]*=-1;qq=unit(qq+qnext) # exact SLERP at fraction 1/2
  rr=mats(qq);ee=euler(rr);local=np.einsum('nji,nj->ni',rr,delta)
  f,width=smooth(it,acc,query,w)
  if assist:
   am,awidth=smooth(at,aa,query,w);f=f-np.einsum('nji,nj->ni',rr,am)
  en=tilt(f,ee[:,2]);qn=quat(en);assert np.isfinite(qn).all() and np.max(abs(np.linalg.norm(qn,axis=1)-1))<1e-12;rn=mats(qn);dp=np.einsum('nij,nj->ni',rn,local);pn=np.vstack([p[0],p[0]+np.cumsum(dp,axis=0)])
  normerr=float(abs(np.linalg.norm(dp,axis=1)-np.linalg.norm(delta,axis=1)).max());yawerr=float(abs(np.angle(np.exp(1j*(euler(rn)[:,2]-ee[:,2])))).max());assert normerr<1e-9 and yawerr<1e-12
  # final pose carries last interval attitude; it has no outgoing displacement.
  final=tilt(smooth(it,acc,t[-1:],w)[0],eu[-1:,2]);qout=np.vstack([qn,quat(final)])
  m,ap,z=metrics(pn[pi],g);m.update(path_m=float(np.linalg.norm(dp,axis=1).sum()),step_norm_max_error_m=normerr,yaw_max_error_rad=yawerr,window_coverage_min_s=float(width.min()),window_coverage_max_s=float(width.max()))
  rows[name]=m;allcurves[name]=(ap,z)
  np.savetxt(OUT/(alg+'-'+name+'.tum'),np.c_[t,pn,qout],fmt='%.12f',header='DERIVED offline diagnostic; original yaw (midpoint variant midpoint outgoing attitude); not estimator output')
  np.savetxt(OUT/(alg+'-'+name+'-attitude.csv'),np.c_[query-it[0],en*180/np.pi,np.linalg.norm(f,axis=1),width],delimiter=',',header='elapsed_s,roll_deg,pitch_deg,yaw_deg,smoothed_specific_force_norm_m_s2,window_actual_s')
  if name=='A_meanacc_3s':diagnostics.append((alg,query-it[0],en,ee,f))
 summary.append(dict(algorithm=alg,n_pose=len(t),n_matched=len(pi),interval_header_s=[float(t[0]),float(t[-1])],max_match_dt_s=float(abs(t[pi]-gt[gi,0]).max()),identity_max_error_m=identity_error,baseline_path_m=float(np.linalg.norm(delta,axis=1).sum()),baseline=bas,variants=rows))
 fig,axs=plt.subplots(2,2,figsize=(13,8)); axs[0,0].plot(gt[gi,0]-it[0],g[:,2],label='RTK Up')
 for name,(ap,z) in allcurves.items():
  axs[0,0].plot(t[pi]-it[0],ap[:,2],label=name,lw=.7);axs[0,1].plot(t[pi]-it[0],z,label=name,lw=.7)
 axs[1,0].plot(elapsed,eu[:,0]*180/np.pi,label='original roll');axs[1,0].plot(elapsed,eu[:,1]*180/np.pi,label='original pitch')
 d=diagnostics[-1];axs[1,0].plot(d[1],d[2][:,0]*180/np.pi,label='A3 roll');axs[1,0].plot(d[1],d[2][:,1]*180/np.pi,label='A3 pitch');axs[1,1].plot(d[1],np.linalg.norm(d[4],axis=1),label='3s meanacc norm')
 for ax in axs.flat:ax.grid();ax.legend(fontsize=6);ax.set_xlabel('elapsed header time [s]')
 axs[0,0].set_ylabel('Up [m] (fitted translation)');axs[0,1].set_ylabel('Up residual [m]');axs[1,0].set_ylabel('degrees');axs[1,1].set_ylabel('m/s²');fig.suptitle(alg+' offline attitude replacement');fig.tight_layout();fig.savefig(OUT/(alg+'-timeseries.png'),dpi=140);plt.close(fig)
 fig,za=plt.subplots(2,1,figsize=(11,7))
 za[0].plot(t[pi]-it[0],g[:,2],label='RTK Up',color='black')
 for name,(ap,z) in allcurves.items():
  if name=='baseline':continue
  za[0].plot(t[pi]-it[0],ap[:,2],label=name,lw=.8);za[1].plot(t[pi]-it[0],z,label=name,lw=.8)
 for ax in za:ax.grid();ax.legend(fontsize=7);ax.set_xlabel('elapsed header time [s]')
 za[0].set_ylabel('Up [m]');za[1].set_ylabel('Up residual [m]');fig.suptitle(alg+' corrected trajectories detail (baseline in companion figure)');fig.tight_layout(rect=[0,0,1,.96]);fig.savefig(OUT/(alg+'-corrected-detail.png'),dpi=150);plt.close(fig)
 fig=plt.figure(figsize=(16,5)); axes=[fig.add_subplot(131),fig.add_subplot(132),fig.add_subplot(133,projection='3d')]
 for name,ap in [('RTK',g)]+[(k,v[0]) for k,v in allcurves.items() if k in ['baseline','A_meanacc_3s','B_RTK_assisted_originalR_singlepass_3s']]:
  axes[0].plot(ap[:,0],ap[:,2],label=name,lw=.8);axes[1].plot(ap[:,1],ap[:,2],label=name,lw=.8);axes[2].plot(*ap.T,label=name,lw=.8)
 for ax,x in zip(axes[:2],['East','North']):ax.set_xlabel(x+' [m]');ax.set_ylabel('Up [m]');ax.set_aspect('equal',adjustable='box');ax.grid();ax.legend(fontsize=6)
 axes[2].set(xlabel='East [m]',ylabel='North [m]',zlabel='Up [m]'); lim=np.array([axes[2].get_xlim(),axes[2].get_ylim(),axes[2].get_zlim()]);center=lim.mean(1);span=np.ptp(lim,axis=1).max()/2
 axes[2].set_xlim(center[0]-span,center[0]+span);axes[2].set_ylim(center[1]-span,center[1]+span);axes[2].set_zlim(center[2]-span,center[2]+span);fig.suptitle(alg+' gravity-preserving yaw+translation; equal metre scales');fig.tight_layout();fig.savefig(OUT/(alg+'-geometry.png'),dpi=160);plt.close(fig)
for path,d in sources.items():assert hashlib.sha256(pathlib.Path(path).read_bytes()).hexdigest()==d['sha256']
(OUT/'summary.json').write_text(json.dumps(dict(sources=sources,source_hashes_unchanged=True,synthetic_checks_passed=True,runs=summary),indent=2,allow_nan=False)+'\n')
print(json.dumps(summary,indent=2))
