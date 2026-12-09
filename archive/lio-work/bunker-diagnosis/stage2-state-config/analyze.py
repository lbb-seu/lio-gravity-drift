import pathlib,json,hashlib
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
ROOT=pathlib.Path('/workspace');OUT=ROOT/'work/bunker-diagnosis/stage2-state-config';sources={}
def read(p,**kw):
 sources[str(p.relative_to(ROOT))]=hashlib.sha256(p.read_bytes()).hexdigest();return np.loadtxt(p,**kw)
def jsread(p):
 sources[str(p.relative_to(ROOT))]=hashlib.sha256(p.read_bytes()).hexdigest();return json.loads(p.read_text())
gt=read(ROOT/'results/bunker/ground_truth/20260720_151037-enu-positions.txt');gs=np.r_[0,np.cumsum(np.linalg.norm(np.diff(gt[:,1:4],axis=0),axis=1))];sc=np.array(jsread(ROOT/'results/bunker/20260720_151037-scan-times.json')['rows']);origin=sc[0,1]
result={'method':{'windows_s':[5,10],'min_speed_mps':2,'max_gap_s':.25,'clip_tolerance':5e-9,'event_threshold_bg_rate_radps2':.00002,'event_threshold_tilt_rate_degps':.05,'event_min_duration_s':5,'lag_sign':'positive means tilt event/rate follows bg','timestamp_origin_scan_header':origin},'algorithms':{}}
fig,axes=plt.subplots(5,3,figsize=(16,16),sharex='col')
for col,alg in enumerate(['dlio','fastlio2','bievr-lio']):
 run=next(ROOT.glob('results/bunker/*-'+alg+'-20260720_151037'));a=read(run/'trajectory.tum');t=a[:,0];q=a[:,4:8];q=q/np.linalg.norm(q,axis=1)[:,None];x,y,z,w=q.T
 roll=np.degrees(np.arctan2(2*(y*z+w*x),1-2*(x*x+y*y)));pitch=np.degrees(np.arcsin(np.clip(-2*(x*z-w*y),-1,1)));tilt=np.degrees(np.arccos(np.clip(1-2*(x*x+y*y),-1,1)));s=np.interp(t,gt[:,0],gs);zr=a[:,3]-np.interp(t,gt[:,0],gt[:,3]);b=read(ROOT/('work/bunker-diagnosis/motion-bias/'+alg+'-bias.csv'),delimiter=',');bt=b[:,0]+(t[0] if alg=='bievr-lio' else origin)
 timing={'rows_pose':len(a),'rows_state':len(b),'pose_minus_elapsed_origin_min_max_s':[float(np.min(t-b[:,0])),float(np.max(t-b[:,0]))],'state_absolute_time':'dashboard elapsed+first scan header (DLIO); dashboard elapsed+first TUM header (BIEVR); row-matched TUM scan end (FAST)'}
 if alg=='fastlio2':bt=t.copy()
 assert np.all(np.diff(bt)>0) and np.all(np.diff(t)>0)
 bs=np.interp(bt,gt[:,0],gs);ar=np.c_[np.interp(t,bt,b[:,4]),np.interp(t,bt,b[:,5]),np.interp(t,bt,b[:,6])];ba=np.c_[np.interp(t,bt,b[:,1]),np.interp(t,bt,b[:,2]),np.interp(t,bt,b[:,3])]
 for j in range(3):axes[0,col].plot(bs/1000,b[:,4+j],label='xyz'[j]);axes[1,col].plot(bs/1000,b[:,1+j],label='xyz'[j])
 for v,label in [(roll,'roll'),(pitch,'pitch'),(tilt,'acos Rzz')]:axes[2,col].plot(s/1000,v,label=label)
 rr={'timing':timing,'windows':{},'tilt_first_last_deg':[float(tilt[0]),float(tilt[-1])]}
 if alg=='fastlio2':
  pre=read(ROOT/'work/bunker-diagnosis/motion-bias/source-mat_pre.txt');g=pre[:,22:25];ga=np.degrees(np.arctan2(np.linalg.norm(g[:,:2],axis=1),-g[:,2]));axes[2,col].plot(s/1000,ga,label='g_pre vs -Z')
 def rate(v,width):return (np.interp(t+width/2,t,v)-np.interp(t-width/2,t,v))/width
 def segments(mask):
  ii=np.where(np.diff(np.r_[False,mask,False]))[0];return [(int(i),int(j)) for i,j in zip(ii[::2],ii[1::2])]
 for width in [5,10]:
  ds=rate(s,width)*width;speed=ds/width;gap=np.r_[0,np.cumsum(np.diff(t)>.25)];il=np.maximum(np.searchsorted(t,t-width/2)-1,0);ih=np.minimum(np.searchsorted(t,t+width/2),len(t)-1);valid=(t-width/2>=max(t[0],bt[0],gt[0,0]))&(t+width/2<=min(t[-1],bt[-1],gt[-1,0]))&(speed>2)&(gap[ih]==gap[il]);tr=rate(tilt,width);pr=rate(pitch,width);rolr=rate(roll,width);zrate=rate(zr,width)*width/np.maximum(ds,1e-9);br=np.stack([rate(ar[:,j],width) for j in range(3)],1);bn=np.linalg.norm(br,axis=1)
  cr=float(np.corrcoef(bn[valid],tr[valid])[0,1]);events={}
  for name,mask in [('bg',bn>2e-5),('tilt',abs(tr)>.05)]:events[name]=[[float(t[i]-origin),float(t[j-1]-origin)] for i,j in segments(mask&valid) if t[j-1]-t[i]>=5]
  peaks=[float(t[np.where(valid)[0][np.argmax(v[valid])]]-origin) for v in [bn,abs(tr)]]
  lags=[]
  for lag in np.arange(-30,30.1,1):
   bb=np.interp(t-lag,t,bn);mm=valid&(t-lag>=t[valid][0])&(t-lag<=t[valid][-1]);lags.append([float(lag),float(np.corrcoef(bb[mm],tr[mm])[0,1])])
  rr['windows'][str(width)]={'n':int(sum(valid)),'corr_bg_rate_norm_tilt_signed_rate':cr,'strongest_abs_lag_correlation':max(lags,key=lambda a:abs(a[1])),'peak_bg_then_abs_tilt_time_s':peaks,'peak_time_difference_s':peaks[1]-peaks[0],'events':events}
  axes[3,col].plot(s[valid]/1000,tr[valid],label=str(width)+'s');axes[4,col].plot(s[valid]/1000,zrate[valid],label=str(width)+'s')
  np.savetxt(OUT/(alg+'-'+str(width)+'s.csv'),np.c_[t,s,valid,tilt,roll,pitch,tr,rolr,pr,zrate,bn,ar,ba],delimiter=',',header='timestamp,rtk_distance_m,valid,tilt_deg,roll_deg,pitch_deg,tilt_rate_degps,roll_rate_degps,pitch_rate_degps,z_residual_rate_mpm,bg_rate_norm_radps2,bg_xyz_radps,ba_xyz_mps2')
  if alg=='dlio':
   clips=[]
   for axis in range(3):
    for sign in [-1,1]:
     mask=sign*b[:,1+axis]>=5-5e-9
     for i,j in segments(mask):
      lo,hi=bt[i],bt[j-1];st={'axis':'xyz'[axis],'sign':sign,'start_s':float(lo-origin),'end_s':float(hi-origin),'duration_s':float(hi-lo),'sustained_ge_1s':bool(hi-lo>=1),'phases':{}}
      for phase,l,h in [('before',lo-10,lo),('during',lo,hi+.0001),('after',hi,hi+10)]:
       mm=valid&(t>=l)&(t<h);st['phases'][phase]={'n':int(sum(mm)),**({k:float(np.median(v[mm])) for k,v in [('tilt_rate_degps',tr),('roll_rate_degps',rolr),('pitch_rate_degps',pr),('z_rate_mpm',zrate)]} if any(mm) else {})}
      clips.append(st)
   rr['windows'][str(width)]['all_axis_clip_runs']=clips
 result['algorithms'][alg]=rr
 for row,label in enumerate(['bg [rad/s]','ba [m/s²]','attitude / gravity [deg]','tilt growth [deg/s]','Z residual growth [m/m]']):axes[row,col].set_title(alg+' '+label);axes[row,col].grid();axes[row,col].legend(fontsize=7);axes[row,col].set_xlabel('RTK distance [km]')
 assert np.isfinite(a).all() and np.isfinite(b).all()
fig.tight_layout();fig.savefig(OUT/'state-distance.png',dpi=120);plt.close(fig)
result['sources_sha256']=sources
(OUT/'analysis.json').write_text(json.dumps(result,indent=2));assert all(hashlib.sha256((ROOT/p).read_bytes()).hexdigest()==v for p,v in sources.items())
