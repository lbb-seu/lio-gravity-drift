#!/usr/bin/env python3
"""Read-only baseline comparison; all generated artifacts stay in control results."""
import sys,json,re,hashlib
from pathlib import Path
import numpy as np
import matplotlib;matplotlib.use('Agg')
import matplotlib.pyplot as plt
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'bunker'))
from rtk_math import associate,align_se3,align_yaw
root=Path('/workspace');base=root/'results/dlio-abias-control'
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
def dashboard(source,dest):
 text=(source/'dlio.log').read_text(errors='replace');rows=[]
 for chunk in text.split('Elapsed Time: ')[1:]:
  def numbers(pattern):
   m=re.search(pattern,chunk)
   return [float(x) for x in m.groups()] if m else None
  num=r'([-+\d.eE]+)'
  ba=numbers(r'Accel Bias\s+\[xyz\] :: '+num+' '+num+' '+num);bg=numbers(r'Gyro Bias\s+\[xyz\] :: '+num+' '+num+' '+num);comp=numbers(r'Computation Time ::\s*'+num)
  if ba and bg:rows.append([float(chunk.split()[0]),*ba,*bg,comp[0] if comp else 0])
 d=np.asarray(rows).reshape(-1,8);np.savetxt(dest/'bias-dashboard.csv',d,delimiter=',',header='elapsed_rounded_s,ba_x,ba_y,ba_z,bg_x,bg_y,bg_z,compute_ms')
 bound=.3 if source.parent==base else 5.;clip=np.abs(d[:,1:4])>=bound-1e-7
 result={'samples':len(d),'source_log_sha256':sha(source/'dlio.log'),'bound_m_s2':bound,'boundary_occupancy_fraction_xyz':clip.mean(axis=0).tolist() if len(d) else [],'first_last_elapsed_s':d[[0,-1],0].tolist() if len(d) else [],'maximum_abs_ba_xyz':np.max(abs(d[:,1:4]),axis=0).tolist() if len(d) else [],'last_ba_xyz':d[-1,1:4].tolist() if len(d) else [],'last_bg_xyz':d[-1,4:7].tolist() if len(d) else [],'interpretation':'Asynchronous rounded native dashboard samples; boundary occupancy is not exact per-update clipping frequency. No pre-update states, clipping attempts, covariance, final residual or causal decomposition available.'}
 # Runs of consecutive observed boundary samples, using native rounded elapsed times.
 result['boundary_intervals_s_xyz']=[]
 for j in range(3):
  z=np.r_[False,clip[:,j],False].astype(int);starts=np.flatnonzero(np.diff(z)==1);ends=np.flatnonzero(np.diff(z)==-1)-1
  result['boundary_intervals_s_xyz'].append([[float(d[a,0]),float(d[b,0]),int(b-a+1)] for a,b in zip(starts,ends)])
 (dest/'bias-summary.json').write_text(json.dumps(result,indent=2));return result

def evaluate(source,dest):
 dest.mkdir(exist_ok=True);m=json.loads((source/'manifest.json').read_text());stem=Path(m['bag']).stem;tum=np.loadtxt(source/'trajectory.tum',ndmin=2);gtpath=root/'results/bunker/ground_truth'/(stem+'-enu-positions.txt');gt=np.loadtxt(gtpath);pairs=np.asarray(associate(tum[:,0],gt[:,0]));ie=pairs[:,0].astype(int);ig=pairs[:,1].astype(int);x=tum[ie,1:4];y=gt[ig,1:4];r,t=align_se3(x,y);s=x@r.T+t;yr,yt=align_yaw(x,y);ya=x@yr.T+yt;err=ya-y
 q=tum[-1,4:];q=q/np.linalg.norm(q);qx,qy,qz,qw=q;zz=1-2*(qx*qx+qy*qy);pitch=np.degrees(np.arcsin(np.clip(2*(qw*qy-qz*qx),-1,1)))
 metrics={'run_dir':str(source),'matches':len(ie),'poses':len(tum),'match_fraction':len(ie)/len(tum),'max_match_dt_s':float(pairs[:,2].max()),'se3_ate_rmse_m':float(np.sqrt(np.mean(np.sum((s-y)**2,axis=1)))),'yaw_horizontal_rmse_m':float(np.sqrt(np.mean(np.sum(err[:,:2]**2,axis=1)))),'yaw_vertical_rmse_m':float(np.sqrt(np.mean(err[:,2]**2))),'end_tilt_deg':float(np.degrees(np.arccos(np.clip(zz,-1,1)))),'end_pitch_deg':float(pitch),'raw_relative_z_m':float(tum[-1,3]-tum[0,3]),'gravity_m_s2':9.80665,'gravity_policy':'fixed scalar; no estimated gravity vector angle','protocol':'existing unique closest <=.05s, no scale/interpolation/time-shift; independent full SE3 and yaw+XYZ translation, no roll/pitch yaw fit; RTK antenna lever arm uncorrected','gt_sha256':sha(gtpath),'trajectory_sha256':sha(source/'trajectory.tum'),'limitations':['Unknown hardware metadata and factory extrinsics; identity is user assumption','RTK position GT only; no attitude GT or lever arm compensation','Initial 0.06 acceleration bias does not determine true dynamic bias or bound sufficiency','One deterministic control is not a causal proof or repeated statistical estimate']}
 (dest/'rtk-metrics.json').write_text(json.dumps(metrics,indent=2));np.savetxt(dest/'rtk-associations.txt',pairs,header='estimate_index gt_index abs_dt_seconds');np.savetxt(dest/'rtk-aligned-positions.txt',np.column_stack([tum[ie,0],y,s,ya]),header='estimate_stamp gt_ENU se3_ENU yaw_ENU')
 metrics['dashboard']=dashboard(source,dest);return metrics,(tum[ie,0],y,s,ya)

if __name__=='__main__':
 rows=[]
 for entry in json.loads((base/'batch-status.json').read_text())['completed']:
  out=base/Path(entry['run_dir']).name;stem=entry['bag'];baseline=next(p for p in (root/'results/bunker').glob('*-dlio-'+stem) if p.is_dir());old,op=evaluate(baseline,base/('baseline-analysis-'+stem));new,np_=evaluate(out,out)
  keys=['se3_ate_rmse_m','yaw_horizontal_rmse_m','yaw_vertical_rmse_m'];new['baseline_metrics']={k:old[k] for k in keys+['end_tilt_deg','end_pitch_deg','raw_relative_z_m','matches','poses','match_fraction']};new['ratios_to_baseline']={k:new[k]/old[k] for k in keys}
  new['success']=bool(new['yaw_vertical_rmse_m']<=.5*old['yaw_vertical_rmse_m'] and new['end_tilt_deg']<=5) if stem=='20260720_151037' else all(new[k]<=1.05*old[k] for k in keys)
  new['bag']=stem;rows.append(new)
  for mode,col in [('se3',2),('yaw',3)]:
   fig,ax=plt.subplots(3,1,figsize=(12,10),sharex=True);series=[('RTK',np_[0],np_[1]),('baseline abias5',op[0],op[col]),('control abias0.3',np_[0],np_[col])];allxyz=np.concatenate([v for _,_,v in series]);span=float(np.ptp(allxyz,axis=0).max())*1.06
   for j in range(3):
    mid=float((allxyz[:,j].max()+allxyz[:,j].min())/2)
    for label,st,v in series:ax[j].plot(st-np_[0][0],v[:,j],label=label,lw=.9)
    ax[j].set_ylim(mid-span/2,mid+span/2);ax[j].set_ylabel(['East / m','North / m','Up / m'][j]);ax[j].grid();ax[j].legend()
   ax[-1].set_xlabel('elapsed / s');fig.suptitle(stem+' '+mode+'; equal meter scale on XYZ');fig.tight_layout();fig.savefig(base/(stem+'-'+mode+'-XYZ.png'));plt.close(fig)
 (base/'SUMMARY.json').write_text(json.dumps({'runs':rows,'all_accuracy_criteria_pass':all(r['success'] for r in rows),'interpretation':'Improvement supports sensitivity to this scalar; not automatic proof of root cause.'},indent=2))
 lines=['# DLIO abias0.3 fixed control results','','|bag|SE3 m|yaw H m|yaw V m|end tilt deg|raw relative Z m|criterion|','|---|---:|---:|---:|---:|---:|---|']
 for r in rows:lines.append('|'+r['bag']+'|'+ '|'.join(f"{r[k]:.4f}" for k in ['se3_ate_rmse_m','yaw_horizontal_rmse_m','yaw_vertical_rmse_m','end_tilt_deg','raw_relative_z_m'])+'|'+str(r['success'])+'|')
 lines+=['','Native dashboard bias occupancy is sampled, not exact clipping count. Gravity remains fixed 9.80665; no estimated gravity-angle metric. Independent SE3/yaw fits and identical-meter XYZ plots preserve visibility of height error. All original inputs/source/results remain protected. No hardware metadata, true dynamic bias, attitude GT or antenna lever arm was verified. A reduction cannot prove the proposed root cause.']
 (base/'SUMMARY.md').write_text('\n'.join(lines)+'\n')
