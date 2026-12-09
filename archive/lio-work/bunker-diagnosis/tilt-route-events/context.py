"""Fixed-window independent-case matching context and six indexed raw camera samples."""
from pathlib import Path
import json,hashlib
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import rosbag,rospy
R=Path('/workspace');O=R/'work/bunker-diagnosis/tilt-route-events';W=json.loads((O/'selected-windows.json').read_text());src={}
def digest(p):src[str(p.relative_to(R))]=hashlib.sha256(p.read_bytes()).hexdigest()
digest(O/'selected-windows.json'); schema=R/'algorithms/fastlio2-covariance/config/log-schema.json';digest(schema);cols=json.loads(schema.read_text())['columns']; rows=[];cases={}
for case,run in [('G','20261112T030622+0800-G-fastlio2-20260720_151037'),('A','20261112T043121+0800-corrected-A-fastlio2-20260720_151037'),('AG','20261112T044638+0800-corrected-AG-fastlio2-20260720_151037')]:
 p=R/'results/fastlio2-covariance'/run/'states.csv';digest(p);a=np.loadtxt(p,delimiter=',');assert a.shape[1]==len(cols)==110 and np.isfinite(a).all();ix={k:cols.index(k) for k in cols}; t=a[:,ix['scan_end']];good=(a[:,ix['measurement_callbacks']]>0)&(a[:,ix['effective_matches']]>0)&(a[:,ix['last_linearization_mean_abs_residual_m']]>=0);assert np.all(np.diff(t)>0);cases[case]={'rows':len(a),'valid_rows':int(sum(good)),'run':run}
 for w in W:
  mask=good&(t>=w['unix'][0])&(t<=w['unix'][2]);d={'case':case,'kind':w['kind'],'distance_m':w['distance_m'],'n':int(sum(mask))}
  for key in ['effective_matches','last_linearization_mean_abs_residual_m']:
   v=a[mask,ix[key]]; d[key]={'p10':float(np.percentile(v,10)),'median':float(np.median(v)),'p90':float(np.percentile(v,90))}
  # posterior minus predicted pose increment only; not pure geometric innovation.
  delta=a[mask,ix['post_pos_x']:ix['post_pos_x']+3]-a[mask,ix['pre_pos_x']:ix['pre_pos_x']+3];d['post_minus_pre_position_norm_median_m']=float(np.median(np.linalg.norm(delta,axis=1)));rows.append(d)
B=Path('/mnt/nvme/Bunker/20260720_151037.bag');before=B.stat(); images=[];fig,ax=plt.subplots(3,2,figsize=(16,14))
with rosbag.Bag(str(B),'r') as b:
 for i,w in enumerate(W):
  target=w['unix'][1];msgs=list(b.read_messages(topics=['/left_camera/image'],start_time=rospy.Time.from_sec(target-.35),end_time=rospy.Time.from_sec(target+.35))); assert msgs
  _,m,rec=min(msgs,key=lambda x:abs(x[1].header.stamp.to_sec()-target));h=m.header.stamp.to_sec();assert abs(h-target)<.2
  assert m.encoding in ['bgr8','rgb8'];a=np.ndarray((m.height,m.width,3),dtype=np.uint8,buffer=m.data,strides=(m.step,3,1));rgb=a[:,:,::-1] if m.encoding=='bgr8' else a;name=f"camera-{i+1}-{w['kind']}-{int(sum(w['distance_m'])/2)}m.png";plt.imsave(O/name,rgb)
  images.append({'file':name,'kind':w['kind'],'distance_center_m':sum(w['distance_m'])/2,'target_unix':target,'image_header_unix':h,'header_minus_target_s':h-target,'record_unix':rec.to_sec(),'encoding':m.encoding,'width':m.width,'height':m.height,'step':m.step,'raw_payload_sha256':hashlib.sha256(m.data).hexdigest(),'png_sha256':hashlib.sha256((O/name).read_bytes()).hexdigest()});axis=ax.flat[i];axis.imshow(rgb);axis.set_title(f"{w['kind']} {sum(w['distance_m'])/2:.0f}m | RTK t={target-1784535039.1:.3f}s\nimage {h:.6f} | delta {h-target:+.3f}s");axis.axis('off')
fig.tight_layout();fig.savefig(O/'camera-contact-sheet.png',dpi=110);plt.close(fig);after=B.stat();assert (before.st_size,before.st_mtime_ns)==(after.st_size,after.st_mtime_ns);assert all(hashlib.sha256((R/p).read_bytes()).hexdigest()==h for p,h in src.items())
result={'cases':cases,'matching_context':rows,'camera_samples':images,'sources_sha256':src,'bag_identity':{'path':str(B),'size':before.st_size,'mtime_ns':before.st_mtime_ns,'unchanged':True},'camera_reads':'six indexed +/-0.35s windows, nearest header; no full scan','note':'last IEKF linearization callback; not posterior residual, independent parameter cases not original baseline; positive callbacks and matches validity, no original invalid A/AG six-column logs used'};(O/'context.json').write_text(json.dumps(result,indent=2));print(json.dumps(rows,indent=2))
