"""Two preselected frames: bounded surface screening, native preprocess only."""
import json,pathlib
import numpy as np
import rosbag,rospy
from kiss_icp.preprocess import Preprocessor
from pyquaternion import Quaternion
R=pathlib.Path('/workspace');O=R/'work/bunker-diagnosis/deskew-seam-audit';raw=json.loads((O/'raw-audit.json').read_text());traj=np.loadtxt(R/'results/kiss-icp/20261111T125919-20260720_151037/trajectory.tum')
def pose(v):
 p=np.eye(4);p[:3,:3]=Quaternion(v[7],*v[4:7]).rotation_matrix;p[:3,3]=v[1:4];return p
pre=Preprocessor(1e9,-1,True,1)
# Preprocessor ranges after transform; huge range preserves index for analysis.
# Apply actual 0<range<100 mask separately, matching native baseline stage.
z=np.array([[2.,1.,0.],[3.,2.,1.]])
assert np.allclose(pre.preprocess(z,np.array([0.,1.]),np.eye(4)),z)
result=[]
with rosbag.Bag('/mnt/nvme/Bunker/20260720_151037.bag','r') as b:
 for s in raw['scans'][:2]:
  h=s['header'];msgs=list(b.read_messages(topics=['/os_cloud_node/points'],start_time=rospy.Time.from_sec(h-.2),end_time=rospy.Time.from_sec(h+.4)));_,m,_=min(msgs,key=lambda q:abs(q[1].header.stamp.to_sec()-h))
  fields={v.name:v for v in m.fields};ns=['x','y','z','t'];d=np.dtype({'names':ns,'formats':['<f4','<f4','<f4','<u4'],'offsets':[fields[k].offset for k in ns],'itemsize':m.point_step});a=np.ndarray((m.height,m.width),dtype=d,buffer=m.data,strides=(m.row_step,m.point_step));p=np.stack([a[k] for k in ns[:3]],axis=-1).astype(float);t=a['t'].astype(float);stamp=h+t.max()*1e-9;i=int(np.argmin(abs(traj[:,0]-stamp)));assert abs(traj[i,0]-stamp)<1e-5 and i>=2
  delta=np.linalg.inv(pose(traj[i-2]))@pose(traj[i-1]);q=pre.preprocess(p.reshape(-1,3),t.reshape(-1),delta)
  # Nonzero source points remain in output; zero points can move under deskew.
  assert len(q)==p.shape[0]*p.shape[1];q=q.reshape(p.shape)
  patches=[]
  for rb in range(0,64,8):
   item={'ring_start':rb,'ring_end':rb+7};ids=[];reason=[]
   for cols in [slice(0,8),slice(-8,None)]:
    v=p[rb:rb+8,cols].reshape(-1,3);w=q[rb:rb+8,cols].reshape(-1,3);rr=np.linalg.norm(v,axis=1);ww=np.linalg.norm(w,axis=1);mask=(rr>1)&(rr<100)&(ww>1)&(ww<100);ids.append(mask)
    if mask.sum()<24:reason.append('fewer_than_24_valid_per_side')
    # same-ring consecutive time columns range edges (ignores invalid pairs)
    grid=np.linalg.norm(p[rb:rb+8,cols],axis=2);valid=(grid>1)&(grid<100);pairs=valid[:,1:]&valid[:,:-1];jump=np.abs(np.diff(grid,axis=1));lim=.5+.05*np.minimum(grid[:,1:],grid[:,:-1]);
    if np.any((jump>lim)&pairs):reason.append('within_side_range_edge')
   item['valid_points_per_side']=[int(v.sum()) for v in ids]
   # Require every ring with valid boundary endpoints to have nearby azimuth.
   aa=p[rb:rb+8,0];bb=p[rb:rb+8,-1];endvalid=(np.linalg.norm(aa,axis=1)>1)&(np.linalg.norm(bb,axis=1)>1);ang=np.rad2deg(np.arctan2(aa[:,1],aa[:,0])-np.arctan2(bb[:,1],bb[:,0]));ang=(ang+180)%360-180;item['boundary_valid_rings']=int(endvalid.sum());item['boundary_gap_deg']=[float(x) for x in ang[endvalid]]
   if endvalid.sum()<4 or np.any(abs(ang[endvalid])>8):reason.append('insufficient_adjacent_boundary_rays')
   for name,cloud in [('raw',p),('reconstructed_kiss_reference',q)]:
    sides=[cloud[rb:rb+8,c].reshape(-1,3)[mask] for c,mask in zip([slice(0,8),slice(-8,None)],ids)];fits=[]
    for v in sides:
     if len(v)<24:fits.append(None);continue
     mu=v.mean(0);eig,vec=np.linalg.eigh((v-mu).T@(v-mu)/len(v));n=vec[:,0];fits.append((mu,n,eig));
     if eig[1]<.0025 or eig[1]/max(eig[2],1e-20)<.02:reason.append(name+'_rank_or_coverage')
     if eig[0]/max(eig[1],1e-20)>.05 or eig[0]>.01:reason.append(name+'_nonplanar')
    if all(v is not None for v in fits):
     residuals=[np.abs((sides[1-j]-fits[j][0])@fits[j][1]) for j in [0,1]];item[name]={'side_eigenvalues':[v[2].tolist() for v in fits],'normal_abs_z':[float(abs(v[1][2])) for v in fits],'cross_prediction_abs_residual_m':[{'median':float(np.median(v)),'p95':float(np.percentile(v,95)),'n':len(v)} for v in residuals]}
   item['reject_reasons']=sorted(set(reason));item['accepted']=not reason;patches.append(item)
  result.append({'kind':s['kind'],'header':h,'end_stamp':stamp,'trajectory_index':i,'end_stamp_match_error_s':float(traj[i,0]-stamp),'previous_pose_stamps':traj[i-2:i,0].tolist(),'previous_pose_gaps_s':np.diff(traj[i-2:i+1,0]).tolist(),'delta_translation_m':delta[:3,3].tolist(),'patches':patches,'accepted_patch_count':sum(v['accepted'] for v in patches)})
(O/'proxy-audit.json').write_text(json.dumps({'method':'native preprocess only, previous-two-pose delta; huge range and min=-1 to preserve indices then common native baseline range masks; no registration, no cloud saving','fixed_screening':'8 disjoint ring bands; first/last8 time columns; >=24 points each; boundary>=4 rings with <=8deg gap; within-side range edge .5+.05range; eigen1>=.0025m2, eigen1/eigen2>=.02, eigen0/eigen1<=.05, eigen0<=.01m2; same exclusions for raw/proxy; no cross residual threshold','identity_synthetic_pass':True,'samples':result},indent=2,allow_nan=False)+'\n');print([(v['kind'],v['accepted_patch_count']) for v in result])
