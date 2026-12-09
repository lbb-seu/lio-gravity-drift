"""Read-only selected scans; outputs scalar audit only, never point clouds."""
import json,pathlib,hashlib
import numpy as np
import rosbag,rospy
R=pathlib.Path('/workspace');O=R/'work/bunker-diagnosis/deskew-seam-audit'
B=pathlib.Path('/mnt/nvme/Bunker/20260720_151037.bag');before=B.stat()
imu=np.load(R/'work/bunker-diagnosis/stage1-leveling/imu-raw.npz')['imu'];base=float(imu[0,0])
r=np.loadtxt(R/'work/bunker-diagnosis/stage1-leveling/rtk-derivatives.csv',delimiter=',')
# Independently choose highest abs heading-rate at speed >=2, valid derivative,
# separated by >=30s; excludes startup/end stationary ill-conditioned heading.
valid=(r[:,12]>0)&(r[:,8]>=2)&(r[:,0]>base+10)&(r[:,0]<base+885)
turn=[]
for i in np.argsort(-np.abs(r[:,10])):
 if valid[i] and all(abs(r[i,0]-x['timestamp'])>=30 for x in turn):
  turn.append({'timestamp':float(r[i,0]),'offset':float(r[i,0]-base),'heading_rate_deg_s':float(r[i,10]),'speed':float(r[i,8])})
 if len(turn)==3:break
selection=[('stationary',base+2.5)]+[('straight',base+x+2.5) for x in [125,240,495,815]]+[('turn',x['timestamp']) for x in turn]
out=[]
with rosbag.Bag(str(B),'r') as bag:
 for kind,target in selection:
  # record is ~0.12s after header; broad bounded seek and closest HEADER.
  msgs=list(bag.read_messages(topics=['/os_cloud_node/points'],start_time=rospy.Time.from_sec(target-.3),end_time=rospy.Time.from_sec(target+.4)))
  _,m,record=min(msgs,key=lambda x:abs(x[1].header.stamp.to_sec()-target))
  f={v.name:v for v in m.fields};names=['x','y','z','t','ring'];dt=np.dtype({'names':names,'formats':['<f4','<f4','<f4','<u4','u1'],'offsets':[f[k].offset for k in names],'itemsize':m.point_step})
  a=np.ndarray((m.height,m.width),dtype=dt,buffer=m.data,strides=(m.row_step,m.point_step)).reshape(-1)
  xyz=np.column_stack([a[k] for k in ['x','y','z']]);t=a['t'].astype(float);az=np.rad2deg(np.arctan2(xyz[:,1],xyz[:,0]));finite=np.isfinite(xyz).all(1);good=finite&(np.linalg.norm(xyz,axis=1)>1)
  rings=[]
  for ring in np.unique(a['ring']):
   ids=np.flatnonzero(good&(a['ring']==ring));ids=ids[np.argsort(t[ids])]
   if len(ids)<30:continue
   lo=ids[:10];hi=ids[-10:]
   angle=lambda z:float(np.rad2deg(np.angle(np.mean(np.exp(1j*np.deg2rad(az[z]))))))
   aa,bb=angle(lo),angle(hi)
   rings.append({'ring':int(ring),'early_azimuth_deg':aa,'late_azimuth_deg':bb,'wrapped_gap_deg':float((aa-bb+180)%360-180),'time_azimuth_slope_deg_per_s':float(np.polyfit(t[ids]*1e-9,np.rad2deg(np.unwrap(np.deg2rad(az[ids]))),1)[0])})
  h=m.header.stamp.to_sec();i=np.searchsorted(imu[:,0],h);j=np.searchsorted(imu[:,0],h+t.max()*1e-9)
  out.append({'kind':kind,'target_offset_s':target-base,'header':h,'record':record.to_sec(),'record_minus_header_s':record.to_sec()-h,'frame_id':m.header.frame_id,'width':m.width,'height':m.height,'point_step':m.point_step,'row_step':m.row_step,'fields':[{'name':v.name,'offset':v.offset,'datatype':v.datatype,'count':v.count} for v in m.fields],'bigendian':m.is_bigendian,'finite_points':int(finite.sum()),'points':len(a),'t_min_ns':int(t.min()),'t_max_ns':int(t.max()),'t_first_last_ns':[int(t[0]),int(t[-1])],'negative_t_diffs_in_storage':int((np.diff(t)<0).sum()),'unique_t':len(np.unique(t)),'ring_range':[int(a['ring'].min()),int(a['ring'].max())],'imu_samples_header_to_max':int(j-i),'imu_bracket_header_s':[float(imu[max(0,i-1),0]-h),float(imu[min(len(imu)-1,i),0]-h)],'rings':rings})
after=B.stat();assert(before.st_size,before.st_mtime_ns)==(after.st_size,after.st_mtime_ns)
sources=['scripts/kiss-icp/run.py','algorithms/kiss-icp/kiss-icp-1.3.0/cpp/kiss_icp/core/Preprocessing.cpp','algorithms/fastlio2/src/FAST_LIO/src/preprocess.cpp','algorithms/fastlio2/src/FAST_LIO/src/laserMapping.cpp','algorithms/fastlio2/src/FAST_LIO/src/IMU_Processing.hpp','algorithms/dlio/src/direct_lidar_inertial_odometry/src/dlio/odom.cc']
result={'bag_identity':{'path':str(B),'size':before.st_size,'mtime_ns':before.st_mtime_ns,'after_equal':True},'selection_rule':'fixed straight midpoints; static offset2.5 candidate (not proven static by geometry); top abs RTK heading-rate speed>=2 valid derivatives, 30s separation, offsets10..885','base_imu_header':base,'turn_selection':turn,'scans':out,'source_sha256':{s:hashlib.sha256((R/s).read_bytes()).hexdigest() for s in sources},'pointcloud_files_saved':False,'algorithm_executed':False,'seam_plane_residuals_computed':False}
(O/'raw-audit.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')
print(json.dumps({'turns':turn,'scans':[{k:v for k,v in x.items() if k not in ['fields','rings']} for x in out]},indent=2))
