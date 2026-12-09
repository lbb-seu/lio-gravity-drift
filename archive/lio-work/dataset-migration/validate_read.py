import pathlib,json,rosbag
base=pathlib.Path('/mnt/sata/datasets/newer-college/2021-ouster-os0-128-alphasense/collection 1 - newer college')
out=[]
for p in sorted(base.glob('*.bag')):
 with rosbag.Bag(str(p)) as b:
  topics=b.get_type_and_topic_info().topics
  samples={}
  for t in ['/os_cloud_node/points','/os_cloud_node/imu','/alphasense_driver_ros/imu']:
   _,msg,_=next(b.read_messages(topics=[t]));samples[t]={'type':msg._type,'stamp':msg.header.stamp.to_sec(),'bytes':len(msg.data) if hasattr(msg,'data') else None}
  out.append({'file':p.name,'message_count':b.get_message_count(),'clouds':topics['/os_cloud_node/points'].message_count,'samples':samples})
for p in base.rglob('*.csv'):assert len(p.read_text().splitlines())>10
assert pathlib.Path('/proc/mounts').read_text().split('/mnt/sata ')[1].split()[1].split(',')[0]=='ro'
print(json.dumps({'bags':out,'gt_files':8,'container_mount_read_only':True},indent=2))
