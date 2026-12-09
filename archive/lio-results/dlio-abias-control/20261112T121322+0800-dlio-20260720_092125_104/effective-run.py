#!/usr/bin/env python3
"""Isolated, trajectory-only Bunker runner. No estimator source modifications."""
import argparse, datetime, fcntl, hashlib, json, math, os, pathlib, signal, subprocess, time, xmlrpc.client
import numpy as np
import rosbag
import rospy
from nav_msgs.msg import Odometry, Path
from sensor_msgs.msg import PointCloud2

p=argparse.ArgumentParser()
p.add_argument('algorithm',choices=['dlio','fastlio2','bievr-lio'])
p.add_argument('bag',choices=['20260719_230230_15','20260720_092125_104','20260720_151037'])
p.add_argument('--duration',type=float)
p.add_argument('--rate',type=float,default=1)
p.add_argument('--port',type=int,default=11321)
a=p.parse_args()
if not math.isfinite(a.rate) or a.rate<=0 or (a.duration is not None and (not math.isfinite(a.duration) or a.duration<=0)):p.error('duration/rate must be positive finite')
if not 1024<=a.port<=65535:p.error('port must be 1024..65535')
root=pathlib.Path('/workspace');cfg=root/'algorithms'/a.algorithm/'config'
assert a.algorithm=='dlio'
profile=cfg/'abias-control'
locks=[]
for path in [root/'results/bunker/.exclusive.lock',root/'algorithms'/a.algorithm/'.run.lock']:
    h=open(path,'a');locks.append(h)
    try:fcntl.flock(h,fcntl.LOCK_EX)
    except BlockingIOError:raise RuntimeError('Exclusive experiment lock busy')
os.environ['ROS_MASTER_URI']='http://127.0.0.1:'+str(a.port)
try:xmlrpc.client.ServerProxy(os.environ['ROS_MASTER_URI']).getPid('/bunker_preflight')
except OSError:pass
else:raise RuntimeError('ROS master already running; refusing mixed experiment')
if a.algorithm!='dlio':subprocess.run(['python3',str(root/'scripts'/a.algorithm/('bootstrap.py' if a.algorithm=='fastlio2' else 'verify.py'))],check=True)
source_info={}
if a.algorithm=='dlio':
    source=root/'algorithms/dlio/src/direct_lidar_inertial_odometry'
    source_info={'commit':subprocess.check_output(['git','-C',str(source),'rev-parse','HEAD'],text=True).strip(),'diff':subprocess.check_output(['git','-C',str(source),'diff'],text=True)}
else:
    for name in ['source-lock.json','source-files-sha256.json']:source_info[name]=json.loads((cfg/name).read_text())
bag=pathlib.Path('/mnt/nvme/Bunker')/(a.bag+'.bag')
identity=next(b for b in json.loads((root/'results/bunker/input-audit.json').read_text())['bags'] if b['path']==str(bag))
if bag.stat().st_size!=identity['bytes'] or bag.stat().st_mtime_ns!=identity['mtime_ns']:raise RuntimeError('Data identity changed since audit')
run_id=datetime.datetime.now().astimezone().strftime('%Y%m%dT%H%M%S%z')+'-'+a.algorithm+'-'+a.bag+('-smoke' if a.duration else '')
out=root/'results/dlio-abias-control'/run_id;out.mkdir()
manifest={'run_id':run_id,'algorithm':a.algorithm,'state':'running','bag':str(bag),'bag_identity':identity,'duration_limit':a.duration,'rate':a.rate,'source':source_info,'started_at':datetime.datetime.now().astimezone().isoformat(),'retention':{'pointclouds':'disabled','map_saved':False},'accuracy':'not evaluated during algorithm run; evaluate separately against user-confirmed RTK positions','calibration_assumption':json.loads((root/'scripts/bunker/calibration-assumption.json').read_text()),'config_sha256':{},'trajectory_source':'DLIO full scan-rate Path' if a.algorithm=='dlio' else 'all odometry messages','output_origin':'os_sensor' if a.algorithm=='dlio' else 'os_imu','timestamp_rule':{'dlio':'latest IMU stamp at Path publication; cloud stamp is input scan header','fastlio2':'scan end after native point filtering and duration fallback','bievr-lio':'header + maximum valid t<=200ms; waits for future IMU'}[a.algorithm],'omp_threads':os.environ.get('OMP_NUM_THREADS')}
for path in [cfg/'bunker.yaml',cfg/'dependency-versions.tsv',root/'scripts/bunker/calibration-assumption.json',root/'scripts/bunker/run.py']+([cfg/'params.yaml'] if a.algorithm=='bievr-lio' else [cfg/'bunker.launch']):
    content=path.read_bytes();(out/path.name).write_bytes(content);manifest['config_sha256'][path.name]=hashlib.sha256(content).hexdigest()
(out/'manifest.json').write_text(json.dumps(manifest,indent=2));print('RESULT_DIR='+str(out),flush=True)
processes=[];handles=[];poses=[];clouds=[];resources=[];started=time.monotonic()
def spawn(cmd,name):
    h=open(out/(name+'.log'),'w');handles.append(h)
    process=subprocess.Popen(cmd,stdout=h,stderr=subprocess.STDOUT,start_new_session=True);processes.append(process);return process

def odom_cb(msg):
    v=msg.pose.pose.position;q=msg.pose.pose.orientation
    poses.append([msg.header.stamp.to_sec(),v.x,v.y,v.z,q.x,q.y,q.z,q.w])
def path_cb(msg):
    global poses
    poses=[[m.header.stamp.to_sec(),m.pose.position.x,m.pose.position.y,m.pose.position.z,m.pose.orientation.x,m.pose.orientation.y,m.pose.orientation.z,m.pose.orientation.w] for m in msg.poses]
def resource_sample():
    groups={q.pid for q in processes};rss=0;cpu=0;count=0;stats={}
    for path in pathlib.Path('/proc').glob('[0-9]*/stat'):
        try:stats[int(path.parent.name)]=path.read_text().rsplit(')',1)[1].split()
        except (OSError,ValueError,IndexError):pass
    selected=set(groups)
    for _ in range(20):
        added={pid for pid,v in stats.items() if int(v[1]) in selected}-selected
        if not added:break
        selected.update(added)
    for pid in selected:
        if pid not in stats:continue
        v=stats[pid];cpu+=(int(v[11])+int(v[12]))/os.sysconf('SC_CLK_TCK');rss+=int(v[21])*os.sysconf('SC_PAGE_SIZE');count+=1
    resources.append({'elapsed_s':time.monotonic()-started,'process_group_rss_bytes':rss,'live_process_cpu_seconds':cpu,'processes':count})
def stop(q):
    if q.poll() is None:
        try:os.killpg(q.pid,signal.SIGINT);q.wait(timeout=15)
        except subprocess.TimeoutExpired:os.killpg(q.pid,signal.SIGKILL);q.wait()
        except ProcessLookupError:pass
try:
    master=spawn(['roscore','-p',str(a.port)],'roscore')
    for _ in range(150):
        try:
            if xmlrpc.client.ServerProxy(os.environ['ROS_MASTER_URI']).getPid('/bunker_preflight')[0]==1:break
        except OSError:pass
        if master.poll() is not None:raise RuntimeError('roscore exited')
        time.sleep(.1)
    else:raise RuntimeError('master timeout')
    rospy.init_node('bunker_run_monitor',disable_signals=True);rospy.set_param('/use_sim_time',True)
    if a.algorithm=='dlio':
        rospy.Subscriber('/robot/dlio/odom_node/path',Path,path_cb,queue_size=10)
        rospy.Subscriber('/robot/dlio/odom_node/pointcloud/deskewed',PointCloud2,lambda m:clouds.append(m.header.stamp.to_sec()),queue_size=10,buff_size=16*1024*1024)
        cmd=['roslaunch',str(profile/'bunker.launch'),'pointcloud_topic:=/os_cloud_node/points','imu_topic:=/os_cloud_node/imu','rviz:=false']
    else:
        rospy.Subscriber('/Odometry' if a.algorithm=='fastlio2' else '/bievr_lio/odom',Odometry,odom_cb,queue_size=1000)
        cmd=['roslaunch',str(cfg/'bunker.launch'),'rviz:=false','config:='+str(cfg/'bunker.yaml')] if a.algorithm=='fastlio2' else ['rosrun','bievr_lio_ros','process_topics','--sensor_config_file',str(cfg/'bunker.yaml'),'--params_file',str(cfg/'params.yaml')]
    launch=spawn(cmd,a.algorithm)
    for _ in range(300):
        subs=xmlrpc.client.ServerProxy(os.environ['ROS_MASTER_URI']).getSystemState('/bunker_run_monitor')[2][1]
        if all(any(t==want for t,nodes in subs) for want in ['/os_cloud_node/points','/os_cloud_node/imu']):break
        if launch.poll() is not None:raise RuntimeError('algorithm exited before playback')
        time.sleep(.1)
    else:raise RuntimeError('subscriber timeout')
    subprocess.run(['rosparam','dump',str(out/'rosparams.yaml')],check=True)
    import yaml
    actual=rospy.get_param('/robot/dlio_odom/dlio')
    baseline=yaml.safe_load((root/'results/bunker/20261110T122250+0800-dlio-20260720_151037/rosparams.yaml').read_text())['robot']['dlio_odom']['dlio']
    expected=__import__('copy').deepcopy(baseline);expected['odom']['geo']['abias_max']=0.3
    value=actual['odom']['geo']['abias_max']
    guard={'parameter':'/robot/dlio_odom/dlio/odom/geo/abias_max','value':value,'python_type':type(value).__name__,'only_scalar_changed':actual==expected,'baseline_value':baseline['odom']['geo']['abias_max'],'launch_path':str(profile/'bunker.launch'),'source_read_expression':'ros::param::param<double>(~dlio/odom/geo/abias_max)'}
    (out/'parameter-guard.json').write_text(json.dumps(guard,indent=2))
    assert type(value) is float and value==0.3 and actual==expected,guard
    for path in profile.iterdir():
        content=path.read_bytes();(out/('profile-'+path.name)).write_bytes(content);manifest['config_sha256']['profile-'+path.name]=hashlib.sha256(content).hexdigest()
    assert source_info['commit']=='fc8d183f18cdcfb9bb4fc754c6d373cedc4cbd04' and not source_info['diff']

    cmd=['rosbag','play',str(bag),'--clock','--rate',str(a.rate),'--delay','1','--topics','/os_cloud_node/points','/os_cloud_node/imu']
    if a.duration:cmd+=['--duration',str(a.duration)]
    player=spawn(cmd,'playback');deadline=time.monotonic()+min(identity['duration'],a.duration or identity['duration'])/a.rate+120;next_report=0;next_resource=0
    while player.poll() is None:
        if launch.poll() is not None:raise RuntimeError('algorithm exited during playback')
        now=time.monotonic()
        if now>deadline:raise RuntimeError('playback timeout')
        if now>=next_resource:resource_sample();next_resource=now+5
        if now>=next_report:print('elapsed=%.1f poses=%d'%(now-started,len(poses)),flush=True);next_report=now+30
        time.sleep(.2)
    if player.returncode:raise RuntimeError('playback failed')
    manifest['playback_exit_code']=player.returncode
    last=-1;stable=0
    for _ in range(120):
        time.sleep(.5);stable=stable+1 if len(poses)==last else 0;last=len(poses)
        if stable>=10:break
    if launch.poll() is not None:raise RuntimeError('algorithm exited before requested shutdown')
    resource_sample();manifest['state']='completed'
    manifest['shutdown']='requested after playback completed and output stable'
    if a.algorithm=='fastlio2':
        subprocess.run(['rosnode','kill','/laserMapping'],check=True,stdout=subprocess.DEVNULL)
        launch.wait(timeout=30)
except BaseException as e:manifest.update(state='failed',error=repr(e));raise
finally:
    # roslaunch creates child sessions; capture identity before shutting down parent.
    owned={};selected={q.pid for q in processes}
    for _ in range(20):
        added=set()
        for path in pathlib.Path('/proc').glob('[0-9]*/stat'):
            try:
                pid=int(path.parent.name);v=path.read_text().rsplit(')',1)[1].split()
                if int(v[1]) in selected or pid in selected:
                    owned[pid]={'start_ticks':v[19],'argv':(path.parent/'cmdline').read_bytes().replace(b'\0',b' ').decode(errors='replace')}
                    added.add(pid)
            except (OSError,ValueError,IndexError):pass
        if added<=selected:break
        selected.update(added)
    for q in reversed(processes):stop(q)
    forced=[]
    for pid,identity in owned.items():
        try:
            current=pathlib.Path('/proc')/str(pid)/'stat';v=current.read_text().rsplit(')',1)[1].split()
            if v[19]==identity['start_ticks'] and v[0]!='Z':
                os.kill(pid,signal.SIGKILL);forced.append({'pid':pid,**identity})
        except (OSError,ValueError,IndexError):pass
    manifest['forced_descendant_cleanup']=forced
    for h in handles:h.close()
    np.savetxt(out/'trajectory.tum',np.asarray(poses).reshape(-1,8),fmt='%.9f')
    (out/'processed-cloud-stamps.json').write_text(json.dumps(clouds))
    (out/'resources.json').write_text(json.dumps({'sampling_seconds':5,'scope':'sum RSS and cumulative CPU for live descendants of own launched processes; RSS may double-count shared pages; CPU may drop when a process exits; runner excluded','samples':resources},indent=2))
    arr=np.asarray(poses).reshape(-1,8);valid=len(arr)>1 and bool(np.isfinite(arr).all());mono=len(arr)>1 and bool((np.diff(arr[:,0])>0).all());quat=valid and bool((np.abs(np.linalg.norm(arr[:,4:],axis=1)-1)<1e-4).all())
    if manifest['state']=='completed' and not(valid and mono and quat):manifest.update(state='failed',error='invalid trajectory')
    crashes=[]
    for logfile in out.glob('*.log'):
        for line in logfile.read_text(errors='replace').splitlines():
            if any(v in line.lower() for v in ['process has died','segmentation fault','terminate called','aborted']):crashes.append(line)
    if crashes:manifest.update(state='failed',error='unexpected node crash in log',crash_lines=crashes)
    manifest.update(finished_at=datetime.datetime.now().astimezone().isoformat(),wall_seconds=time.monotonic()-started,poses=len(arr),trajectory_finite=valid,timestamps_strictly_increasing=mono,quaternions_normalized=quat,first_stamp=float(arr[0,0]) if len(arr) else None,last_stamp=float(arr[-1,0]) if len(arr) else None,max_gap_s=float(np.diff(arr[:,0]).max()) if len(arr)>1 else None,peak_sampled_group_rss_bytes=max([s['process_group_rss_bytes'] for s in resources],default=0),process_exit_codes=[q.returncode for q in processes])
    (out/'manifest.json').write_text(json.dumps(manifest,indent=2));print(json.dumps({k:manifest[k] for k in ['state','poses','wall_seconds','max_gap_s','error'] if k in manifest}),flush=True)
if manifest['state']!='completed':raise SystemExit(1)
