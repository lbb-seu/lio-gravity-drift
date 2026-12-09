import concurrent.futures,datetime,hashlib,json,pathlib,subprocess,time,urllib.request
ROOT=pathlib.Path('/home/lbb/container_home/lio')
RUN=ROOT/'work/newer-college-download'
OUT=pathlib.Path('/mnt/sata/datasets/newer-college/2021-ouster-os0-128-alphasense/collection 1 - newer college')
SSH=['ssh','-S','/tmp/lio-seu1-download-ssh','-o','BatchMode=yes','seu1@10.192.51.44']
MANIFEST=json.loads((ROOT/'work/dataset-audit/newer-college-manifest.json').read_text())
EXPECTED={pathlib.PurePosixPath(f['path']).name:f for f in MANIFEST}
REMOTE_NAMES=set(list(EXPECTED)[2:])

def rpc(method,params=[]):
 data=json.dumps({'jsonrpc':'2.0','id':1,'method':'aria2.'+method,'params':params}).encode()
 with urllib.request.urlopen(urllib.request.Request('http://127.0.0.1:16841/jsonrpc',data=data,headers={'Content-Type':'application/json'}),timeout=8) as r:return json.load(r)['result']

def get_status():
 local={'stats':rpc('getGlobalStat'),'jobs':rpc('tellActive')+rpc('tellWaiting',[0,20])+rpc('tellStopped',[0,20])}
 p=subprocess.run(SSH+['python3','-','16842'],input=(RUN/'status.py').read_text(),text=True,capture_output=True,timeout=20)
 if p.returncode:raise RuntimeError('remote status: '+p.stderr[-250:]+p.stdout[-250:])
 remote=json.loads(p.stdout)
 if 'error' in remote:raise RuntimeError(remote['error'])
 return local,remote

def digest(name):
 p=OUT/name;h=hashlib.sha256()
 with p.open('rb') as f:
  header=f.read(13)
  if not header.startswith(b'#ROSBAG V2.0\n'):raise RuntimeError('Unexpected ROS bag header: '+name)
  h.update(header)
  while True:
   block=f.read(8*1024*1024)
   if not block:break
   h.update(block)
 sha=h.hexdigest();expected=EXPECTED[name]
 if p.stat().st_size!=expected['size'] or sha!=expected['lfs']['oid']:raise RuntimeError('SHA256 or length mismatch: '+name)
 return {'file':name,'size':p.stat().st_size,'sha256':sha,'verified':True,'download_host':'seu1' if name in REMOTE_NAMES else 'local'}

verified={};futures={};copied=set();transfers={}
pool=concurrent.futures.ThreadPoolExecutor(max_workers=2)
start=time.monotonic();last_print=0
print('Download supervision started. Completed remote bags will be copied back and all four SHA256 values verified.',flush=True)
while True:
 try:
  local,remote=get_status()
  for status in (local,remote):
   for j in status['jobs']:
    if j.get('status')=='error':print('DOWNLOAD ERROR',j.get('errorCode'),j.get('errorMessage'),flush=True)
  local_done={pathlib.Path(f['path']).name for j in local['jobs'] if j['status']=='complete' for f in j.get('files',[])}
  remote_done={pathlib.Path(f['path']).name for j in remote['jobs'] if j['status']=='complete' for f in j.get('files',[])}
  for name,(process,log) in list(transfers.items()):
   if process.poll() is not None:
    code=process.returncode;log.close()
    if code==0:
     copied.add(name);print('TRANSFER COMPLETE',name,flush=True)
    else:print('TRANSFER RETRY',name,'exit',code,flush=True)
    del transfers[name]
  for name in sorted(remote_done-copied-set(transfers)):
   socket='/tmp/lio-seu1-download-ssh'+str(2+list(EXPECTED).index(name)-2)
   log=(RUN/(name+'.rsync.log')).open('ab')
   process=subprocess.Popen(['rsync','-a','--compress','--compress-choice=zstd','--compress-level=1','--partial','--append-verify','--info=progress2','-e','ssh -S '+socket+' -o BatchMode=yes','seu1@10.192.51.44:/home/seu1/lio-newer-college-download/data/'+name,str(OUT)+'/'],stdin=subprocess.DEVNULL,stdout=log,stderr=subprocess.STDOUT)
   transfers[name]=(process,log)
   print('TRANSFER START',name,flush=True)
  for name in local_done|copied:
   if name not in verified and name not in futures:
    futures[name]=pool.submit(digest,name);print('SHA256 CHECK',name,flush=True)
  for name,f in list(futures.items()):
   if f.done():
    verified[name]=f.result();del futures[name];print('VERIFIED',name,flush=True)
  status={'updated_at':datetime.datetime.now().astimezone().isoformat(),'local':local,'seu1':remote,'transfer':sorted(transfers),'copied_from_seu1':sorted(copied),'verified':verified,'elapsed_seconds':round(time.monotonic()-start)}
  tmp=RUN/'status.json.tmp';tmp.write_text(json.dumps(status,indent=2)+'\n');tmp.replace(RUN/'status.json')
  if time.monotonic()-last_print>=30:
   summary={}
   for label,s in [('local',local),('seu1',remote)]:
    done=sum(int(j.get('completedLength',0)) for j in s['jobs']);total=sum(int(j.get('totalLength',0)) for j in s['jobs'])
    summary[label]={'GB':round(done/1e9,2),'total_GB':round(total/1e9,2),'MB_s':round(int(s['stats']['downloadSpeed'])/1e6,2),'complete':sum(j['status']=='complete' for j in s['jobs'])}
   print(datetime.datetime.now().strftime('%H:%M:%S'),json.dumps(summary),'transfer',sorted(transfers),'verified',len(verified),flush=True);last_print=time.monotonic()
  if len(verified)==4:
   record={'completed_at':datetime.datetime.now().astimezone().isoformat(),'source_repository':'https://huggingface.co/datasets/ori-drs/newer_college_dataset','files':list(verified.values()),'ground_truth':json.loads((RUN/'ground-truth-manifest.json').read_text())}
   (OUT/'DOWNLOAD_MANIFEST.json').write_text(json.dumps(record,indent=2)+'\n')
   print('SUCCESS: all four bags assembled locally and verified against official SHA256.',flush=True)
   break
 except Exception as e:print('SUPERVISOR NOTICE',type(e).__name__,str(e)[:450],flush=True)
 time.sleep(10)
pool.shutdown()
