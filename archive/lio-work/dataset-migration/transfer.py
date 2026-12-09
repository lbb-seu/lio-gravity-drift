import pathlib,hashlib,json,datetime,subprocess,os
r=pathlib.Path('/home/lbb/container_home/lio'); s=r/'datasets'; d=pathlib.Path('/mnt/sata/datasets'); log=r/'work/dataset-migration'
def inventory(p):
 out=[]
 for f in sorted(p.rglob('*')):
  assert not f.is_symlink(),f
  if f.is_file():
   h=hashlib.sha256()
   with f.open('rb') as x:
    for b in iter(lambda:x.read(8*1024*1024),b''):h.update(b)
   out.append(dict(path=str(f.relative_to(p)),bytes=f.stat().st_size,sha256=h.hexdigest()))
   print(str(f.relative_to(p)),flush=True)
 return out
assert s.is_dir() and not s.is_symlink() and not d.exists()
assert subprocess.check_output(['findmnt','-n','-o','SOURCE','--target','/mnt/sata'],text=True).strip()=='/dev/sda1'
a=inventory(s); (log/'source-inventory.json').write_text(json.dumps(a,indent=2)+'\n')
m=json.loads(next(s.rglob('DOWNLOAD_MANIFEST.json')).read_text()); idx={x['path']:x for x in a}
base='newer-college/2021-ouster-os0-128-alphasense/collection 1 - newer college/'
for f in m['files']:
 x=idx[base+f['file']]; assert (x['bytes'],x['sha256'])==(f['size'],f['sha256'])
for f in m['ground_truth']:
 x=idx['newer-college/'+f['path']]; assert (x['bytes'],x['sha256'])==(f['bytes'],f['sha256'])
print('SOURCE VERIFIED',flush=True)
d.mkdir()
with (log/'rsync.log').open('w') as out:subprocess.run(['rsync','-a','--partial','--stats',str(s)+'/',str(d)+'/'],stdout=out,stderr=subprocess.STDOUT,check=True)
print('COPY COMPLETE',flush=True)
b=inventory(d); (log/'destination-inventory.json').write_text(json.dumps(b,indent=2)+'\n'); assert a==b
(log/'transfer-verified.json').write_text(json.dumps(dict(time=datetime.datetime.now().astimezone().isoformat(),source=str(s),destination=str(d),files=len(a),bytes=sum(x['bytes'] for x in a),sha256_verified=True),indent=2)+'\n')
print('DESTINATION VERIFIED',flush=True)
