import pathlib,shutil,subprocess,json
r=pathlib.Path('/workspace');out=r/'work/dataset-migration/evaluation'
for alg in ['dlio','fastlio2','bievr-lio']:
 runs=[]
 for p in (r/'results'/alg).glob('*/manifest.json'):
  m=json.loads(p.read_text())
  if m.get('state')=='completed' and m.get('duration_limit') is None and m['sequence']=='quad-easy':runs.append(p.parent)
 src=sorted(runs)[0];dst=out/alg;dst.mkdir(parents=True,exist_ok=True)
 for n in ['manifest.json','trajectory.tum','newer-college-transforms.yaml']:shutil.copy2(src/n,dst/n)
 subprocess.run(['python3',str(r/'scripts'/alg/'evaluate.py'),str(dst)],check=True)
 print('EVALUATED',alg,src,flush=True)
