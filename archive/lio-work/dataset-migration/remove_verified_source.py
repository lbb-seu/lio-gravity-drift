import pathlib,json,os,datetime
r=pathlib.Path('/home/lbb/container_home/lio');s=r/'datasets';d=pathlib.Path('/mnt/sata/datasets');log=r/'work/dataset-migration'
a=json.loads((log/'source-inventory.json').read_text());b=json.loads((log/'destination-inventory.json').read_text());assert a==b
v=json.loads((log/'container-read-validation.json').read_text());assert len(v['bags'])==4 and v['gt_files']==8 and v['container_mount_read_only']
assert not s.is_symlink() and s.is_dir() and d.is_dir() and not d.is_symlink()
expected={x['path']:x['bytes'] for x in a};actual={str(p.relative_to(s)):p.stat().st_size for p in s.rglob('*') if p.is_file()};assert actual==expected
allocated=sum(p.stat().st_blocks*512 for p in s.rglob('*'))+s.stat().st_blocks*512
for x in a:(s/x['path']).unlink()
for p in sorted((p for p in s.rglob('*') if p.is_dir()),key=lambda p:len(p.parts),reverse=True):p.rmdir()
s.rmdir();assert not os.path.lexists(s)
(log/'cleanup.json').write_text(json.dumps({'time':datetime.datetime.now().astimezone().isoformat(),'removed_source':str(s),'no_symlink':True,'files':len(a),'file_bytes':sum(x['bytes'] for x in a),'allocated_bytes_released':allocated,'destination':str(d)},indent=2)+'\n')
print((log/'cleanup.json').read_text())
