import ast,pathlib,json,rosbag
r=pathlib.Path('/workspace');results=[]
for alg,script in [('fastlio2','audit_tail.py'),('bievr-lio','coverage.py')]:
 tree=ast.parse((r/'scripts'/alg/script).read_text());fn=next(x for x in tree.body if isinstance(x,ast.FunctionDef) and x.name=='current_bag');scope={'pathlib':pathlib};exec(compile(ast.Module(body=[fn],type_ignores=[]),script,'exec'),scope)
 m=json.loads((r/'work/dataset-migration/evaluation'/alg/'manifest.json').read_text());p=scope['current_bag'](m)
 assert m['bag'].startswith('/workspace/datasets/')
 with rosbag.Bag(p) as b:
  _,msg,_=next(b.read_messages(topics=['/os_cloud_node/points']));assert msg.width>0
 results.append({'script':script,'historical_path':m['bag'],'resolved_path':p,'cloud_read':True})
print(json.dumps(results,indent=2))
