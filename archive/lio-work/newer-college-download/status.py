import json,sys,urllib.request
port=int(sys.argv[1])
def rpc(method,params=[]):
 data=json.dumps({'jsonrpc':'2.0','id':1,'method':'aria2.'+method,'params':params}).encode()
 with urllib.request.urlopen(urllib.request.Request('http://127.0.0.1:'+str(port)+'/jsonrpc',data=data,headers={'Content-Type':'application/json'}),timeout=5) as r:return json.load(r)['result']
try:
 jobs=rpc('tellActive')+rpc('tellWaiting',[0,20])+rpc('tellStopped',[0,20])
 print(json.dumps({'stats':rpc('getGlobalStat'),'jobs':[{k:j.get(k) for k in ['gid','status','totalLength','completedLength','downloadSpeed','connections','errorCode','errorMessage','verifiedLength','verifyIntegrityPending']}|{'files':[{'path':f['path'],'completedLength':f['completedLength'],'length':f['length']} for f in j.get('files',[])]} for j in jobs]},indent=2))
except Exception as e:print(json.dumps({'error':str(e)}));sys.exit(1)
