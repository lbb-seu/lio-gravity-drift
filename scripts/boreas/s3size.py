#!/usr/bin/env python3
# Sum object sizes per sub-folder for Boreas S3 sequences (public bucket, ListObjectsV2).
import sys, urllib.request, urllib.parse, re, json
B="https://boreas.s3.amazonaws.com/"
def listall(prefix):
    tok=None; out=[]
    while True:
        q={"list-type":"2","prefix":prefix,"max-keys":"1000"}
        if tok: q["continuation-token"]=tok
        x=urllib.request.urlopen(B+"?"+urllib.parse.urlencode(q),timeout=60).read().decode()
        out+= [(k,int(s)) for k,s in re.findall(r"<Key>([^<]*)</Key>.*?<Size>(\d+)</Size>",x,re.S)]
        m=re.search(r"<NextContinuationToken>([^<]*)</NextContinuationToken>",x)
        if not m: return out
        tok=m.group(1)
res={}
for seq in sys.argv[1:]:
    objs=listall(seq+"/")
    agg={}
    for k,s in objs:
        sub=k.split("/")[1] if k.count("/")>=2 else "(root)"
        a=agg.setdefault(sub,[0,0]); a[0]+=1; a[1]+=s
    res[seq]={k:(v[0],round(v[1]/2**30,2)) for k,v in agg.items()}
    print(seq, json.dumps(res[seq]), flush=True)
