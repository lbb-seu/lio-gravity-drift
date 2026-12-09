import requests, concurrent.futures, pathlib
from html.parser import HTMLParser
ids='2604.14421 2310.01235 2203.03749 2603.16273 2304.12577 2503.06891 2109.07082 2405.01316 2409.06948 2511.09142 2507.04311 2506.21077 2410.08935 2209.08854 2602.06380 2209.08810 2205.12595 2609.13675 2401.09101 2211.03900 2601.12377 2406.01195 2511.13985 2604.01720'.split()
class Text(HTMLParser):
 def __init__(self): super().__init__(); self.out=[]
 def handle_data(self,d):
  if d.strip(): self.out.append(d.strip())
def fetch(x):
 i,id=x; p=pathlib.Path(f'work/dataset-audit/{i:02d}_{id}.txt')
 try:
  r=requests.get('https://arxiv.org/html/'+id,proxies={'http':'http://172.18.0.2:7890','https':'http://172.18.0.2:7890'},timeout=50)
  if r.status_code!=200:return (i,r.status_code)
  h=Text();h.feed(r.text);p.write_text('\n'.join(h.out));return(i,len(r.content))
 except Exception as e:return(i,str(e))
with concurrent.futures.ThreadPoolExecutor(max_workers=6) as pool:
 for v in pool.map(fetch,enumerate(ids,1)):print(v,flush=True)
