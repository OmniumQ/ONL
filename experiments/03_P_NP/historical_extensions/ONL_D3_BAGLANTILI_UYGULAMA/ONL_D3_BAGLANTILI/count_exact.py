import numpy as np,itertools,time,json,csv,math
from pathlib import Path
from prior import count
P=Path(__file__).parent

def bucket(F,n,cap=18):
 # All factors integer counts; at most 2**n with n<=42. Tensor axes use ascending variables.
 fs=[];V=set(range(1,n+1));start=time.perf_counter();peak=1;entries=0;steps=0;w=0;ans=None;status='OK'
 for c in F:
  scope=tuple(sorted(map(abs,c)));a=np.ones((2,)*len(scope),dtype=np.uint64);d={abs(l):int(l<0) for l in c};a[tuple(d[v] for v in scope)]=0;fs.append((scope,a))
 while V:
  G={v:set() for v in V}
  for sc,_ in fs:
   for a,b in itertools.combinations(sc,2):G[a].add(b);G[b].add(a)
  v=min(V,key=lambda x:(sum(b not in G[a] for a,b in itertools.combinations(G[x],2)),len(G[x]),x))
  B=[(sc,a) for sc,a in fs if v in sc];U=tuple(sorted({v}|{u for sc,_ in B for u in sc}));w=max(w,len(U)-1)
  if len(U)-1>cap:status='WIDTH_LIMIT';break
  prod=np.ones((2,)*len(U),dtype=np.uint64);peak=max(peak,prod.size);entries+=prod.size
  for sc,a in B:
   prod*=a.reshape(tuple(2 if u in sc else 1 for u in U));entries+=prod.size
  a=prod.sum(axis=U.index(v),dtype=np.uint64);entries+=prod.size;steps+=1
  fs=[(sc,z) for sc,z in fs if v not in sc];fs.append((tuple(u for u in U if u!=v),a));V.remove(v)
  if not a.any():ans=0;break
 if status=='OK' and ans is None:ans=math.prod(int(a) for sc,a in fs)
 return dict(status=status,count=ans,seconds=time.perf_counter()-start,steps=steps,max_bucket_width=w,peak_entries=peak,entry_work=entries)

if __name__=='__main__':
 cases=json.loads((P/'instances.json').read_text());rows=[]
 for i,c in enumerate(cases):
  F=tuple(tuple(x) for x in c['F']);n=c['n'];ref=c['reference'];a=bucket(F,n);assert a['status']!='OK' or a['count']==ref,(i,a,ref)
  rows.append(dict(i=i,family=c['family'],n=n,reference=ref,method='bucket',**a))
  for mode in ('structural_cached','onl_cached'):
   b=count(F,n,mode);assert b['status']!='OK' or b['count']==ref
   rows.append(dict(i=i,family=c['family'],n=n,reference=ref,method=mode,**b))
  print(i,n,ref,a['status'],a['max_bucket_width'],[r['status'] for r in rows[-2:]],flush=True)
 cols=list(dict.fromkeys(k for r in rows for k in r));
 with (P/'count.csv').open('w',newline='') as f:
  w=csv.DictWriter(f,fieldnames=cols);w.writeheader();w.writerows(rows)
