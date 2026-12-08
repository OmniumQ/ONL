import random,time,statistics,csv,math,hashlib,heapq,bisect,sys,platform,json
from collections import defaultdict,Counter
from itertools import groupby,product
from pathlib import Path
P=Path(__file__).parent; rng=random.Random(20261207)
def timing(fn,reps=5):
 fn(); ts=[]
 for _ in range(reps):
  t=time.perf_counter_ns(); out=fn(); ts.append((time.perf_counter_ns()-t)/1e6)
 return out,statistics.median(ts)
def write(name,rows):
 with (P/name).open('w',newline='') as f:
  w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
def secondary(r,c):
 if not c:return r[1]
 x=r[1].to_bytes(8,'little')
 for _ in range(c):x=hashlib.sha256(x).digest()
 return x
def eager(a,c):return sorted(a,key=lambda r:(r[0],secondary(r,c)))
def grouped(a,c):
 g=defaultdict(list)
 for r in a:g[r[0]].append(r)
 out=[]
 for k in sorted(g):
  b=g[k]
  if len(b)>1:b.sort(key=lambda r:secondary(r,c))
  out.extend(b)
 return out
def runs(a,c):
 out=[]
 for _,it in groupby(sorted(a,key=lambda r:r[0]),key=lambda r:r[0]):
  b=list(it)
  if len(b)>1:b.sort(key=lambda r:secondary(r,c))
  out.extend(b)
 return out
def adaptive(a,c):return eager(a,c) if c==0 else grouped(a,c)
rows=[]
for n in (2000,20000):
 for pat in ('unique','sparse_ties','uniform_many','all_equal','already_sorted'):
  keys=list(range(n)) if pat in ('unique','already_sorted') else ([i//2 if i<n//5 else i for i in range(n)] if pat=='sparse_ties' else ([rng.randrange(64) for _ in range(n)] if pat=='uniform_many' else [0]*n))
  if pat!='already_sorted':rng.shuffle(keys)
  a=[(k,rng.randrange(2**48),i) for i,k in enumerate(keys)];cnt=Counter(keys);m=sum(v for v in cnt.values() if v>1)
  for c in (0,8):
   ref,t0=timing(lambda:eager(a,c));g,t1=timing(lambda:grouped(a,c));r,t2=timing(lambda:runs(a,c));ad,t3=timing(lambda:adaptive(a,c));assert ref==g==r==ad
   rows.append(dict(n=n,pattern=pat,hash_rounds=c,distinct=len(cnt),secondary_eager=n,secondary_group=m,baseline_ms=t0,group_ms=t1,runs_ms=t2,adaptive_ms=t3,group_speedup=t0/t1,adaptive_speedup=t0/t3))
write('sorting.csv',rows)
checks=0
for n in range(7):
 for tup in product([(0,0),(0,1),(1,0),(1,1)],repeat=n):
  a=[(*v,i) for i,v in enumerate(tup)];assert eager(a,0)==grouped(a,0)==runs(a,0);checks+=1
sr=[]
for n in (2000,20000):
 a=[(i//1024,i%1024,i) for i in range(n)];ordered=sorted(a);keys=[r[:2] for r in ordered];idx={r[:2]:r[2] for r in a}
 queries=[(w//1024,w%1024) for w in (rng.randrange(n+1000) for _ in range(10000))]
 def bsearch(q):
  k=bisect.bisect_left(keys,q);return ordered[k][2] if k<len(keys) and keys[k]==q else None
 ref,t0=timing(lambda:[bsearch(q) for q in queries]);out,t1=timing(lambda:[idx.get(q) for q in queries]);assert ref==out
 _,tb=timing(lambda:{r[:2]:r[2] for r in a});_,ts=timing(lambda:(lambda z:(z,[r[:2] for r in z]))(sorted(a)))
 naive={r[1]:r[2] for r in a};wrong=sum(naive.get(q[1])!=x for q,x in zip(queries,ref))
 sr.append(dict(n=n,queries=len(queries),wrong_mod_only=wrong,bisect_ms=t0,hash_ms=t1,hash_build_ms=tb,sorted_build_ms=ts,speedup=t0/t1))
write('search.csv',sr)
def dijkstra(adj,s):
 d=[math.inf]*len(adj);d[s]=0;q=[(0,s)];visits=0
 while q:
  x,u=heapq.heappop(q)
  if x!=d[u]:continue
  for v,w in adj[u]:
   visits+=1;y=x+w
   if y<d[v]:d[v]=y;heapq.heappush(q,(y,v))
 return d,visits
def compress(adj):
 out=[]
 for edges in adj:
  m={}
  for v,w in edges:m[v]=min(m.get(v,math.inf),w)
  out.append(list(m.items()))
 return out
gr=[]
for mult in (1,4,16,64):
 n=300;adj=[[] for _ in range(n)]
 for u in range(n):
  vs=[(u+1)%n]+rng.sample([v for v in range(n) if v not in (u,(u+1)%n)],9)
  for v in vs:
   for j in range(mult):adj[u].append((v,rng.randrange(30)))
 comp,tb=timing(lambda:compress(adj));sources=list(range(0,n,15));ref,t0=timing(lambda:[dijkstra(adj,s) for s in sources],3);out,t1=timing(lambda:[dijkstra(comp,s) for s in sources],3);assert all(a[0]==b[0] for a,b in zip(ref,out))
 gr.append(dict(vertices=n,parallel=mult,queries=len(sources),edges=sum(map(len,adj)),compressed_edges=sum(map(len,comp)),relax_full=sum(a[1] for a in ref),relax_reduced=sum(b[1] for b in out),baseline_ms=t0,reduced_ms=t1,build_ms=tb,speedup=t0/(t1+tb)))
write('graph.csv',gr)
def dense(items,W):
 d=[(0,0)]*(W+1);count=0
 for i,(w,v) in enumerate(items):
  for j in range(W,w-1,-1):
   val,mask=d[j-w];cand=(val+v,mask|(1<<i));count+=1
   if cand[0]>d[j][0]:d[j]=cand
 return d[W],count
def sparse(items,W):
 d={0:(0,0)};count=0
 for i,(w,v) in enumerate(items):
  new=d.copy()
  for j,(val,mask) in d.items():
   if j+w<=W:
    count+=1;cand=(val+v,mask|(1<<i))
    if cand[0]>new.get(j+w,(-1,0))[0]:new[j+w]=cand
  best=-1;d={}
  for j in sorted(new):
   if new[j][0]>best:d[j]=new[j];best=new[j][0]
 return max(d.values(),key=lambda z:z[0]),count
def valid(items,W,z):
 value,mask=z;return sum(w for i,(w,v) in enumerate(items) if mask>>i&1)<=W and sum(v for i,(w,v) in enumerate(items) if mask>>i&1)==value
kr=[]
for W in (500,5000):
 for pat in ('random','coarse','dense_frontier'):
  items=[(rng.randrange(1,101),rng.randrange(1,101)) for _ in range(60)] if pat=='random' else ([(rng.randrange(1,11)*50,rng.randrange(0,101)) for _ in range(60)] if pat=='coarse' else [(i,i) for i in range(1,61)])
  ref,t0=timing(lambda:dense(items,W),3);out,t1=timing(lambda:sparse(items,W),3);assert ref[0][0]==out[0][0] and valid(items,W,out[0]) and valid(items,W,ref[0])
  kr.append(dict(capacity=W,pattern=pat,items=len(items),optimal=out[0][0],dense_updates=ref[1],sparse_updates=out[1],dense_ms=t0,sparse_ms=t1,speedup=t0/t1))
write('knapsack.csv',kr)
z=[[(1,0),(2,5)],[(2,1)],[]];assert dijkstra(z,0)[0]==[0,0,1];assert dijkstra([[(v,w) for v,w in e if w] for e in z],0)[0]==[0,math.inf,5]
assert dense([(0,7),(2,3)],2)[0][0]==sparse([(0,7),(2,3)],2)[0][0]==10
# Explicit null vs zero vs unknown sort policy, not a total ordering intrinsic to ONL.
a=[('known',0,0),('unknown',None,1),('known',-1,2),('null_source',0,3),('known',0,4)]
assert [x[2] for x in sorted(a,key=lambda x:(x[0]!='known',x[1] if x[1] is not None else 0,x[2]))]==[2,0,4,1,3]
sumry=dict(python=sys.version,platform=platform.platform(),seed=20261207,exhaustive_sort_inputs=checks,sort_cases=len(rows),search_cases=len(sr),graph_cases=len(gr),knapsack_cases=len(kr))
(P/'summary.json').write_text(json.dumps(sumry,indent=2));print(sumry)
