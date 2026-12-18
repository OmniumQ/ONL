from collections import Counter,deque
from itertools import product
from pathlib import Path
from time import perf_counter
import csv, math, statistics, hashlib
P=Path(__file__).parent
# Exact archived R01 primitives, read without executing original experiment.
src=P/'R01_reference.py'
ns={'__file__':str(src)};exec(src.read_text().split('rows=[]')[0],ns)
step=ns['step']; U=ns['U']
# source state graph, output observation and weighted future-equivalence refinement

def build(m):
 M=math.lcm(m,2); starts=[(u,c) for u,c in product(U,range(3))]; starts=[(tuple(v%M for v in x),c) for x,c in starts]
 states=list(dict.fromkeys(starts)); idx={s:i for i,s in enumerate(states)}; edges=[]
 for s in states:
  e=[]
  for j in range(3):
   t=step(s,j,M)
   if t not in idx:idx[t]=len(states);states.append(t)
   e.append(idx[t])
  edges.append(e)
 obs=[(tuple(v%m for v in x),c) for x,c in states]
 return states,edges,obs,[idx[s] for s in starts]
def partition(edges,obs):
 def ids(keys):
  d={};return [d.setdefault(k,len(d)) for k in keys]
 p=ids(obs); rounds=0;work=0
 while True:
  q=ids([(p[i],tuple(sorted(p[j] for j in e))) for i,e in enumerate(edges)]); rounds+=1;work+=3*len(edges)
  if q==p:break
  p=q
 reps={v:i for i,v in enumerate(p)}; ee=[[p[j] for j in edges[i]] for v,i in sorted(reps.items())];oo=[obs[i] for v,i in sorted(reps.items())]
 assert all(obs[i]==oo[p[i]] and Counter(p[j] for j in e)==Counter(ee[p[i]]) for i,e in enumerate(edges))
 return p,ee,oo,rounds,work

def evolve(edges,obs,s,n):
 d={s:1};cost=0
 for _ in range(n):
  f={}
  for i,w in d.items():
   for j in edges[i]:f[j]=f.get(j,0)+w;cost+=1
  d=f
 out=Counter()
 for i,w in d.items():out[obs[i]]+=w
 return out,cost
rows=[]; graphs=[]
for m in [2,3,4,5,6,7,8,9,11,13,16,17,19,23,32]:
 t=perf_counter();s,e,o,starts=build(m);build_ms=(perf_counter()-t)*1000
 t=perf_counter();p,ee,oo,rounds,work=partition(e,o);prep=(perf_counter()-t)*1000
 graphs.append(dict(mod=m,states=len(s),classes=len(ee),rounds=rounds,refine_edges=work,build_ms=build_ms,refine_ms=prep))
 for n in [5,9,16,32]:
  for k in [0,4,8]:
   a,ca=evolve(e,o,starts[k],n);b,cb=evolve(ee,oo,p[starts[k]],n);assert a==b and sum(a.values())==3**n
   rows.append(dict(mod=m,depth=n,start=k,baseline_edges=ca,quotient_edges=cb,correct=True))
 print(graphs[-1],flush=True)
for name,data in [('graphs',graphs),('checks',rows)]:
 with (P/(name+'.csv')).open('w') as f:w=csv.DictWriter(f,fieldnames=data[0]);w.writeheader();w.writerows(data)
print('TOTAL',len(rows),sum(r['baseline_edges'] for r in rows),sum(r['quotient_edges'] for r in rows))
