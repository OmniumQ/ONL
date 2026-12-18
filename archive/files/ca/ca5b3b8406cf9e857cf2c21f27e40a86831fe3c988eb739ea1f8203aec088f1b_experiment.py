from collections import Counter,defaultdict
import csv,json,random,time,math,sys
from pathlib import Path
import numpy as np
sys.setrecursionlimit(5000)
P=Path(__file__).parent
def norm(F):return tuple(sorted({tuple(sorted(set(c))) for c in F if not any(-l in c for l in c)}))
def vs(F):return {abs(l) for c in F for l in c}
def restrict(F,l):return norm(tuple(x for x in c if x!=-l) for c in F if l not in c)
def canon(F):
 d={v:i+1 for i,v in enumerate(sorted(vs(F)))}
 return norm(tuple(d[abs(l)] if l>0 else -d[abs(l)] for l in c) for c in F)
def split(F):
 adj=defaultdict(set)
 for c in F:
  V=set(map(abs,c))
  for v in V:adj[v].update(V)
 comp={}
 for v in adj:
  if v in comp:continue
  q=[v];comp[v]=v
  while q:
   for u in adj[q.pop()]:
    if u not in comp:comp[u]=v;q.append(u)
 groups=defaultdict(list)
 for c in F:groups[comp[abs(c[0])]].append(c)
 return [norm(g) for g in groups.values()]
class Solver:
 def __init__(self,mode):self.mode=mode;self.cache={};self.s=Counter()
 def solve(self,n,F):
  F=norm(F);return 2**(n-len(vs(F)))*self.count(F)
 def count(self,F):
  self.s['calls']+=1
  if self.s['calls']>200000:raise OverflowError
  if () in F:return 0
  if not F:return 1
  if self.mode=='source':F=canon(F)
  if F in self.cache:self.s['hits']+=1;return self.cache[F]
  self.s['expanded']+=1;V=vs(F);unit=next((c[0] for c in F if len(c)==1),None)
  if unit is not None:
   G=restrict(F,unit);self.s['restrictions']+=1;ans=2**(len(V-vs(G))-1)*self.count(G)
  else:
   groups=split(F) if self.mode=='source' else [F]
   if len(groups)>1:self.s['splits']+=1;ans=math.prod(self.count(g) for g in groups)
   else:
    freq=Counter(abs(l) for c in F for l in c);mid=(min(V)+max(V))/2
    v=min(V) if self.mode=='fixed' else min(V,key=lambda x:(-freq[x],abs(x-mid),x))
    ans=0
    for l in (v,-v):
     G=restrict(F,l);self.s['restrictions']+=1;ans+=2**(len(V-vs(G))-1)*self.count(G)
  self.cache[F]=ans;return ans

def brute(n,F):
 a=np.arange(1<<n,dtype=np.uint32);ok=np.ones(len(a),bool)
 for c in F:
  sat=np.zeros(len(a),bool)
  for l in c:sat|=((a>>(abs(l)-1))&1)==(l>0)
  ok&=sat
 return int(ok.sum())
rows=[];formulas=[]
def run(name,n,F,ref,kind,modes):
 r=dict(case=name,kind=kind,n=n,m=len(F),reference=ref);formulas.append(dict(case=name,n=n,clauses=F))
 for mode in ['fixed','dynamic','source']:
  s=Solver(mode);t=time.perf_counter();val='SKIP'
  if mode in modes:
   try:val=s.solve(n,F)
   except (OverflowError,RecursionError):val='CAP'
  r[mode+'_ms']=round((time.perf_counter()-t)*1000,4);r[mode+'_count']=val
  if isinstance(val,int):assert val==ref,(name,mode,val,ref)
  for k in ['calls','expanded','hits','restrictions','splits']:r[mode+'_'+k]=s.s[k]
 rows.append(r)
rng=random.Random(13122026);cases=[]
for n in [6,8,10,12,14]:
 for ratio in [2,4,5]:
  for k in range(5):
   F=[tuple(v*rng.choice((-1,1)) for v in rng.sample(range(1,n+1),3)) for _ in range(n*ratio)];cases.append((f'random_{n}_{ratio}_{k}',n,F))
for n in [8,12,16]:cases += [(f'contradiction_{n}',n,[(1,),(-1,)]),(f'free_{n}',n,[]),(f'chain_{n}',n,[(-i,i+1) for i in range(1,n)])]
hist={r['case']:r for r in csv.DictReader((P/'historical_sat.csv').open())}
for name,n,F in cases:
 ref=brute(n,F);assert ref==int(hist[name]['reference']);run(name,n,F,ref,'historical',('fixed','dynamic','source'))
print('84 historical done',flush=True)
rng=random.Random(171503)
for n in [16,18,20]:
 for ratio in [3,4]:
  for k in range(2):
   F=[tuple(v*rng.choice((-1,1)) for v in rng.sample(range(1,n+1),3)) for _ in range(n*ratio)];run(f'new_{n}_{ratio}_{k}',n,F,brute(n,F),'new',('fixed','dynamic','source'))
print('12 new done',flush=True)
for n in [24,48,96,192,384,768,1024]:
 for typ in ['disjoint','chain','contradiction']:
  F=[tuple(range(i,i+3)) for i in range(1,n-1,3)] if typ=='disjoint' else ([(-i,i+1) for i in range(1,n)] if typ=='chain' else [(1,),(-1,)])
  ref=7**(n//3)*2**(n%3) if typ=='disjoint' else n+1 if typ=='chain' else 0
  run(f'{typ}_{n}',n,F,ref,'structured',('source',) if n>96 else ('fixed','dynamic','source'))
with (P/'results.csv').open('w',newline='') as f:w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
(P/'formulas.json').write_text(json.dumps(formulas))
summary={}
for kind in ['historical','new','structured']:
 rr=[r for r in rows if r['kind']==kind];out={'cases':len(rr),'SAT':sum(r['reference']>0 for r in rr)}
 for m in ['fixed','dynamic','source']:
  a=[r for r in rr if isinstance(r[m+'_count'],int)];out[m]={'completed':len(a),**{k:sum(r[m+'_'+k] for r in a) for k in ['calls','expanded','restrictions','hits','splits','ms']}}
 summary[kind]=out
print(json.dumps(summary,indent=2));(P/'summary.json').write_text(json.dumps(summary,indent=2))
