import sys,pathlib,time,json,csv,statistics,collections,math
P=pathlib.Path(__file__).parent;R=P.parent/'ONL_SETH_D13_R01_20261211';sys.path.insert(0,str(R));import run
from run import canon,source,INIT,move,plus
# Actual separate component solves and count/weight/parity product. No channel combination claim.
def factor(f,n):
 p=list(range(n+1))
 def root(v):
  while p[v]!=v:v=p[v]
  return v
 for c in f:
  a=abs(c[0]);
  for l in c[1:]:p[root(abs(l))]=root(a)
 co=collections.defaultdict(list)
 for v in range(1,n+1):co[root(v)].append(v)
 fs=collections.defaultdict(list)
 for c in f:fs[root(abs(c[0]))].append(c)
 C,W,D=1,0,1;peak=0;tr=0;wit=0
 for k,vs in co.items():
  remap={v:i+1 for i,v in enumerate(vs)};g=canon([tuple(remap[abs(l)]*(1 if l>0 else -1) for l in c) for c in fs[k]])
  z,seq,logs,m=source(g,len(vs),False)
  if z is None:raise ValueError('cap')
  c,w,d=z[:3];C,W,D=C*c,W*c+C*w,D*d;peak=max(peak,m['peak']);tr+=m['transitions'];
  if c:
   q=int(m['witness']);wit|=sum(((q>>i)&1)<<(v-1) for i,v in enumerate(vs))
 return C,W,D,peak,tr,wit,len(co)
# Standard frontier DP for fixed natural order, full R01 six-int payload and witness.
# Clause checked when last variable assigned; no residual literal copy. Precompute future relevance.
def frontier(f,n):
 end=[[] for _ in range(n+1)];last=[0]*(n+1)
 for c in f:
  m=max(map(abs,c));pm=sum(1<<(l-1) for l in c if l>0);nm=sum(1<<(-l-1) for l in c if l<0);end[m].append((pm,nm))
  for l in c:last[abs(l)]=max(last[abs(l)],m)
 state={0:(INIT,0)};mask=0;drop=collections.defaultdict(int)
 for i,j in enumerate(last):
  if i:drop[j]|=1<<(i-1)
 peak=1;tr=0;work=0
 for v in range(1,n+1):
  k=1<<(v-1)
  if last[v]>v:mask|=k
  out={}
  for a,(z,w) in state.items():
   for b in (0,1):
    tr+=1;u=a|(k if b else 0);ok=True
    for pm,nm in end[v]:
     work+=1
     if not ((u&pm)|(~u&nm)):ok=False;break
    if not ok:continue
    key=u&(mask&~drop[v]);y=move(z,b);wit=w|(k if b else 0)
    if key in out:old,ow=out[key];out[key]=(plus(old,y),ow)
    else:out[key]=(y,wit)
  mask&=~drop[v];state=out;peak=max(peak,len(state))
 z,w=state.get((),((0,)*6,0)) if False else state.get(0,((0,)*6,0));return z,w,peak,tr,work
rows=[]
for x in json.load(open(R/'inputs.json')):
 if not x['id'].startswith(('disjoint_3sat','matching_equalities')):continue
 f=tuple(map(tuple,x['clauses']));n=x['n'];v=[]
 for i in range(3):
  t=time.perf_counter();r=factor(f,n);v.append((time.perf_counter()-t)*1000)
 assert r[0]==x['expected'] and all(any(bool(r[5]>>(abs(l)-1)&1)==(l>0) for l in c) for c in f)
 rows.append(dict(id=x['id'],n=n,count=r[0],weight_sum=r[1],signed_parity=r[2],peak=r[3],transitions=r[4],components=r[6],median_ms=statistics.median(v),witness=r[5]))
with open(P/'component_product.csv','w') as f:w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
rs=[]
for n in [32,64,128,256,512,1024]:
 f=canon([(-i,i+1) for i in range(1,n)]);t1=[];t2=[]
 for _ in range(3):
  t=time.perf_counter();z,seq,logs,m=source(f,n);t1.append((time.perf_counter()-t)*1000)
  t=time.perf_counter();a,w,p,tr,work=frontier(f,n);t2.append((time.perf_counter()-t)*1000)
 assert z==a and z[0]==n+1
 rs.append(dict(n=n,count=z[0],old_peak=m['peak'],frontier_peak=p,old_transitions=m['transitions'],frontier_transitions=tr,old_residual_literal_sum=sum(l['residual_literals'] for l in logs),frontier_clause_checks=work,old_median_ms=statistics.median(t1),frontier_median_ms=statistics.median(t2)))
with open(P/'chain_profile.csv','w') as f:w=csv.DictWriter(f,fieldnames=list(rs[0]));w.writeheader();w.writerows(rs)
print('component count',len(rows),rows[-1]);print('chain',rs)
