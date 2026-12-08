from r10 import *
# Safe scalar decision quotient: minimum energy over eliminated variables.
def mindp(n,C):
 fs=[];left=set(range(n));rows=0;maxw=0;ops=0;logs=[]
 for c in C:
  sc=tuple(sorted({abs(l)-1 for l in c}));tab={}
  for a in I.product((0,1),repeat=len(sc)):
   d=dict(zip(sc,a));tab[a]=int(not any(d[abs(l)-1]==int(l>0) for l in c))
  fs.append((sc,tab))
 for v in left:fs.append(((v,),{(0,):0,(1,):0}))
 while left:
  v=min(left,key=lambda v:(len(set().union(*(s for s,t in fs if v in s))),v));bucket=[f for f in fs if v in f[0]];fs=[f for f in fs if v not in f[0]];sc=tuple(sorted(set().union(*(s for s,t in bucket))-{v}));w=len(sc);maxw=max(maxw,w)
  if w>11:return None,maxw,rows,ops,None
  out={};log={}
  for a in I.product((0,1),repeat=w):
   d=dict(zip(sc,a));vals=[]
   for b in (0,1):
    d[v]=b;vals.append(sum(t[tuple(d[u] for u in s)] for s,t in bucket));rows+=1;ops+=len(bucket)
   out[a]=min(vals);log[a]=int(vals[1]<vals[0])
  logs.append((v,sc,log));fs.append((sc,out));left.remove(v)
 d={}
 for v,sc,log in reversed(logs):d[v]=log[tuple(d[u] for u in sc)]
 return sum(t[()] for s,t in fs),maxw,rows,ops,[d[v] for v in range(n)]
rows=[];old={r['name']:r for r in csv.DictReader((P/'cases.csv').open())}
for c in json.loads((P/'inputs.json').read_text()):
 n,C,name=c['n'],c['clauses'],c['name'];s=time.perf_counter();e,w,r,o,x=mindp(n,C);elapsed=time.perf_counter()-s;assert e==int(old[name]['min_energy'])==energy(x,C)
 rows.append(dict(name=name,n=n,energy=e,width=w,branch_rows=r,scalar_addends=o,seconds=elapsed))
write('decision_comparison.csv',rows)
# Measure width alone, without materializing exponential tables, for larger random instances.
def width(n,C):
 adj=[set() for _ in range(n)]
 for c in C:
  v={abs(l)-1 for l in c}
  for i in v:adj[i]|=v-{i}
 left=set(range(n));w=0
 while left:
  v=min(left,key=lambda v:(len(adj[v]&left),v));ns=adj[v]&left;w=max(w,len(ns));left.remove(v)
  for u in ns:adj[u]|=ns-{u};adj[u].discard(v)
 return w
stress=[]
for n in (16,24,32,48,64):
 for j in range(6):
  C=[tuple((v+1)*rng.choice((-1,1)) for v in rng.sample(range(n),3)) for _ in range(round(4.26*n))];w=width(n,C);stress.append(dict(n=n,trial=j,width=w,table_rows=2**w))
write('width_stress.csv',stress)
print('minplus addends',sum(x['scalar_addends'] for x in rows),'rows',sum(x['branch_rows'] for x in rows))
for n in (16,24,32,48,64):
 a=[x['width'] for x in stress if x['n']==n];print(n,min(a),max(a),np.median(a))
