from pathlib import Path
P=Path(__file__).parent
ns={'__file__':str(P/'experiment.py')};exec((P/'experiment.py').read_text().split('rows=[]; graphs=[]')[0],ns)
from collections import Counter
from itertools import product
from time import perf_counter
import csv
build,partition,evolve=map(ns.get,['build','partition','evolve']);U=ns['U'];step=ns['step']
# CRT representation: F4 residue and evaluation at double root t=3 in F5.
def enc(s):
 (a,b),c=s;return (a%2,b%2,(a+3*b)%5,c)
def nxt(s,j):
 a,b,r,c=s;u,v=U[c];w=(u+3*v)%5
 A,B = ((a+u,b+v) if j==0 else (a*u+b*v,a*v+b*u+b*v) if j==1 else (a*a+b*b+u,2*a*b+b*b+v))
 A%=2;B%=2;R=(r+w if j==0 else r*w if j==1 else r*r+w)%5
 return A,B,R,(c+j+1+int(bool(A or B)))%3
states,edges,obs,starts=build(5);obs=[((a*a+a*b-b*b)%5,c) for (a,b),c in states];p,ee,oo,_,_=partition(edges,obs)
assert len(set(map(enc,states)))==60
assert all(enc(step(s,j,10))==nxt(enc(s),j) for s in states for j in range(3))
assert all(obs[i]==(enc(s)[2]**2%5,s[1]) for i,s in enumerate(states))
# Check exact equivalence to discovered partition in both directions.
assert len(set((p[i],enc(s)) for i,s in enumerate(states)))==60
rows=[]
for n,k in product([5,9,16,32,64,128],[0,4,8]):
 t=perf_counter();ref,ca=evolve(edges,obs,starts[k],n);bt=(perf_counter()-t)*1000
 d={enc(states[starts[k]]):1};cb=0;t=perf_counter()
 for _ in range(n):
  f={}
  for s,w in d.items():
   for j in range(3):
    z=nxt(s,j);f[z]=f.get(z,0)+w;cb+=1
  d=f
 out=Counter()
 for (a,b,r,c),w in d.items():out[r*r%5,c]+=w
 dt=(perf_counter()-t)*1000
 q,cq=evolve(ee,oo,p[starts[k]],n);assert out==ref==q and cb==cq
 rows.append(dict(depth=n,start=k,full_edges=ca,direct_edges=cb,quotient_edges=cq,full_ms=bt,direct_ms=dt,correct=True))
with (P/'mod5.csv').open('w') as f:w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
print('mod5',len(rows),*[sum(r[k] for r in rows) for k in ['full_edges','direct_edges','quotient_edges','full_ms','direct_ms']])
print('original depths',*[sum(r[k] for r in rows if r['depth']<=32) for k in ['full_edges','direct_edges']])
