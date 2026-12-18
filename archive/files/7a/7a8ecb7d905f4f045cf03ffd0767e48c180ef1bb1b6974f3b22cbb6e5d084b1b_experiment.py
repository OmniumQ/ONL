from collections import Counter
from itertools import product
import csv, math, json
from pathlib import Path
P=Path(__file__).parent
# a+b*t, t²=p*t+q; identical source protocol for all rings
rows=[]; coupled=[]
for p,q in [(1,1),(0,2),(0,3),(2,1),(3,1),(-1,1),(1,2),(0,5),(0,-1)]:
 def add(x,y): return x[0]+y[0],x[1]+y[1]
 def mul(x,y):
  a,b=x;c,d=y;return a*c+q*b*d,a*d+b*c+p*b*d
 u=[(0,1),(1,0),(1,1)]
 def G(x,c,b): return add(x,u[c]) if b==0 else mul(x,u[c]) if b==1 else add(mul(x,x),u[c])
 def step(s,b):
  x,c=s;y=G(x,c,b);return y,(c+b+1+sum(z%2 for z in y))%3
 def marginal(d):
  a=Counter()
  for (x,c),n in d.items():a[x]+=n
  return a
 for initial in [(0,1),(1,1),(1,0)]:
  for c0 in range(3):
   d=Counter({(initial,c0):1});loss=d.copy();calls=0
   for depth in range(1,8):
    calls+=3*len(d);e=Counter();f=Counter()
    for s,n in d.items():
     for b in range(3):e[step(s,b)]+=n
    for s,n in loss.items():
     for b in range(3):f[step(s,b)]+=n
    by={}
    for (x,c),n in f.items():by.setdefault(x,[]).append((n,c))
    loss=Counter({(x,max(v,key=lambda z:(z[0],-z[1]))[1]):sum(n for n,c in v) for x,v in by.items()});d=e
   brute=Counter()
   for seq in product(range(3),repeat=7):
    s=(initial,c0)
    for b in seq:s=step(s,b)
    brute[s]+=1
   assert brute==d
   a=marginal(d);b=marginal(loss);tv=sum(abs(a[x]-b[x]) for x in a.keys()|b.keys())/(2*3**7)
   rows.append(dict(p=p,q=q,start=str(initial),c=c0,paths=3**7,states=len(d),values=len(a),calls=calls,full_calls=(3**8-3)//2,tv=tv))
 for c0 in range(3):
  d=Counter({((0,1),(1,0),c0):1});calls=0
  for depth in range(5):
   e=Counter();calls+=6*len(d)
   for (x,y,c),n in d.items():
    for b in range(3):
     X=add(G(x,c,b),y);Y=add(G(y,c,(b+1)%3),x);C=(c+b+1+sum(z%2 for z in X+Y))%3;e[X,Y,C]+=n
   d=e
  joint=Counter();a=Counter();b=Counter()
  for (x,y,c),n in d.items():joint[x,y]+=n;a[x]+=n;b[y]+=n
  N=3**5;tv=1-sum(min(n/N,a[x]*b[y]/N**2) for (x,y),n in joint.items());assert sum(d.values())==N
  coupled.append(dict(p=p,q=q,c=c0,paths=N,states=len(d),calls=calls,tv_independent=tv))
for name,data in [('single',rows),('coupled',coupled)]:
 with (P/(name+'.csv')).open('w') as f:w=csv.DictWriter(f,fieldnames=data[0]);w.writeheader();w.writerows(data)
for p,q in dict.fromkeys((r['p'],r['q']) for r in rows):
 a=[r for r in rows if (r['p'],r['q'])==(p,q)];b=[r for r in coupled if (r['p'],r['q'])==(p,q)];print(p,q,sum(r['calls'] for r in a),sum(r['states'] for r in a),round(sum(r['tv'] for r in a)/len(a),5),round(sum(r['tv_independent'] for r in b)/len(b),5))
