from collections import Counter
from itertools import product
from time import perf_counter
from pathlib import Path
import csv,json
P=Path(__file__).parent
# D18 R02 exact ring Z[phi] and source rules, copied as documented.
U=((0,1),(1,0),(1,1))
def add(x,y):return (x[0]+y[0],x[1]+y[1])
def mul(x,y):
 a,b=x;c,d=y;return a*c+b*d,a*d+b*c+b*d
def step(s,j,M=None):
 x,c=s;u=U[c];y=add(x,u) if j==0 else mul(x,u) if j==1 else add(mul(x,x),u)
 if M:y=tuple(v%M for v in y)
 a,b=y;return y,(c+j+1+(a*a+a*b-b*b)%2)%3
def evolve(s,n,mode,M=None):
 calls=0
 if mode=='paths':
  d=[s]
  for _ in range(n):calls+=3*len(d);d=[step(x,j) for x in d for j in range(3)]
  return Counter(d),calls
 d=Counter({s:1})
 for _ in range(n):
  e=Counter();calls+=3*len(d)
  for x,k in d.items():
   for j in range(3):e[step(x,j,M)]+=k
  d=e
 return d,calls
def project(d,m):
 e=Counter()
 for (x,c),k in d.items():e[(tuple(v%m for v in x),c) if m else (x,c)]+=k
 return e
rows=[]
for n,s,m in product([5,7,9],[(U[0],0),(U[1],1),(U[2],2)],[None,2,3,4,8]):
 ref=None
 for mode in ['paths','merged','selected']:
  t=perf_counter();M=(m if m%2==0 else 2*m) if m and mode=='selected' else None
  d,c=evolve(s,n,'paths' if mode=='paths' else 'merged',M);out=project(d,m);elapsed=perf_counter()-t
  if ref is None:ref=out
  assert out==ref and sum(out.values())==3**n
  rows.append(dict(depth=n,start=str(s),query=m or 'exact',mode=mode,calls=c,ms=elapsed*1000,states=len(d),output=len(out),correct=True))
# Coupled layer: independence is a semantic condition, not inferred from equality of samples.
pairs=[]
for n,c0,coupled,shared in product([2,3,4],range(3),[False,True],[False,True]):
 s=(U[0],c0);r=(U[1],c0)
 def joint():
  d=Counter({(s,r):1});calls=0
  for _ in range(n):
   e=Counter()
   for ((x,c),(y,k)),w in d.items():
    for i,j in ([(i,(i+1)%3) for i in range(3)] if shared else product(range(3),repeat=2)):
     (X,C),(Y,K)=step((x,c),i),step((y,k),j);calls+=2
     if coupled:
      X,Y=add(X,y),add(Y,x);a,b=X;f,g=Y;C=K=(c+i+1+(a*a+a*b-b*b)%2+(f*f+f*g-g*g)%2)%3
     e[((X,C),(Y,K))]+=w
   d=e
  return d,calls
 t=perf_counter();d,base=joint();bt=perf_counter()-t
 t=perf_counter()
 if not coupled and not shared:
  A,a=evolve(s,n,'merged');B,b=evolve(r,n,'merged');out=Counter({(x,y):u*v for x,u in A.items() for y,v in B.items()});cost=a+b;combine=len(out);method='factor'
 else:out,cost=joint();combine=0;method='joint'
 dt=perf_counter()-t;assert out==d
 pairs.append(dict(depth=n,c=c0,coupled=coupled,shared=shared,method=method,baseline=base,selected=cost,combine=combine,baseline_ms=bt*1000,selected_ms=dt*1000,states=len(out),correct=True))
for name,data in [('single',rows),('coupled',pairs)]:
 with (P/(name+'.csv')).open('w') as f:w=csv.DictWriter(f,fieldnames=data[0]);w.writeheader();w.writerows(data)
for m in ['exact',2,3,4,8]:
 print(m,[(k,sum(r['calls'] for r in rows if r['query']==m and r['mode']==k),round(sum(r['ms'] for r in rows if r['query']==m and r['mode']==k),2)) for k in ['paths','merged','selected']])
for c,s in product([False,True],repeat=2):
 a=[r for r in pairs if r['coupled']==c and r['shared']==s];print(c,s,[(k,round(sum(r[k] for r in a),2)) for k in ['baseline','selected','combine','baseline_ms','selected_ms']])
print('checks',len(rows),len(pairs))
