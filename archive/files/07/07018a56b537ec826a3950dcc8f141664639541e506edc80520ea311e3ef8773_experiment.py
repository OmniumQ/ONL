from collections import Counter
from itertools import product
from pathlib import Path
import csv, math
P=Path(__file__).parent
# canonical basis (1,phi), alternate (1,phi-1), or (1,phi+k).
def add(x,y):return tuple(a+b for a,b in zip(x,y))
def mul(x,y):
 a,b=x;c,d=y;return a*c+b*d,a*d+b*c+b*d
U=[(0,1),(1,0),(1,1)]
def G(x,c,b):return add(x,U[c]) if b==0 else mul(x,U[c]) if b==1 else add(mul(x,x),U[c])
def encode(x,k):return x[0]-k*x[1],x[1]
def parity(x,k,mode):
 a,b=x
 if mode=='trace':return (2*a+b)%2
 if mode=='norm':return (a*a+a*b-b*b)%2
 return sum(v%2 for v in encode(x,k))
def step(s,b,k,mode):
 x,c=s;y=G(x,c,b);return y,(c+b+1+parity(y,k,mode))%3
def marginal(d):
 a=Counter()
 for (x,c),n in d.items():a[x]+=n
 return a
def tv(a,b,N):return sum(abs(a[x]-b[x]) for x in a.keys()|b.keys())/(2*N)
def run(k,mode,initial,c0):
 d=Counter({(initial,c0):1});loss=d.copy();calls=0;bits=0
 for depth in range(7):
  calls+=3*len(d);bits+=sum(sum(abs(z).bit_length()+1 for z in encode(x,k)) for x,c in d)
  e=Counter();f=Counter()
  for s,n in d.items():
   for b in range(3):e[step(s,b,k,mode)]+=n
  for s,n in loss.items():
   for b in range(3):f[step(s,b,k,mode)]+=n
  by={}
  for (x,c),n in f.items():by.setdefault(x,[]).append((n,c))
  loss=Counter({(x,max(v,key=lambda z:(z[0],-z[1]))[1]):sum(n for n,c in v) for x,v in by.items()});d=e
 return d,calls,bits,tv(marginal(d),marginal(loss),2187)
rows=[]; cache={}
for mode in ['local','trace','norm']:
 for k in [-2,-1,0,1,2]:
  for x in U:
   for c in range(3):
    d,calls,bits,loss=run(k,mode,x,c);key=(mode,x,c)
    if k==-2:cache[key]=d
    rows.append(dict(mode=mode,k=k,x=str(x),c=c,calls=calls,bits=bits,loss=loss,tv_basis=tv(d,cache[key],2187)))
# SRI/SIM exact chart: use physical canonical coefficients for parity, re-encode after every step, test alternative arithmetic directly.
checks=0
for k in range(-2,3):
 p=1+2*k;q=1-k-k*k
 for a,b,c,d in product(range(-3,4),repeat=4):
  x=(a,b);y=(c,d);A,B=encode(x,k);C,D=encode(y,k)
  assert (A*C+q*B*D,A*D+B*C+p*B*D)==encode(mul(x,y),k);checks+=1
# OMNL coupled vs uncoupled, shared driver vs independent driver. same initial/condition; condition joint when coupled, otherwise each own.
co=[]
for mode in ['local','trace','norm']:
 for c0 in range(3):
  for coupling in [False,True]:
   for shared in [False,True]:
    dist=Counter({(U[0],U[1],c0,c0):1})
    for depth in range(4):
     e=Counter()
     for (x,y,c,d),n in dist.items():
      for b,j in ([(i,(i+1)%3) for i in range(3)] if shared else list(product(range(3),repeat=2))):
       X=G(x,c,b);Y=G(y,d,j)
       if coupling:X=add(X,y);Y=add(Y,x);C=(c+b+1+parity(X,0,mode)+parity(Y,0,mode))%3;D=C
       else:C=(c+b+1+parity(X,0,mode))%3;D=(d+j+1+parity(Y,0,mode))%3
       e[X,Y,C,D]+=n
     dist=e
    J=Counter();A=Counter();B=Counter();N=sum(dist.values())
    for (x,y,c,d),n in dist.items():J[x,y]+=n;A[x]+=n;B[y]+=n
    t=1-sum(min(n/N,A[x]*B[y]/N**2) for (x,y),n in J.items())
    co.append(dict(mode=mode,c=c0,coupled=coupling,shared=shared,paths=N,tv=t))
# OONL conjugation and reciprocal identities: exact algebra, not full geometry
for a,b,c,d in product(range(-3,4),repeat=4):
 x=(a,b);y=(c,d);conj=lambda x:(x[0]+x[1],-x[1]);assert conj(mul(x,y))==mul(conj(x),conj(y))
assert mul((0,1),(-1,1))==(1,0)
for name,data in [('charts',rows),('coupling',co)]:
 with (P/(name+'.csv')).open('w') as f:w=csv.DictWriter(f,fieldnames=data[0]);w.writeheader();w.writerows(data)
for mode in ['local','trace','norm']:
 for k in range(-2,3):
  r=[x for x in rows if x['mode']==mode and x['k']==k];print(mode,k,sum(x['calls'] for x in r),sum(x['bits'] for x in r),sum(x['loss'] for x in r)/9,sum(x['tv_basis'] for x in r)/9)
for coupling,shared in product([False,True],repeat=2):
 r=[x for x in co if x['coupled']==coupling and x['shared']==shared];print('coupling',coupling,shared,sum(x['tv'] for x in r)/9)
print('checks',checks)
