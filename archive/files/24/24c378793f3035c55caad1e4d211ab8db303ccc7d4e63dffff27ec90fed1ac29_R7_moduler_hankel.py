# Conversation transcription; original stdout/CSV absent; NOT re-executed.
import random,itertools,math
from sympy import nextprime
rng=random.Random(20261206)
def rank(a,p):
 a=[list(r) for r in a]; r=0
 for j in range(len(a[0])):
  k=next((k for k in range(r,len(a)) if a[k][j]%p),None)
  if k is None: continue
  a[r],a[k]=a[k],a[r]; inv=pow(a[r][j]%p,-1,p); a[r]=[v*inv%p for v in a[r]]
  for k in range(r+1,len(a)):
   c=a[k][j]; a[k]=[(x-c*y)%p for x,y in zip(a[k],a[r])]
  r+=1
  if r==len(a): break
 return r
cases=[]
for n in range(3,9):
 for i in range(12):
  m=rng.choice([n,3*n,5*n]); F=[tuple((v,rng.randrange(2)) for v in rng.sample(range(n),3)) for _ in range(m)]; cases.append((n,F))
cases.extend([(3,[((0,1),(1,1),(2,1))]),(3,[tuple(zip(range(3),b)) for b in itertools.product(range(2),repeat=3)])])
checks=0; sat=0; unsat=0; fails=0; firstmiss=0; extra=0
for n,F in cases:
 m=len(F); g=[0]*(m+1)
 for x in itertools.product(range(2),repeat=n):
  E=sum(not any(x[v]==b for v,b in C) for C in F); g[E]+=1
 sat+=g[0]>0; unsat+=g[0]==0
 p=m; prod=1; ds=[]
 while prod<=2**n:
  p=int(nextprime(p));prod*=p
  mu=[sum(v*pow(j,k,p) for j,v in enumerate(g))%p for k in range(2*m+2)]
  a=[[mu[i+j] for j in range(m+1)] for i in range(m+1)]; b=[[mu[i+j+1] for j in range(m+1)] for i in range(m+1)]
  d=rank(a,p)-rank(b,p); checks+=1; fails+=d!=int(g[0]%p!=0);ds.append(d)
 firstmiss+=bool(g[0] and not ds[0]); extra+=bool(any(ds)!=bool(g[0]))
print(dict(formulas=len(cases),sat=sat,unsat=unsat,rank_checks=checks,rank_failures=fails,first_prime_false_negatives=firstmiss,combined_failures=extra))
