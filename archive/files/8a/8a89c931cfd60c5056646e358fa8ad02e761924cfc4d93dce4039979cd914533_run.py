import numpy as np, math, random, csv, time, itertools
from pathlib import Path
from collections import defaultdict,Counter
P=Path(__file__).parent

def save(name,rows):
 with (P/name).open('w',newline='') as f:
  w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
# signed literal masks: positive literal is violated at 0, negative at 1.
def union_count(n,F,mod=None,cap=20000):
 S={(0,0):1}; peak=1; work=0
 for clause in F:
  a=b=0
  for v in clause:
   if v>0:a|=1<<(v-1)
   else:b|=1<<(-v-1)
  if a&b:continue
  T=S.copy()
  for (x,y),c in S.items():
   work+=1
   if (x|a)&(y|b):continue
   k=(x|a,y|b);T[k]=T.get(k,0)-c
  S={k:(c if mod is None else c%mod) for k,c in T.items() if (c if mod is None else c%mod)}
  peak=max(peak,len(S))
  if len(S)>cap: raise OverflowError
 v=sum(c*(1<<(n-(a|b).bit_count())) for (a,b),c in S.items())
 return (v if mod is None else v%mod),peak,work

def components(n,F):
 p=list(range(n+1))
 def root(a):
  while a!=p[a]:p[a]=p[p[a]];a=p[a]
  return a
 for c in F:
  for v in c[1:]:p[root(abs(v))]=root(abs(c[0]))
 groups=defaultdict(list)
 for v in range(1,n+1):groups[root(v)].append(v)
 cls=defaultdict(list)
 for c in F:
  if not c:return None
  cls[root(abs(c[0]))].append(c)
 return [(len(vs),[tuple((1 if l>0 else -1)*ix[abs(l)] for l in c) for c in cls[k]]) for k,vs in groups.items() for ix in [{v:i+1 for i,v in enumerate(vs)}]]

def omnl(n,F):
 C=components(n,F)
 if C is None:return 0,1,0,0
 ans=1;peak=1;work=0
 for k,G in C:
  z,p,w=union_count(k,G);ans*=z;peak=max(peak,p);work+=w
 return ans,peak,work,len(C)
# Variable elimination; table values over both signed states. OONL candidate uses modular rings.
def ve(n,F,mod=None):
 factors=[];work=0;peak=1
 for c in F:
  vs=tuple(sorted(set(map(abs,c))))
  vals=[int(any(((k>>vs.index(abs(l)))&1)==(l>0) for l in c)) for k in range(1<<len(vs))]
  factors.append((vs,vals))
 remaining=set().union(*(set(s) for s,t in factors)); free=n-len(remaining); factors.append(((),[2**free if mod is None else pow(2,free,mod)]))
 while remaining:
  scopes={v:set() for v in remaining}
  for s,t in factors:
   for v in s:scopes[v].update(s)
  v=min(remaining,key=lambda v:(len(scopes[v]),v));remaining.remove(v)
  fs=[f for f in factors if v in f[0]];factors=[f for f in factors if v not in f[0]]
  if not fs:factors.append(((),[2]));continue
  vs=tuple(sorted(set().union(*(set(s) for s,t in fs))-{v}));peak=max(peak,2**(len(vs)+1))
  if len(vs)>20:raise OverflowError
  vals=[];pos={u:i for i,u in enumerate(vs)}
  for k in range(1<<len(vs)):
   total=0
   for bit in (0,1):
    prod=1
    for s,t in fs:
     j=sum(((bit if u==v else (k>>pos[u])&1)<<i) for i,u in enumerate(s));prod*=t[j];work+=1
    total+=prod
   vals.append(total if mod is None else total%mod)
  factors.append((vs,vals))
 ans=math.prod(t[0] for s,t in factors)
 return ans if mod is None else ans%mod,peak,work

def brute(n,F):
 a=np.arange(1<<n,dtype=np.uint64);e=np.zeros(len(a),dtype=np.int32)
 for c in F:
  fail=np.ones(len(a),bool)
  for v in c:fail &= (((a>>(abs(v)-1))&1)!=(v>0))
  e+=fail
 return np.bincount(e,minlength=len(F)+1).tolist()

def rank(A,p):
 A=[list(map(lambda a:a%p,r)) for r in A];i=0
 for j in range(len(A[0])):
  k=next((k for k in range(i,len(A)) if A[k][j]),None)
  if k is None:continue
  A[i],A[k]=A[k],A[i];v=pow(A[i][j],-1,p);A[i]=[a*v%p for a in A[i]]
  for k in range(i+1,len(A)):
   v=A[k][j]
   if v:A[k]=[(a-v*b)%p for a,b in zip(A[k],A[i])]
  i+=1
  if i==len(A):break
 return i

def primes(N):
 b=np.ones(N+1,bool);b[:2]=False
 for i in range(2,math.isqrt(N)+1):
  if b[i]:b[i*i::i]=False
 return b
B=primes(1000000);ps=np.flatnonzero(B).tolist()
rows=[]
for N in [100,1000,10000,100000,1000000]:
 q=[p for p in ps if p<=N];t=sum(B[p+2] for p in q if p+2<=N)
 rows.append(dict(N=N,primes=len(q),composites=N-1-len(q),negative_mirrors=len(q),even_primes=1,twin_pairs=t,prime_1_mod4=sum(p%4==1 for p in q),prime_3_mod4=sum(p%4==3 for p in q)))
save('primes.csv',rows)
# Goldbach finite scan using FFT counts, rounded then direct cross-check sampled.
fftlen=1<<(2*len(B)-1).bit_length();c=np.rint(np.fft.irfft(np.fft.rfft(B,fftlen)**2,fftlen)).astype(np.int64)
g=[]
for N in [100,1000,10000,100000,1000000]:
 a=[(int(c[x])+int(B[x//2]))//2 for x in range(4,N+1,2)]
 g.append(dict(N=N,even_count=len(a),no_pair=sum(x==0 for x in a),min_pairs=min(a),max_pairs=max(a),mean_pairs=sum(a)/len(a)))
for x in [4,6,100,1000,10000,999998,1000000]:assert (int(c[x])+int(B[x//2]))//2==sum(B[x-p] for p in ps if p<=x//2)
save('goldbach.csv',g)
# Composite hidden factors: smallest prime factor sieve; reconstruction all composites.
spf=np.arange(len(B),dtype=np.int64)
for p in ps:
 if p*p>=len(B):break
 sl=spf[p*p::p];mask=sl==np.arange(p*p,len(B),p);sl[mask]=p
h=Counter();bad=0
for x in range(2,len(B)):
 if B[x]:continue
 y=x; fac=[]
 while y>1: p=int(spf[y]);fac.append(p);y//=p
 bad+=math.prod(fac)!=x or not all(B[p] for p in fac);h[len(fac)]+=1
save('hidden.csv',[dict(factor_multiplicity=k,composites=v) for k,v in sorted(h.items())]);assert bad==0
# SAT tests; no full assignments used by three candidates. independent brute only after.
rng=random.Random(13122026);cases=[]
for n in [6,8,10,12,14]:
 for ratio in [2,4,5]:
  for k in range(5):
   F=[tuple(v*rng.choice((-1,1)) for v in rng.sample(range(1,n+1),3)) for _ in range(int(n*ratio))];cases.append((f'random_{n}_{ratio}_{k}',n,F))
for n in [8,12,16]:
 cases += [(f'contradiction_{n}',n,[(1,),(-1,)]),(f'free_{n}',n,[]),(f'chain_{n}',n,[(-i,i+1) for i in range(1,n)])]
R=[];H=[];M=[]
for name,n,F in cases:
 row=dict(case=name,n=n,m=len(F));m=len(F)
 for label,fun in [('ONL',union_count),('OMNL',omnl),('OONL',ve)]:
  t=time.perf_counter()
  try:
   v,pk,w,*extra=fun(n,F);row.update({label+'_count':v,label+'_peak':pk,label+'_work':w})
  except OverflowError:row.update({label+'_count':'CAP',label+'_peak':'',label+'_work':''})
  row[label+'_ms']=(time.perf_counter()-t)*1000
 hist=brute(n,F);g0=hist[0];row['reference']=g0;row['SAT']=int(g0>0)
 for label in ['ONL','OMNL','OONL']:assert row[label+'_count']=='CAP' or row[label+'_count']==g0
 R.append(row)
 # actual modular Hankel ranks for first 30 and all special cases; small support size max energy.
 if len(R)<=30 or not name.startswith('random'):
  jmax=max(j for j,v in enumerate(hist) if v);size=jmax+1
  for p in [2,3,5, next(p for p in ps if p>m),101]:
   mu=[sum(v*pow(j,k,p) for j,v in enumerate(hist))%p for k in range(2*size)]
   a=rank([[mu[i+j] for j in range(size)] for i in range(size)],p);b=rank([[mu[i+j+1] for j in range(size)] for i in range(size)],p)
   H.append(dict(case=name,p=p,m=m,g0=g0,rank=a,shift_rank=b,diff=a-b,expected_residue=int(g0%p!=0),safe=p>m))
   if p>m:assert a-b==int(g0%p!=0)
 for q in [2,3,5,7,11,4,9,25,49,121,6,10,15]:
  M.append(dict(case=name,modulus=q,residue=g0%q,SAT=int(g0>0),hidden=int(g0>0 and g0%q==0)))
print('small cases complete',len(R),flush=True);save('sat.csv',R);save('hankel.csv',H);save('modular.csv',M)
# scalable disjoint, chain, contradictory. Explicit reference from analytic count.
S=[]
for n in [24,48,96,192,384,768,1024]:
 for typ in ['disjoint','chain','contradiction']:
  F=[tuple(range(i,i+3)) for i in range(1,n-1,3)] if typ=='disjoint' else ([(-i,i+1) for i in range(1,n)] if typ=='chain' else [(1,),(-1,)])
  ref=7**(n//3)*2**(n%3) if typ=='disjoint' else n+1 if typ=='chain' else 0
  row=dict(n=n,type=typ,m=len(F),reference=ref)
  # OMNL union only when components small; chain source recurrence via VE.
  for label,fun in ([('OMNL',omnl)] if typ!='chain' else [])+[('OONL',ve)]:
   t=time.perf_counter();v,pk,w,*_=fun(n,F);assert v==ref;row.update({label+'_count':v,label+'_peak':pk,label+'_work':w,label+'_ms':1000*(time.perf_counter()-t)})
  S.append(row)
print('structured complete',len(S),flush=True)
# rectangular fields
fields=list(dict.fromkeys(k for r in S for k in r));S=[{k:r.get(k,'') for k in fields} for r in S];save('structured.csv',S)
# CRT via coprime prime powers and signed residues, exact reconstruction on cases.
C=[]
for row in R:
 n=row['n'];g0=row['reference'];F=next(F for name,nn,F in cases if name==row['case'])
 for kind,mods in [('prime',[2,3,5,7,11,13,17,19,23]),('prime_power',[4,9,25,49,121,169,289])]:
  x=0;P0=1;used=0
  for q in mods:
   a,_,_=ve(n,F,q);assert a==g0%q
   signed=a if a<=q//2 else a-q
   x+=P0*((signed-x)*pow(P0,-1,q)%q);P0*=q;used+=1
   if P0>2**n:break
  assert P0>2**n and x==g0
  C.append(dict(case=row['case'],kind=kind,moduli=used,product=P0,reconstructed=x,reference=g0))
save('crt.csv',C)
print('primes',rows[-1]);print('goldbach',g[-1]);print('sat',len(R),sum(r['SAT'] for r in R));print('cap',[(l,sum(r[l+'_count']=='CAP' for r in R)) for l in ['ONL','OMNL','OONL']]);print('rank',len(H),sum(r['diff']!=r['expected_residue'] for r in H),sum(r['safe'] for r in H));print('crt',len(C));print('hidden',sum(h.values()))
