# Reuse only function definitions; no previously saved results are assumed by the solver.
from pathlib import Path
P=Path(__file__).parent
exec((P/'run.py').read_text().split('B=primes(1000000)')[0])

def source_prime(n,F,cap=20000):
 ps=np.flatnonzero(primes(200)).tolist()[:n]
 # One prime per variable; two distinct signed source channels. No assignment enumeration.
 S={(1,1):1};peak=1;work=0
 for C in F:
  a=math.prod(ps[v-1] for v in set(C) if v>0);b=math.prod(ps[-v-1] for v in set(C) if v<0)
  if math.gcd(a,b)>1:continue
  T=S.copy()
  for (x,y),c in S.items():
   work+=1
   if math.gcd(x,b)>1 or math.gcd(y,a)>1:continue
   k=(math.lcm(x,a),math.lcm(y,b));T[k]=T.get(k,0)-c
  S={k:c for k,c in T.items() if c};peak=max(peak,len(S))
  if len(S)>cap:raise OverflowError
 ans=0
 for (a,b),c in S.items():
  # unique factorization; no need for general-purpose factorization, primes known.
  k=sum((a*b)%p==0 for p in ps)
  ans+=c*2**(n-k)
 return ans,peak,work
rng=random.Random(13122026);cases=[]
for n in [6,8,10,12,14]:
 for ratio in [2,4,5]:
  for k in range(5):
   F=[tuple(v*rng.choice((-1,1)) for v in rng.sample(range(1,n+1),3)) for _ in range(int(n*ratio))];cases.append((f'random_{n}_{ratio}_{k}',n,F))
for n in [8,12,16]:
 cases += [(f'contradiction_{n}',n,[(1,),(-1,)]),(f'free_{n}',n,[]),(f'chain_{n}',n,[(-i,i+1) for i in range(1,n)])]
R=[]
for name,n,F in cases:
 t=time.perf_counter();row=dict(case=name,n=n,m=len(F));ref=brute(n,F)[0]
 for tag,G in [('prime',F),('mirror',[tuple(-v for v in c) for c in F])]:
  t=time.perf_counter()
  try:ans,peak,work=source_prime(n,G);assert ans==ref
  except OverflowError:ans='CAP';peak=work=''
  row.update({tag+'_count':ans,tag+'_peak':peak,tag+'_work':work,tag+'_ms':(time.perf_counter()-t)*1000})
 row['reference']=ref;assert row['prime_count']==row['mirror_count'];R.append(row)
save('prime_source.csv',R)
print('prime source',len(R),'complete',sum(r['prime_count']!='CAP' for r in R),'elapsed ms',sum(r['prime_ms'] for r in R))
