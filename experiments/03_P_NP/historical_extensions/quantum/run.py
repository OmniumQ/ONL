import numpy as np, math, json, csv, time
from pathlib import Path
P=Path(__file__).parent
cases=json.loads((P/'instances.json').read_text())
def cof(F,v,b):
 l=v if b else -v
 return set(tuple(x for x in c if x!=-l) for c in F if l not in c)
def potential(F):return sum(2.**(-len(c)) for c in F)
rows=[]
for idx,c in enumerate(cases):
 n=c['n']; F=c['F']
 if n>16:continue
 N=1<<n; x=np.arange(N,dtype=np.uint32); good=np.ones(N,dtype=bool)
 for cl in F:
  sat=np.zeros(N,dtype=bool)
  for l in cl:
   b=((x>>(abs(l)-1))&1).astype(bool); sat|=b if l>0 else ~b
  good &=sat
 M=int(good.sum()); assert M==c['reference'],(idx,M,c['reference'])
 # initial ONL center feedback at d=0; coefficient .25 is a chosen state-preparation map
 probs=[]
 for v in range(1,n+1):
  c0=potential(cof(F,v,0));c1=potential(cof(F,v,1));q=(c0-c1)/max(.125,c0+c1);theta=.65*q
  probs.append(.5+.25*q*math.cos(theta))
 m=max(1,int(math.sqrt(N)/4));
 for mode,ps in [('uniform',[.5]*n),('onl',probs)]:
  psi=np.ones(N)
  for v,p in enumerate(ps):psi*=np.where((x>>v)&1,math.sqrt(p),math.sqrt(1-p))
  psi/=np.linalg.norm(psi); a=float(np.sum(psi[good]**2)); state=psi.copy(); successes=[]; maxerr=0.; normerr=0.; start=time.perf_counter()
  angle=math.asin(math.sqrt(min(1.,max(0.,a))))
  for j in range(m):
   observed=float(np.sum(state[good]**2)); predicted=math.sin((2*j+1)*angle)**2
   maxerr=max(maxerr,abs(observed-predicted)); normerr=max(normerr,abs(float(state@state)-1.));successes.append(observed)
   if j+1<m:
    state[good]*=-1.;state=2*psi*(psi@state)-state
  assert maxerr<1e-10 and normerr<1e-10
  rows.append(dict(index=idx,family=c['family'],n=n,solutions=M,mode=mode,initial_success=a,schedule_m=m,mean_queries=(m-1)/2,mean_success=float(np.mean(successes)),max_formula_error=maxerr,max_norm_error=normerr,seconds=time.perf_counter()-start,min_p=min(ps),max_p=max(ps)))
with (P/'results.csv').open('w',newline='') as f:
 w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
pairs=list(zip(rows[::2],rows[1::2]));sat=[(a,b) for a,b in pairs if a['solutions']>0];unsat=[(a,b) for a,b in pairs if a['solutions']==0]
print('pairs',len(pairs),'sat',len(sat),'unsat',len(unsat),'max error',max(r['max_formula_error'] for r in rows),'norm',max(r['max_norm_error'] for r in rows))
for metric in ['initial_success','mean_success']:
 print(metric, 'uniform',np.mean([a[metric] for a,b in sat]),'onl',np.mean([b[metric] for a,b in sat]),'wins',sum(b[metric]>a[metric]+1e-12 for a,b in sat),'losses',sum(b[metric]<a[metric]-1e-12 for a,b in sat))
print('max n',max(r['n'] for r in rows),'total iterations',sum(r['schedule_m']-1 for r in rows),'max unsat',max([r['mean_success'] for p in unsat for r in p],default=0.))
