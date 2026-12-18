import csv,json,math,sys
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.special import zeta
P=Path(__file__).parent
sys.path.insert(0,str(P/'original'))
from wfa_tools import WA,norm_infty,inner_sum
rows=[]
for rho in (.2,.5,.8):
 f=WA([1],np.array([[[rho/math.sqrt(3)]]]*3),[1]); total,res=norm_infty(f)
 for n in (2,4,8,16,32):
  # direct transfer degree sum beyond n through n+100, stable positive terms
  tail=math.sqrt(sum(float((abs(f.M)**2).sum())**k for k in range(n+1,n+101)))
  exact=rho**(n+1)/math.sqrt(1-rho*rho)
  rows.append(dict(family='WFA',parameter=rho,N=n,t=0,tail=tail,bound=exact,passed=abs(tail-exact)<1e-12))
for p in (.75,1.,1.5,2.):
 for n in (8,32,128,512):
  for t in (.01,.1,1.):
   j=np.arange(n+1,100001,dtype=float); partial=np.sum(j**(-2*p)*(-np.expm1(-j*j*t))**2)
   # upper estimate from Hurwitz zeta for omitted heat modes, exact analytic integral bound also separately
   upper=math.sqrt(partial+zeta(2*p,100001)); bound=n**(.5-p)/math.sqrt(2*p-1)
   rows.append(dict(family='heat',parameter=p,N=n,t=t,tail=upper,bound=bound,passed=upper<=bound+1e-12))
pd.DataFrame(rows).to_csv(P/'tails.csv',index=False)
summary={}
for name in ['dynamic','wfa_dynamic','feedback_dynamic','feedback_wfa','metric','feedback_metric']:
 a=pd.read_csv(P/'original'/f'{name}.csv'); b=pd.read_csv(P/'rerun'/f'{name}.csv'); d={'rows':len(b),'equal':a.equals(b)}
 if 'bound' in b:d.update(passed=int((b.error<=b.bound).sum()),budget_001=int((b.bound<=.01).sum()),max_error=float(b.error.max()),max_bound=float(b.bound.max()))
 summary[name]=d
summary['tails']={f:{'rows':len(r),'passed':int(r.passed.sum())} for f,r in pd.DataFrame(rows).groupby('family')}
for name in ['adaptive_trace','feedback_trace']:
 a=pd.read_csv(P/'rerun'/f'{name}.csv');summary[name]={'N':sorted(map(int,a.N.unique())),'k':sorted(map(int,a.k.unique())),'max_active':int(a.active.max()),'max_jump':float(a.jump.max())}
(P/'summary.json').write_text(json.dumps(summary,indent=2)); print(json.dumps(summary,indent=2))
