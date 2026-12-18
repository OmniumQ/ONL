"""Implicit Cartesian product P3^d: quotient formed from source symmetry before any vertex generation."""
import os
os.environ['OPENBLAS_NUM_THREADS']='1'
import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as sla, pandas as pd
from math import comb,sqrt
from time import perf_counter
from pathlib import Path
from run import incidence,old
P=Path(__file__).parent
rows=[]
for d in [1,2,3,4,5,6,8,12,16,24,32,48,64]:
 start=perf_counter();states=[(a,b,d-a-b) for a in range(d+1) for b in range(d-a+1)]; idx={s:i for i,s in enumerate(states)};m=len(states);mu=.1; rr=[];cc=[];vv=[]
 for i,(a,b,c) in enumerate(states):
  rr.append(i);cc.append(i);vv.append(a+2*b+c+mu)
  for s,val in [((a-1,b+1,c),sqrt(a*(b+1))),((a+1,b-1,c),sqrt(b*(a+1))),((a,b-1,c+1),sqrt(b*(c+1))),((a,b+1,c-1),sqrt(c*(b+1)))]:
   if s in idx and val:rr.append(i);cc.append(idx[s]);vv.append(-val)
 A=sp.coo_matrix((vv,(rr,cc)),shape=(m,m)).tocsc(); e=np.zeros(m);e[idx[(0,0,d)]]=1.;x=sla.spsolve(A,e);res=float(np.linalg.norm(A@x-e)); f={s:x[i]/sqrt(comb(d,s[0])*comb(d-s[0],s[1])) for i,s in enumerate(states)}
 # Readout from source field; each step chooses increasing field, no search/backtrack.
 s=(d,0,0);path=[s]
 while s!=(0,0,d):
  a,b,c=s;neigh=[q for q in [(a-1,b+1,c),(a+1,b-1,c),(a,b-1,c+1),(a,b+1,c-1)] if q in idx];v=max(neigh,key=f.get)
  if f[v]<=f[s] or len(path)>2*d+1:break
  path.append(v);s=v
 elapsed=(perf_counter()-start)*1000;err=np.nan;refms=np.nan
 # After source solution, independent full classical solve for small d only.
 if d<=6:
  n=3**d;st=perf_counter();_,es=old.grid((3,)*d,'open',47);D=incidence(n,es);F=sla.spsolve((D.T@D+mu*sp.eye(n)).tocsc(),np.eye(1,n,n-1).ravel());refms=(perf_counter()-st)*1000;v=np.indices((3,)*d).reshape(d,-1).T;lift=np.array([f[tuple(np.bincount(q,minlength=3))] for q in v]);err=float(np.linalg.norm(F-lift)/np.linalg.norm(F))
 rows.append(dict(d=d,implicit_vertices=str(3**d),classes=m,source_ms=elapsed,full_ms=refms,relative_error=err,residual=res,route_steps=len(path)-1,expected_steps=2*d,valid=s==(0,0,d),min_field=min(f.values())))
pd.DataFrame(rows).to_csv(P/'implicit.csv',index=False);print(pd.DataFrame(rows).to_string(index=False))
