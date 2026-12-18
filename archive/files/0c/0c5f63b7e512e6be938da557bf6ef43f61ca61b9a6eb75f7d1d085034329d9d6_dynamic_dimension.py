"""Time-varying certified truncation of a normalized infinite-dimensional state. This tests representation error, not an independent physical evolution law."""
from pathlib import Path
import numpy as np,pandas as pd
D=Path(__file__).parent
rows=[];tests=[]
for tol in (1e-6,1e-9,1e-12):
 for i,t in enumerate(np.linspace(0,2*np.pi,41)):
  r=.6+.35*np.sin(t)**2; N=int(np.ceil(np.log(tol)/np.log(r))); err=r**N; prev=r**(N-1); id=f'dyn_dim_{tol}_{i}'; rows.append(dict(id=id,time=t,r=r,N=N,tail=err,tol=tol,previous_tail=prev)); violation=max(0.,err-tol,tol-prev);tests.append(dict(id=id,family='dynamic_dimension',case=f'{tol}/{i}',error=violation,tolerance=1e-15,passed=violation<=1e-15))
pd.DataFrame(rows).to_csv(D/'dynamic_dimension.csv',index=False);pd.DataFrame(tests).to_csv(D/'dynamic_dimension_tests.csv',index=False)
print(pd.DataFrame(rows).groupby('tol').N.agg(['min','max','mean']))
