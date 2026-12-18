"""Direct source kernel for implicit P3^d: no graph or matrix assembly."""
from math import comb
from scipy.integrate import quad
from pathlib import Path
from time import perf_counter
import pandas as pd
P=Path(__file__).parent;mu=.1
# z=exp(-t), one-coordinate heat kernel to endpoint 2.
def field(a,b,c):
 def integrand(z):
  p0=(1-z)**2*(z+2)/6; p1=(1-z)*(1+z+z*z)/3;p2=(2+3*z+z**3)/6
  return p0**a*p1**b*p2**c
 v,e=quad(integrand,0,1,weight='alg',wvar=(mu-1,0.),epsabs=1e-300,epsrel=1e-10,limit=200)
 return v,e
rows=[];rr=[]
for d in [1,2,3,4,5,6,8,12,16,24,32,48,64]:
 st=perf_counter();s=(d,0,0);v,er=field(*s);prev=v;mon=True
 # analytic monotonicity: raising either coordinate from 0->1 or 1->2 increases integrand for 0<z<1.
 # materialize a canonical shortest route only after the field formula is defined.
 for k in range(1,2*d+1):
  a,b,c=s;s=(a-1,b+1,c) if a else (a,b-1,c+1);q,e=field(*s);mon &= q>prev;prev=q;rr.append(dict(d=d,step=k,a=s[0],b=s[1],c=s[2],field=q,quad_error=e))
 rows.append(dict(d=d,implicit_vertices=str(3**d),start_field=v,quad_error=er,relative_quad_est=er/v,steps=2*d,strict_increase=mon,source_and_readout_ms=(perf_counter()-st)*1000))
pd.DataFrame(rows).to_csv(P/'kernel.csv',index=False);pd.DataFrame(rr).to_csv(P/'kernel_path.csv',index=False)
print(pd.DataFrame(rows).to_string(index=False))
a=pd.read_csv(P/'implicit.csv');b=pd.DataFrame(rows);print('max start field relative disagreement',max(abs(a.min_field-b.start_field)/b.start_field))
