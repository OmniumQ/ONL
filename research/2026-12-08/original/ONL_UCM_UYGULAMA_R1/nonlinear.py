from fractions import Fraction as F
from onl_ar import Source
import csv
from pathlib import Path
rows=[]
for tau in [-6,-2,-1,0,1,2,6]:
    for a in [-2,-1,0,1,2]:
        for b in [-2,-1,0,1,2]:
            for t in [F(1,100),F(1,20),F(1,10)]:
                y0=Source(a,b,tau); one=Source(1,0,tau); tt=Source(t,0,tau)
                den=one-tt*y0
                y=y0/den
                # derivative of inverse by product differentiation, at fixed tau
                dy=(y0*y0)/(den*den)
                assert dy==y*y
                assert y*den==y0
                rows.append(dict(tau=tau,a=a,b=b,t=str(t),y=str(y),dy=str(dy)))
p=Path(__file__).parent
with (p/'nonlinear.csv').open('w') as f:
    w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
print('nonlinear exact',len(rows))
