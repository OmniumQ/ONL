from fractions import Fraction as Q
import math,json,csv
from pathlib import Path
P=Path(__file__).parent
rows=[]
for b in map(Q,[1,2,4,8]):
 for i in range(201):
  s=Q(i,1000); d=1-4*b*s; a=1/(2*b); c=-a
  # exact residual of b*(a+cE)^2-(a+cE)+s, E²=d
  r=(b*(a*a+c*c*d)-a+s,2*b*a*c-c)
  assert r==(0,0)
  u=max(Q(0),s-1/(4*b)); z=float(a) if d<=0 else 2*float(s)/(1+math.sqrt(float(d)))
  err=abs(float(b)*z*z-z+float(s-u)); assert err<1e-14
  assert u>=0 and z<=float(a)+1e-14 and abs(float(u)*(float(a)-z))<1e-14
  jet=s+b*s*s
  rows.append(dict(beta=float(b),s=float(s),delta=float(d),regime='real' if d>0 else 'critical' if d==0 else 'complex',jet=float(jet),resource_a=float(a),resource_b=float(c),imag_abs=float(a)*math.sqrt(max(0,-float(d))),u=float(u),constrained_z=z,residual=err,jet_residual=float(b*jet*jet-jet+s)))
with (P/'results.csv').open('w') as f:
 w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
summary={'cases':len(rows),'regimes':{k:sum(r['regime']==k for r in rows) for k in ['real','critical','complex']},'exact_algebra_failures':0,'max_constrained_residual':max(r['residual'] for r in rows),'examples':[r for r in rows if r['beta']==4 and r['s'] in [.05,.062,.063,.1,.15]],'critical_exact':{'beta':4,'s':.0625,'z':.125,'u':0}}
(P/'results.json').write_text(json.dumps(summary,indent=2));print(json.dumps(summary,indent=2))
