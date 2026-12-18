import csv, math, json, numpy as np, sympy as s
from pathlib import Path
D=Path(__file__).parent
rows=list(csv.DictReader((D/'GR200.csv').open(encoding='utf-8-sig'))); numeric=exact=0; failures=[]
local={k:s.Symbol(k, real=True) for k in ['t','u','U']};local.update({k:s.Symbol(k, positive=True) for k in ['r','M']}); local['Matrix']=s.Matrix
for row in rows:
 a,b=row['referans'],row['onl']
 try:
  x,y=float(a),float(b)
  assert np.isclose(x,y,rtol=1e-5,atol=1e-8)
  numeric+=1;continue
 except (ValueError,TypeError):pass
 except AssertionError:failures.append(row['no']);continue
 try:
  if a==b:ok=True
  else:
   x,y=s.sympify(a,locals=local),s.sympify(b,locals=local)
   if isinstance(x,list):ok=np.allclose(np.asarray(x,dtype=float),np.asarray(y,dtype=float))
   elif isinstance(x,s.MatrixBase):ok=all(s.simplify(v)==0 for v in x-y)
   else:ok=s.simplify(x-y)==0
  if ok:exact+=1
  else:failures.append(row['no'])
 except Exception:failures.append(row['no'])
result={'records':len(rows),'numeric_scalar_matches':numeric,'symbolic_or_other_matches':exact,'unmatched':failures,'numeric_rtol':1e-5,'numeric_atol':1e-8,'note':'Formula checks only; some rows are identity evaluations or limiting approximations, not independent validation.'}
(D/'audit.json').write_text(json.dumps(result,indent=2),encoding='utf8');print(result)
