from pathlib import Path
from fractions import Fraction as Q
from decimal import Decimal as D, localcontext, ROUND_CEILING
import csv,json,math,hashlib
P=Path(__file__).resolve().parent
S=P if (P/'instances.json').exists() else P.parent/'ONL_D3_QUANTUM'
cases=json.loads((S/'instances.json').read_text()); rows=list(csv.DictReader((S/'results.csv').open()))
old={(int(r['index']),r['mode']):r for r in rows}
def pot(F):return sum((Q(1,2**len(c)) for c in F),Q(0))
def cof(F,v,b):
 l=v if b else -v
 return {tuple(x for x in c if x!=-l) for c in F if l not in c}
result=[]; tests=0; linear_tests=0
for ix,c in enumerate(cases):
 F={tuple(cl) for cl in c['F']}; n=c['n']; C=pot(F)
 assert all(len(set(map(abs,cl)))==len(cl) for cl in F)
 L=sum((Q(len(cl),2**len(cl)) for cl in F),Q(0))/C if C else Q(0)
 k=max(map(len,F),default=0); qs=[]; ps=[]
 # Equal-length clauses: exact one-pass signed-occurrence formula.
 uniform=bool(F) and all(len(cl)==k for cl in F)
 signed=[0]*(n+1)
 if uniform:
  for cl in F:
   for lit in cl: signed[abs(lit)]+=1 if lit>0 else -1

 for v in range(1,n+1):
  C0,C1=pot(cof(F,v,0)),pot(cof(F,v,1)); q=(C0-C1)/max(Q(1,8),C0+C1)
  V=pot({cl for cl in F if v in cl or -v in cl})
  assert abs(q)<=V/C if C else q==0
  if uniform:
   fast=Q(2,2**k)*signed[v]/max(Q(1,8),2*C)
   assert fast==q; linear_tests+=1
  qs.append(q); ps.append(.5+.25*float(q)*math.cos(.65*float(q))); tests+=1
 assert sum(map(abs,qs))<=L<=k
 rmin=math.prod(2*min(p,1-p) for p in ps);rmax=math.prod(2*max(p,1-p) for p in ps)
 assert rmin>=2**(-float(L))-1e-12 and rmax<=math.exp(float(L)/2)+1e-12
 prior=old.get((ix,'onl')); ratio=None
 if prior:
  assert abs(min(ps)-float(prior['min_p']))<1e-12 and abs(max(ps)-float(prior['max_p']))<1e-12
  if c['reference']:
   ratio=float(prior['initial_success'])/(c['reference']/2**n)
   assert rmin-1e-12<=ratio<=rmax+1e-12
 result.append(dict(index=ix,family=c['family'],n=n,max_clause=k,weighted_width=float(L),sum_abs_q=float(sum(map(abs,qs))),min_ratio=rmin,max_ratio=rmax,recorded_success_ratio=ratio))
with (P/'audit.csv').open('w',newline='') as f:
 w=csv.DictWriter(f,fieldnames=result[0]);w.writeheader();w.writerows(result)
# Rigorous algebraic integer lower bound on number of fixed Grover iterations for success >=2/3.
# a <= (1+3/(2n))^n / 2^n is rational, test j by (2j+1)^2*a >=2/3.
bounds=[]
for n in (16,32,64,128,256,500):
 R=(1+Q(3,2*n))**n; a=R/2**n
 # binary search exact rational threshold (no floating point rounding of integer result)
 l,h=0,2**n
 while l<h:
  j=(l+h)//2
  if (2*j+1)**2*a>=Q(2,3):h=j
  else:l=j+1
 assert (2*l+1)**2*a>=Q(2,3) and (l==0 or (2*l-1)**2*a<Q(2,3))
 bounds.append(dict(n=n,ratio_bound=float(R),success_upper=float(a),min_iterations_lower=l))
with (P/'bounds.csv').open('w',newline='') as f:
 w=csv.DictWriter(f,fieldnames=bounds[0]);w.writeheader();w.writerows(bounds)
print('linear exact checks',linear_tests)
print('formulas',len(result),'exact q inequalities',tests,'previous SAT ratios checked',sum(r['recorded_success_ratio'] is not None for r in result))
print('max recorded ratio',max(r['recorded_success_ratio'] or 0 for r in result),'max q sum',max(r['sum_abs_q'] for r in result))
print('3-CNF max q sum',max(r['sum_abs_q'] for r in result if r['max_clause']==3),'3-CNF max envelope',max(r['max_ratio'] for r in result if r['max_clause']==3))
for b in bounds: print(b)
