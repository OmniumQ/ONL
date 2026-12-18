from model import *
from collections import Counter
import csv, json
from pathlib import Path
P=Path(__file__).parent
counts=Counter()
def check(kind, cond):
    assert cond, kind
    counts[kind]+=1
for h in [Q(1,8),Q(1),Q(100),Q(360)]:
 for o in [Q(-7,3),Q(0),Q(2026)]:
  for i in range(-256,257):
   x=o+h*Q(i,16); a=encode(x,o,h)
   check('exact_reconstruction',a.value==x and 0<=a.fraction<1)
   b=a.rechart(o+Q(1,3),h*2)
   check('chart_transport',b.value==x)
   check('signed_step',a.advance(h/16).value==x+h/16)
for m in [3,8,100,1024]:
 for j in range(-512,513):
  a=encode(Q(j,4)); q,r,p=a.cycle(m)
  check('cycle_and_phase',a.u==m*(q+p) and 0<=p<1 and 0<=r<m)
for n in range(-32,33):
 for k in range(-32,33):
  a,b=encode(Q(n,4)),encode(Q(k,4))
  for op,expected in [('+',a.u+b.u),('-',a.u-b.u),('*',a.u*b.u)]:
   check('arithmetic',combine(a,b,op).u==expected)
  if k: check('arithmetic',combine(a,b,'/').u==a.u/b.u)
  else:
   try: combine(a,b,'/')
   except ZeroDivisionError: check('division_guard',True)
   else: raise AssertionError('zero division')
for sign in [-1,0,1]:
 a=encode(0,zero_direction=sign)
 check('zero_direction',a.index==0 and a.fraction==0 and a.direction==sign)
for y in range(1,3001):
 a=encode(y,1,100)
 check('century',a.index==(y-1)//100 and 100*a.index+1<=y<=100*(a.index+1))
for b in [2,10,100,1000]:
 for n in range(-20,21):
  check('scale_ratio',Q(b)**(n+1)/Q(b)**n==b)
rows=[]
for label,u,m in [('negative boundary',Q(-1,4),8),('zero',Q(0),8),('45 degrees',Q(1),8),('315 degrees',Q(7),8),('360 degrees',Q(8),8),('405 degrees',Q(9),8),('720 degrees',Q(16),8)]:
 a=encode(u); q,r,p=a.cycle(m); rows.append([label,str(u),q,r,str(p),str(360*p),str(360*(q+p))])
with (P/'examples.csv').open('w') as f:
 w=csv.writer(f);w.writerow(['case','u','cycle','sector','phase_turns','wrapped_deg','unwrapped_deg']);w.writerows(rows)
result={'test_groups':dict(counts),'passed':sum(counts.values()),'failed':0,'arithmetic':'Python Fraction exact rational arithmetic','scope':'finite tests, not universal numerical or quantum performance proof'}
(P/'results.json').write_text(json.dumps(result,indent=2));print(json.dumps(result,indent=2))
