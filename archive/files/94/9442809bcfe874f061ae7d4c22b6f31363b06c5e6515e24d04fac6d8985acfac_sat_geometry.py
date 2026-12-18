"""Curvature-dependent ONL source weights; exact weighted traces, not an efficient SAT proof."""
import csv,json,math
from fractions import Fraction
from pathlib import Path
from prior import canon,cof
from trace_prior import trace,spectrum
P=Path(__file__).parent
rows=[];seen=set();spec=[]
for name in ('instances_76.json','instances_44.json'):
 for j,c in enumerate(json.loads((P/name).read_text())):
  F=canon(c.get('F',c.get('clauses')));n=c['n'];ref=c.get('reference',c.get('reference_count'))
  if (n,F) in seen:continue
  seen.add((n,F));qs=[]
  for v in range(1,n+1):
   a,b=[sum((Fraction(1,2**len(cl)) for cl in cof(F,v,k)),Fraction(0)) for k in (0,1)];qs.append(float((a-b)/max(Fraction(1,8),a+b)))
  for K,fp in [(-1,math.cosh(.65)),(0,1.),(1,math.cos(.65))]:
   phi=math.pi*(1-fp);W={}
   for v,q in enumerate(qs,1):
    b=round(512*(.5+.25*q*math.cos(.65*q+phi)));assert 128<=b<=384;W[v]=(512-b,b)
   status,a,z,stats=trace(F,W,n,seconds=5)
   if status=='OK':
    assert a==ref and (z==0)==(ref==0)
   rows.append(dict(file=name,index=j,n=n,K=K,status=status,reference=ref,count=a,trace=z,normalized=float(Fraction(z,512**n)) if z is not None else None,states=stats.get('states',0)))
   if n<=16 and K==1:
    h,wh=spectrum(F,W,n);assert h[0]==ref and (status!='OK' or wh[0]==z);spec.append(dict(file=name,index=j,n=n,K=K,energy_levels=len(h),mass=sum(wh),trace=wh[0]))
  print(name,j,n,flush=True)
for name,r in [('sat_geometry.csv',rows),('spectral_geometry.csv',spec)]:
 with (P/name).open('w',newline='') as f:
  o=csv.DictWriter(f,list(r[0]));o.writeheader();o.writerows(r)
print('DONE',len(rows),sum(r['status']=='OK' for r in rows),len(spec),flush=True)
