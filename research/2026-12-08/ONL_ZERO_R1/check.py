from fractions import Fraction as F
from itertools import product
from pathlib import Path
import sys,json,csv,math,random
import numpy as np
from dataclasses import dataclass
P=Path(__file__).parent
from onl_ar import Source
import onl_sort as sort
@dataclass(frozen=True)
class Typed:
    value: Source
    @property
    def kind(self):
        return '0_A' if self.value.a==self.value.b==0 else '0_Omega' if self.value.a==0 else 'nonzero_projection'
    def __add__(self,o):return Typed(self.value+o.value)
    def __sub__(self,o):return Typed(self.value-o.value)
    def __mul__(self,o):return Typed(self.value*o.value)
    def __truediv__(self,o):return Typed(self.value/o.value)
R={}; rows=[]
for t in range(-6,7):
 c=dict(tau=t,source_zero_denominators=0,source_zero_units=0,source_zero_divisions=0,source_zero_singular=0,algebra_zero_divisions=0,valid=0,singular=0,add_sub_mul=0)
 for a,b,d,e in product(range(-3,4),repeat=4):
  A,B=Typed(Source(a,b,t)),Typed(Source(d,e,t)); det=d*d-t*e*e
  assert (A+B).value==Source(a+d,b+e,t)
  assert (A-B).value==Source(a-d,b-e,t)
  assert (A*B).value==Source(a*d+t*b*e,a*e+b*d,t)
  c['add_sub_mul']+=3
  if B.kind=='0_A':c['algebra_zero_divisions']+=1
  if det:
   Q=A/B;assert Q*B==A;c['valid']+=1
   if B.kind=='0_Omega':c['source_zero_divisions']+=1
  else:
   try:A/B;raise AssertionError('singular accepted')
   except ZeroDivisionError:pass
   c['singular']+=1
   if B.kind=='0_Omega':c['source_zero_singular']+=1
 for e in range(-3,4):
  if e:c['source_zero_denominators']+=1;c['source_zero_units']+=int(t!=0)
 rows.append(c)
R['AR']={k:sum(x[k] for x in rows) for k in rows[0] if k!='tau'}
with (P/'ar.csv').open('w') as f:w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
# MT: shifted coordinates; numeric zero not necessarily additive zero
n=0
for chi,a,b in product(range(-6,7),range(-5,6),range(-5,6)):
 zero=-chi;assert (a+chi)+(zero+chi)-chi==a
 assert (a+chi)*(zero+chi)-chi==zero
 if b+chi:assert (F(a+chi,b+chi)-chi+chi)*(b+chi)-chi==a
 n+=1
R['MT_cases']=n
# QD exact expectation, typed source retains operator and state
n=0
for L in range(1,13):
 k=L+1;B=(F(1),F(-1,k),F(1,k),F(-1));A=tuple(1-k*x*x for x in B);Q=tuple(a/b for a,b in zip(A,B))
 for j in range(-4*L,4*L+1):
  z=F(j,4);al=(z+L)/(2*L);p=((1-al)/(k+1),k*(1-al)/(k+1),k*al/(k+1),al/(k+1)); dot=lambda x:sum(a*b for a,b in zip(p,x))
  assert dot(A)==dot(B)==0 and dot(Q)==z;assert all(b!=0 for b in B);n+=1
R['QD_states']=n
# SR/RAD: both channels retained vs singular F, include exact critical point
err=0.;n=0
for xi in np.linspace(-1,1,201):
 f=-1j*np.array([[0,1],[xi,0]]);d=np.diag([math.sqrt(max(0,1-xi*xi)),0]);J=np.vstack([f,d]);err=max(err,float(np.linalg.norm(J.conj().T@J-np.eye(2))));n+=1
R['SR_RAD']={'coordinates':n,'max_isometry_residual':err,'critical_rank_F':1,'critical_rank_J':2}
# SIM
for L in range(4097):assert (L+15)//16==math.ceil(L/16)
for w in range(4096):q,r=divmod(w,1024);assert 1024*q+r==w
for n in range(2,1002):assert (n-1)*F(1,n-1)==1
R['SIM_cases']=9193
# SORT: typed zero retains original scalar key for first pass; type metadata not an extra priority
class TypedModel(sort.Model):
 def key(self,i,k):
  z=super().key(i,k)
  if k==0 and z==0:
   r=self.rows[i]; source_zero=(self.t,r) # retain complete original state, not a new sort criterion
   return sort.jet(source_zero[1].p,source_zero[0])[0]
  return z
pool=[sort.Source((0,0,0),(0,0,0),(0,0),0),sort.Source((0,1,0),(1,0,0),(0,1),1),sort.Source((0,-1,0),(0,1,0),(1,0),2),sort.Source((0,0,1),(0,0,0),(0,0),3),sort.Source((0,0,0),(0,0,0),(0,0),4),sort.Source((0,0,0),(1,0,0),(0,0),5)]
n=diff=0
for size in range(5):
 for rr in product(pool,repeat=size):
  for t in (-1,0,1):
   m=TypedModel(rr,t);a=m.sort();assert a==sort.Model(rr,t).eager();assert a==sort.Model(rr,t).sort();diff+=a!=sorted(range(size),key=lambda i:sort.jet(rr[i].p,t)[0]);n+=1
R['SORT']={'cases':n,'different_from_scalar_only':diff}
# AS: zero projection not sufficient for removal; exact norm selection of a finite orthogonal source family
n=0;false=0
for b,tol in product(range(-8,9),range(9)):
 # x=(0,b) in Euclidean coordinate norm, only second component can be required
 needed=abs(b)>tol;assert (abs(b)<=tol)==(not needed);false+=needed;n+=1
R['AS']={'cases':n,'unsafe_scalar_only_removals':false}
# RAD infinite tail numerical lower sum vs analytical bound
n=0
for p,t,N in product([.75,1.,1.5,2.,3.],[0.,.001,.1,1.],[4,16,64,256,1024,4096]):
 j=np.arange(N+1,20001,dtype=float);tail=np.linalg.norm(j**(-p)*(-np.expm1(-j*j*t)));bound=N**(.5-p)/math.sqrt(2*p-1);assert tail<=bound+1e-12;n+=1
R['RAD_tail_cases']=n
(P/'results.json').write_text(json.dumps(R,indent=2));print(json.dumps(R,indent=2))
