from fractions import Fraction as F
from itertools import product
import json,csv
from pathlib import Path
import numpy as np
out=Path(__file__).parent

def mul(x,y,t):
 a,b=x;c,d=y
 return (a*c+t*b*d,a*d+b*c)

def dot(x,y):return sum(a*b for a,b in zip(x,y))
counts={'algebra_invertible':0,'algebra_singular':0,'null_invertible':0,'null_singular':0,'fixed_operator_states':0,'projected_one_over_zero':0,'projected_zero_over_zero':0,'statevector_checks':0}
for t,c,d in product(range(-6,7),range(-3,4),range(-3,4)):
 det=c*c-t*d*d
 if c==0 and d!=0:counts['null_invertible' if det else 'null_singular']+=1
 for a,b in product(range(-3,4),repeat=2):
  if det==0:
   counts['algebra_singular']+=1;continue
  inv=(F(c,det),F(-d,det))
  assert mul((c,d),inv,t)==(1,0)
  assert mul(mul((a,b),inv,t),(c,d),t)==(a,b)
  counts['algebra_invertible']+=1
rows=[];maxerr=0;maxunit=0;maxpost=0
for L in range(1,13):
 k=L+1
 B=(F(1),F(-1,k),F(1,k),F(-1));inv=tuple(1/x for x in B)
 A=tuple(1-k*x*x for x in B);Q=tuple(a*i for a,i in zip(A,inv))
 assert Q==(-L,-L,L,L)
 K=np.diag(np.array(inv,float)/k); R=np.diag(np.sqrt(np.maximum(0,1-np.diag(K)**2)))
 U=np.block([[K,R],[R,-K]])
 maxunit=max(maxunit,float(np.max(np.abs(U.T@U-np.eye(8)))))
 for j in range(-4*L,4*L+1):
  target=F(j,4);alpha=(target+L)/(2*L)
  p=((1-alpha)/ (k+1),(1-alpha)*k/(k+1),alpha*k/(k+1),alpha/(k+1))
  assert sum(p)==1 and min(p)>=0
  assert dot(p,B)==0 and dot(p,A)==0
  assert dot(p,inv)==target and dot(p,Q)==target
  assert tuple(q*b for q,b in zip(Q,B))==A
  counts['fixed_operator_states']+=1;counts['projected_one_over_zero']+=1;counts['projected_zero_over_zero']+=1
  var1=dot(p,[x*x for x in inv])-target**2;var0=L*L-target**2
  success=dot(p,[x*x/k**2 for x in inv]);assert success==F(k*k-k+1,k*k)
  psi=np.sqrt(np.array(p,float)); Bn=np.diag(np.array(B,float)); An=np.diag(np.array(A,float)); In=np.linalg.inv(Bn)
  actual=[psi@Bn@psi,psi@An@psi,psi@In@psi,psi@(An@In)@psi]
  maxerr=max(maxerr,max(abs(x-y) for x,y in zip(actual,[0,0,float(target),float(target)])))
  v=U@np.r_[psi,np.zeros(4)];maxpost=max(maxpost,abs(float(v[:4]@v[:4])-float(success)))
  counts['statevector_checks']+=1
  rows.append(dict(L=L,target=str(target),p0=str(p[0]),p1=str(p[1]),p2=str(p[2]),p3=str(p[3]),mean_B='0',mean_A='0',mean_inv=str(target),mean_quotient=str(target),variance_inv=str(var1),variance_quotient=str(var0),filter_success=str(success)))
# Noncommuting source pair, both zero expectations, order changes quotient.
X=np.array([[0,1],[1,0]],complex);Y=np.array([[0,-1j],[1j,0]]);Z=np.diag([1,-1]);psi=np.array([1,1j])/np.sqrt(2)
assert np.allclose([psi.conj()@X@psi,psi.conj()@Z@psi],[0,0]);assert np.allclose(psi.conj()@X@Z@psi,-1j);assert np.allclose(psi.conj()@Z@X@psi,1j)
# Singular nonzero zero-mean B: no inverse; equation QB=A may have zero or many solutions.
B=np.diag([1.,-1.,0.]);A=np.eye(3); assert np.linalg.matrix_rank(B)==2;assert np.linalg.norm(np.linalg.pinv(B)@B-A)==1
# two distinct solutions to QB=B
assert np.allclose(np.eye(3)@B,B);assert np.allclose(np.diag([1,1,7])@B,B)
with (out/'results.csv').open('w') as f:
 w=csv.DictWriter(f,fieldnames=rows[0].keys());w.writeheader();w.writerows(rows)
res=dict(counts=counts,max_statevector_error=maxerr,max_dilation_unitarity_error=maxunit,max_postselection_error=maxpost,noncommuting={'XZ':'-i','ZX':'i'},singular_example='rank 2, inverse nonexistent, QB=I unsolvable, QB=B nonunique',numpy=np.__version__)
(out/'summary.json').write_text(json.dumps(res,indent=2)); print(json.dumps(res,indent=2))
