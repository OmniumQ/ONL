import sympy as s
import itertools,json
from fractions import Fraction as F
import numpy as np
from pathlib import Path
out=Path(__file__).parent
res={}
a,b,c,x,y,z,e=s.symbols('a b c x y z epsilon',real=True)
add=lambda x,y:x+y-a
mul=lambda x,y:a+(x-a)*(y-a)
identities={'add_assoc':add(add(x,y),z)-add(x,add(y,z)), 'mul_assoc':mul(mul(x,y),z)-mul(x,mul(y,z)), 'distrib':mul(x,add(y,z))-add(mul(x,y),mul(x,z)), 'add_identity':add(x,a)-x,'mul_identity':mul(x,a+1)-x,'add_inverse':add(x,2*a-x)-a,'mul_inverse':mul(x,a+1/(x-a))-(a+1),'transition_cocycle':(x+a-b)+b-c-(x+a-c)}
res['symbolic']={k:str(s.simplify(v)) for k,v in identities.items()}
assert all(v=='0' for v in res['symbolic'].values())
vals=[F(-2),F(0),F(1,3),F(2),F(19,9),F(35555222,10000000)]
count=0
for n,u,v,w in itertools.product(vals,repeat=4):
 A=lambda u,v:u+v-n
 M=lambda u,v:n+(u-n)*(v-n)
 assert A(A(u,v),w)==A(u,A(v,w)) and M(M(u,v),w)==M(u,M(v,w)) and M(u,A(v,w))==A(M(u,v),M(u,w))
 count+=3
res['rational_exact_checks']=count
# No well-defined addition on sign-only projection: same input labels, distinct outputs
pairs=[(2*e,-e),(e,-e),(e,-2*e)]
res['projection_counterexamples']=[str(s.expand(u+v)) for u,v in pairs]
# 2D blow-up of f along y=c*x^2, source (a,b)
q=s.symbols('q',real=True)
f=x*x*y/(x**4+y*y)
res['path_limits']={str(v):str(s.simplify(f.subs({x:e,y:v*e**2}))) for v in [-2,-1,0,1,2]}
# source coordinate exact example, nonlinear changes of basis
n=F(19,9); u=F(3); v=F(4)
res['local_example']={'n':str(n),'add':str(u+v-n),'multiply':str(n+(u-n)*(v-n)),'ordinary_sum':str(u+v),'ordinary_product':str(u*v)}
# affine time dependent covariant derivative: x=S+A*u, D u=(xdot)/A
T=s.symbols('t',real=True); S=2+T*T; A=1+T*T; U=s.Function('u')(T); X=S+A*U
D=s.diff(U,T)+s.diff(A,T)/A*U+s.diff(S,T)/A
res['moving_frame_residual']=str(s.simplify(s.diff(X,T)-A*D))
# infinite series, analytic bounds via orthogonal projections
res['hilbert_projection']=[{'d':d,'visible_norm_squared':1-4.**(-d),'tail_norm_squared':4.**(-d)} for d in [2,3,4,10,20]]
# candidate selection: deterministic and softmax, tie discontinuity
res['selection']=[]
for target in [1.5,1.99,2,2.01,2.5]:
 costs=(np.array([1.,3.])-target)**2
 for beta in [1,10,100]:
  w=np.exp(-beta*(costs-costs.min()));w=w/w.sum()
  res['selection'].append({'target':target,'beta':beta,'P1':float(w[0]),'P3':float(w[1]),'mean':float(w@np.array([1.,3.]))})
# stable analytic tracking error for Lipschitz sinusoidal source
res['tracking']=[{'omega_tau':v,'gain':1/np.sqrt(1+v*v),'relative_error_amplitude':v/np.sqrt(1+v*v)} for v in [.001,.01,.1,1,10]]
(out/'results.json').write_text(json.dumps(res,ensure_ascii=False,indent=2))
print(json.dumps(res,ensure_ascii=False,indent=2))
