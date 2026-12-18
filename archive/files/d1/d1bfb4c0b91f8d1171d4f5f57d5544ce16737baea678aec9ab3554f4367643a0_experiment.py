import numpy as np,json
from pathlib import Path
from fractions import Fraction as Q
# ONL jet product in R[e]/e^3; source projections only at output
class J:
 def __init__(self,a,b=0,c=0): self.v=tuple(map(Q,(a,b,c)))
 def __add__(self,o): return J(*(a+b for a,b in zip(self.v,o.v)))
 def __neg__(self): return J(*(-a for a in self.v))
 def __sub__(self,o): return self+-o
 def __mul__(self,o): return J(*(sum(self.v[i]*o.v[k-i] for i in range(k+1)) for k in range(3)))
 def eval(self,z): return sum(a*z**i for i,a in enumerate(self.v))
# Same net equity, different gross risk and curvature. Shock z dimensionless.
rows=[]
for name,A,L,dA,dL,cA,cL in [('A',100,100,0,0,0,0),('B',100,100,100,0,0,0),('C',100,100,0,0,-200,0),('D',100,100,-100,0,0,0)]:
 x=J(A,dA,cA)-J(L,dL,cL)
 rows.append(dict(name=name,jet=list(map(float,x.v)),shock_minus=float(x.eval(Q(-1,10))),shock_plus=float(x.eval(Q(1,10)))))
# Endogenous source feedback: z = s + beta*z^2, x=100*z loss.
# iterative arithmetic in jet ring gives local branch z=s+beta*s^2.
feedback=[]
for beta in [0,1,2,4]:
 s=J(0,1); z=J(0)
 for _ in range(4): z=s+J(beta)*z*z
 for shock in [.01,.05,.1]:
  disc=1-4*beta*shock
  exact=2*shock/(1+np.sqrt(disc)) if disc>=0 else None
  approx=float(z.eval(Q(str(shock))))
  feedback.append(dict(beta=beta,s=shock,jet=list(map(float,z.v)),exact=exact,approx=approx,error=abs(exact-approx) if exact is not None else None))
# adaptive activation: known source factor contributions, certify per-position error
rng=np.random.default_rng(11); n=128; m=1000
lam=.04*.8**np.arange(n); w=rng.normal(size=(m,n)); w/=np.linalg.norm(w,axis=1)[:,None]
terms=w*w*lam; exact=terms.sum(1); tol=1e-4; ranks=[]; errs=[]
for v,t in zip(w,terms):
 for k in range(n+1):
  bound=lam[k]*np.sum(v[k:]**2) if k<n else 0
  if bound<=tol: break
 ranks.append(k); errs.append(float(t[k:].sum())); assert errs[-1]<=bound+1e-14
out=dict(source_jets=rows,feedback=feedback,adaptive=dict(n=n,m=m,tol=tol,mean_rank=float(np.mean(ranks)),min_rank=min(ranks),max_rank=max(ranks),max_error=max(errs),term_reduction=1-float(np.mean(ranks))/n))
Path(__file__).with_name('results.json').write_text(json.dumps(out,indent=2));print(json.dumps(out,indent=2))
