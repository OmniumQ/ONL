import itertools as it, math, json
from pathlib import Path
# Independent geometric test on finite source fibers, same metric in all models.
from test import U,S,models,T
import numpy as np
out={}
for m in models:
 n=0; triangle=0; altered=0
 for c in range(3):
  def vec(e):
   l,u,s,r,t=e; rho={'i':.5,'s':1.,'o':2.}[r]; theta=t*math.pi/4
   return np.array([('−2','−1','−0','Ω₀','+0','+1','+2').index(l),u,s,rho*math.cos(theta),rho*math.sin(theta)])
  D=np.array([[np.linalg.norm(vec(T(a,m,c))-vec(T(b,m,c))) for b in U] for a in U]); assert np.allclose(D,D.T) and np.allclose(np.diag(D),0)
  idx=[[i for i,e in enumerate(U) if e in a] for a in S[1:]]
  H=np.array([[max(D[np.ix_(a,b)].min(axis=0).max(),D[np.ix_(a,b)].min(axis=1).max()) for b in idx] for a in idx]);assert np.allclose(H,H.T) and np.allclose(np.diag(H),0)
  for k in range(len(idx)):
   assert np.all(H<=H[:,k,None]+H[None,k,:]+1e-10);triangle+=H.size
  n+=H.size
  if c==0: base=H
  else: altered+=int(np.sum(abs(H-base)>1e-10))
 out[m]={'hausdorff_pairs':n,'triangle_checks':triangle,'changed_from_condition0':altered}
Path(__file__).with_name('geometry_sets.json').write_text(json.dumps(out,indent=2))
