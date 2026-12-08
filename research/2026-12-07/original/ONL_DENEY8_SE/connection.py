# Reconstruct models and independently check source Schur-complement identity.
from experiment import *
from scipy.linalg import solve
checks=[]
for c,lam,gap,geo in itertools.product([1,2,3],[0,1,2],[1,2],[1,2]):
 H=build(c,lam,gap,geo).astype(float)
 for z in [-1.,-2.,-4.]:
  A0=H[:2,:2]; T=H[:2,2:]; D0=H[2:,2:]; I0=np.eye(2)
  Sigma=T@solve(z*np.eye(len(D0))-D0,T.T,assume_a='sym')
  r1=solve(z*I0-A0-Sigma,I0,assume_a='sym'); r2=solve(z*np.eye(len(H))-H,np.eye(len(H))[:,:2],assume_a='sym')[:2]
  checks.append(dict(c=c,portal=lam,gap=gap,geo=geo,z=z,error=np.linalg.norm(r1-r2)))
save('resolvent.csv',checks)
print('resolvent',len(checks),max(r['error'] for r in checks))
print('portal off max range',max(r['higgs_range'] for r in rows if r['portal']==0))
print('portal on min range',min(r['higgs_range'] for r in rows if r['portal']>0))
print('initial energy min/max', min(r['initial_energy'] for r in rows),max(r['initial_energy'] for r in rows))
print('example',next(r for r in rows if r['c']==1 and r['portal']==1 and r['gap']==1 and r['geometry']==1))
print('min/max conditional geometry',min(r['K4_cond'] for r in traces if np.isfinite(r['K4_cond'])),max(r['K4_cond'] for r in traces if np.isfinite(r['K4_cond'])))
