import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as sla, pandas as pd
from run import grid, P
rows=[]
for shape in [(8,8),(16,16),(6,6,6),(4,4,4,4),(3,3,3,3,3,3)]:
 for kind in ['tree','cyclic','cut']:
  n,es=grid(shape,kind,47);m=len(es)
  B=sp.csr_matrix((np.tile([-1.,1.],m),(np.repeat(np.arange(m),2),es.ravel())),shape=(m,n));L=(B.T@B).tocsc();mu=1/n**2;I=sp.eye(n,format='csc');A=L+mu*I;et=np.zeros(n);esrc=np.zeros(n);et[-1]=1;esrc[0]=1
  lu=sla.splu(A);u=lu.solve(et);v=lu.solve(esrc)
  # ONL-AR dual algebra: A+E I, E^2=0. Inversion gives u+E du.
  du=-lu.solve(u); dual_res=np.linalg.norm(A@du+u,np.inf)/max(1,np.linalg.norm(u,np.inf))
  # finite difference test on normalized fields, avoid scale of resolvent
  dnorm=(du*u[-1]-u*du[-1])/u[-1]**2;h=mu*1e-3;up=sla.spsolve(A+h*I,et);um=sla.spsolve(A-h*I,et)
  fd=(up/up[-1]-um/um[-1])/(2*h);fd_error=np.linalg.norm((fd-dnorm)*mu,np.inf)
  # OMNL split algebra (a+bE, E^2=1): channels e+ target, e- entrance.
  a=(u+v)/2;b=(u-v)/2;split_res=max(np.linalg.norm(A@a-(et+esrc)/2,np.inf),np.linalg.norm(A@b-(et-esrc)/2,np.inf))
  reciprocity=abs(u[0]-v[-1])/max(1,abs(u[0]),abs(v[-1]))
  # OONL signed local internal directions: equal/opposite contributions for each edge
  j=B@u;outflow=B.T@j;flux_balance=np.linalg.norm(outflow+mu*u-et,np.inf);global_balance=abs(mu*u.sum()-1)
  rows.append(dict(shape='x'.join(map(str,shape)),kind=kind,n=n,dual_relative_residual=dual_res,dual_scaled_fd_error=fd_error,split_residual=split_res,reciprocity_relative_error=reciprocity,flux_balance_residual=flux_balance,global_balance_error=global_balance))
d=pd.DataFrame(rows);d.to_csv(P/'algebra_checks.csv',index=False);print(d.max(numeric_only=True).to_string())
