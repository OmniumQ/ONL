import numpy as np, json, csv, time
from scipy.sparse import eye,kron,diags
from scipy.sparse.linalg import eigsh
from scipy.integrate import solve_ivp
from root_r03 import tri, SIG, E
from pathlib import Path
P=Path(__file__).parent
# shared state, seven representation maps (ROOT A/B/C/D, ONL/OMNL/OONL)
def views(m):
 a=m.mean(); q=np.tanh(m[2]); I=np.eye(2); D=np.einsum('k,kij->ij',m,SIG)
 return [np.array([[a]]),a*I+m[0]*E,a*np.eye(3)+tri(m[None,:],q)[0],a*I+D,a*I+m[0]*E,a*I+m[1]*SIG[0],a*I+D]
def fgrad(m,scalar=False):
 a=m.mean(); x,y,z=m; q=np.tanh(z); dq=1-q*q
 if scalar:return a*a/2,np.full(3,a/3)
 t=tri(m[None,:],q)[0]; d=np.zeros((3,3,3));d[0,0,0]=.5;d[0,2,2]=-.5;d[1,1,1]=.5;d[1,2,2]=-.5
 d[2,0,1]=d[2,1,0]=.22+.05*q+.05*dq*z;d[0,1,2]=d[0,2,1]=.22-.05*q;d[2,1,2]=d[2,2,1]=-.05*dq*x;d[1,0,2]=d[1,2,0]=.15
 F=a*a/2+(x*x+y*y+2*(m@m)+np.sum(t*t)/3)/14
 G=np.full(3,a/3)+(np.array([x,y,0])+2*m+np.einsum('ij,kij->k',t,d)/3)/7
 return F,G

def solve(n,lam,scalar=False,rtol=2e-9):
 g=.5;j=2*np.arange(n);d=j+.5;o=np.sqrt((j[:-1]+1)*(j[:-1]+2))/2; X=diags([o,d,o],[-1,0,1],format='csr'); P2=diags([-o,d,-o],[-1,0,1],format='csr'); I=eye(n,format='csr');Q=kron(X,I,format='csr');C=kron(I,X,format='csr');W=kron(X,X,format='csr');K=(kron(P2,I,format='csr')+kron(I,P2,format='csr'))/2;V=(Q+C+g*W)/2
 _,v=eigsh(K+V,k=1,which='SA',tol=1e-12,v0=np.ones(n*n));z=v[:,0].astype(complex)
 def calc(A,z):
  k=K@z;q=Q@z;c=C@z;w=W@z;p=(q+c+g*w)/2;m=np.array([np.vdot(z,q).real-.5,np.vdot(z,c).real-.5,np.vdot(z,w).real-.25]); F,G=fgrad(m,scalar);e=np.exp(-6*A)*np.vdot(z,k).real;rho=.1+e+np.vdot(z,p).real+lam*F;H=np.sqrt(rho/3);he=np.exp(-3*A)*k+np.exp(3*A)*(p+lam*(G[0]*q+G[1]*c+G[2]*w));return H,e,rho,he,m,F
 def rhs(A,y):
  H,e,rho,he,m,F=calc(A,y[:-1]);return np.r_[-1j*he/H,6*e]
 grid=np.linspace(0,np.log(2),129);tic=time.perf_counter();sol=solve_ivp(rhs,[0,grid[-1]],np.r_[z,0j],t_eval=grid,rtol=rtol,atol=rtol/100,method='DOP853');assert sol.success;rho0=calc(0,z)[2];rows=[]
 for A,y in zip(grid,sol.y.T):
  H,e,rho,he,m,F=calc(A,y[:-1]);zz=y[:-1].reshape(n,n);edge=np.linalg.norm(np.r_[zz[-1,:],zz[:-1,-1]]);rows.append([A,H,rho,rho+y[-1].real-rho0,abs(np.vdot(y[:-1],y[:-1]).real-1),*m,F,edge])
 r=np.array(rows);end=sol.y[:-1,-1].reshape(n,n);s=np.linalg.svd(end,compute_uv=False);rank=int(np.flatnonzero(np.r_[np.cumsum(s[::-1]**2)[::-1],0]<=1e-12)[0]);return dict(n=n,lam=lam,scalar=scalar,H_initial=r[0,1],H_final=r[-1,1],continuity_max=float(np.max(abs(r[:,3]))),norm_max=float(np.max(r[:,4])),edge_max=float(np.max(r[:,-1])),F_final=r[-1,-2],moments_final=r[-1,5:8].tolist(),nfev=sol.nfev,rank_1e_6=rank,dense=n*n,factor=rank*(2*n+1),seconds=time.perf_counter()-tic),r,end

def main():
 rng=np.random.default_rng(21);err=ge=0
 for m in rng.normal(size=(100,3)):
  f,grad=fgrad(m);err=max(err,abs(f-np.mean([np.linalg.norm(x)**2/x.shape[0] for x in views(m)])/2));h=1e-5;num=np.array([(fgrad(m+h*v)[0]-fgrad(m-h*v)[0])/(2*h) for v in np.eye(3)]);ge=max(ge,max(abs(num-grad)))
 print('checks',err,ge,flush=True);out={'views_error':err,'gradient_fd_error':ge,'runs':{}};assert err<1e-12 and ge<1e-8;hist=[];ends={}
 for label,n,lam,scalar in [('base12',12,0,False),('base20',20,0,False),('base32',32,0,False),('full12',12,.1,False),('full20',20,.1,False),('full32',32,.1,False),('half32',32,.05,False),('scalar32',32,.1,True),('tight32',32,.1,False)]:
  r,h,z=solve(n,lam,scalar,2e-11 if label=='tight32' else 2e-9);out['runs'][label]=r;ends[label]=z;hist.extend([[label,*row] for row in h]);print(label,r,flush=True);(P/'results.json').write_text(json.dumps(out,indent=2))
 def dist(a,b):
  n=max(len(a),len(b));a=np.pad(a,((0,n-len(a)),(0,n-len(a))));b=np.pad(b,((0,n-len(b)),(0,n-len(b))));ov=np.vdot(a,b);return float(np.linalg.norm(a*ov/abs(ov)-b))
 out['distances']={k:dist(ends[a],ends[b]) for k,a,b in [('base_refine','base20','base32'),('full_refine','full20','full32'),('coupling_effect','base32','full32'),('geometry_effect','scalar32','full32'),('time_tol','full32','tight32')]};(P/'results.json').write_text(json.dumps(out,indent=2));np.savez_compressed(P/'states.npz',**ends)
 with (P/'history.csv').open('w') as f:
  w=csv.writer(f);w.writerow(['case','A','H','rho','continuity','norm_err','m1','m2','m3','F','edge']);w.writerows(hist)
 print(out['distances'],flush=True)
if __name__=='__main__':main()
