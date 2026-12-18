from model1 import *
def solve_moving(n,lam,scalar=False,rtol=2e-10):
 g=.5;j=2*np.arange(n);d=j+.5;o=np.sqrt((j[:-1]+1)*(j[:-1]+2))/2;X=diags([o,d,o],[-1,0,1],format='csr');P2=diags([-o,d,-o],[-1,0,1],format='csr');I=eye(n,format='csr');D=diags([1j*o,-1j*o],[-1,1],format='csr');D=kron(D,I)+kron(I,D);Q=kron(X,I,format='csr');C=kron(I,X,format='csr');W=kron(X,X,format='csr');K=(kron(P2,I,format='csr')+kron(I,P2,format='csr'))/2;V=(Q+C+g*W)/2
 _,v=eigsh(K+V,k=1,which='SA',tol=1e-12,v0=np.ones(n*n));z=v[:,0].astype(complex)
 def calc(A,z):
  k=K@z;q=Q@z;c=C@z;w=W@z;s=np.exp(-3*A);p=(q+c+g*s*w)/2;m=np.array([s*np.vdot(z,q).real-.5,s*np.vdot(z,c).real-.5,s*s*np.vdot(z,w).real-.25]);F,G=fgrad(m,scalar);e=s*np.vdot(z,k).real;rho=.1+e+s*np.vdot(z,p).real+lam*F;H=np.sqrt(rho/3);he=(k+p+lam*(G[0]*q+G[1]*c+s*G[2]*w))/H+1.5*(D@z);return H,e,rho,he,m,F
 def rhs(A,y):
  H,e,rho,he,m,F=calc(A,y[:-1]);return np.r_[-1j*he,6*e]
 grid=np.linspace(0,np.log(2),129);tic=time.perf_counter();sol=solve_ivp(rhs,[0,grid[-1]],np.r_[z,0j],t_eval=grid,rtol=rtol,atol=rtol/100,method='DOP853');assert sol.success;rho0=calc(0,z)[2];rows=[]
 for A,y in zip(grid,sol.y.T):
  H,e,rho,he,m,F=calc(A,y[:-1]);zz=y[:-1].reshape(n,n);edge=np.linalg.norm(np.r_[zz[-1,:],zz[:-1,-1]]);rows.append([A,H,rho,rho+y[-1].real-rho0,abs(np.vdot(y[:-1],y[:-1]).real-1),*m,F,edge])
 r=np.array(rows);end=sol.y[:-1,-1].reshape(n,n);s=np.linalg.svd(end,compute_uv=False);rank=int(np.flatnonzero(np.r_[np.cumsum(s[::-1]**2)[::-1],0]<=1e-12)[0]);return dict(n=n,lam=lam,scalar=scalar,H_initial=r[0,1],H_final=r[-1,1],continuity_max=float(np.max(abs(r[:,3]))),norm_max=float(np.max(r[:,4])),edge_max=float(np.max(r[:,-1])),F_final=r[-1,-2],moments_final=r[-1,5:8].tolist(),nfev=sol.nfev,rank_1e_6=rank,dense=n*n,factor=rank*(2*n+1),seconds=time.perf_counter()-tic),r,end
if __name__=='__main__':
 out={'runs':{}};hist=[];ends={}
 for label,n,lam,scalar in [('base12',12,0,False),('base20',20,0,False),('base32',32,0,False),('full12',12,.1,False),('full20',20,.1,False),('full32',32,.1,False),('half32',32,.05,False),('scalar32',32,.1,True),('full48',48,.1,False),('base48',48,0,False)]:
  r,h,z=solve_moving(n,lam,scalar);out['runs'][label]=r;ends[label]=z;hist.extend([[label,*row] for row in h]);print(label,r,flush=True);(P/'moving_results.json').write_text(json.dumps(out,indent=2))
 def dist(a,b):
  n=max(len(a),len(b));a=np.pad(a,((0,n-len(a)),(0,n-len(a))));b=np.pad(b,((0,n-len(b)),(0,n-len(b))));ov=np.vdot(a,b);return float(np.linalg.norm(a*ov/abs(ov)-b))
 out['distances']={k:dist(ends[a],ends[b]) for k,a,b in [('base_refine20_32','base20','base32'),('full_refine20_32','full20','full32'),('base_refine32_48','base32','base48'),('full_refine32_48','full32','full48'),('coupling_effect','base48','full48'),('geometry_effect','scalar32','full32')]};(P/'moving_results.json').write_text(json.dumps(out,indent=2));np.savez_compressed(P/'moving_states.npz',**ends)
 with (P/'moving_history.csv').open('w') as f:
  w=csv.writer(f);w.writerow(['case','A','H','rho','continuity','norm_err','m1','m2','m3','F','edge']);w.writerows(hist)
 print(out['distances'],flush=True)
