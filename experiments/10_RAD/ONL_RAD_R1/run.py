import numpy as np, scipy.linalg as la, csv, json, time
from pathlib import Path
P=Path(__file__).parent; rng=np.random.default_rng(20261208)
def save(name,rows):
 with (P/name).open('w',newline='') as f:
  w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
def norm(x):return float(la.norm(x))
# 1. Rank-crossing data: 12 random orthogonal bases, 9 singular values, 3 noise scales.
rows=[]
for trial in range(12):
 U=la.qr(rng.normal(size=(8,8)))[0]; V=la.qr(rng.normal(size=(8,8)))[0]
 v=rng.normal(size=8); v/=norm(v); p=v+.02*rng.normal(size=8); p0=np.zeros(8)
 for sig in [1,.3,.1,.03,.01,.001,1e-6,1e-12,0]:
  sv=np.array([1,.8,.6,.4,.2,.1,.05,sig]); T=(U*sv)@V.T; D=(V*np.sqrt(np.maximum(0,1-sv**2)))@V.T
  iso=norm(T.T@T+D.T@D-np.eye(8));
  for noise in [0,1e-5,1e-3]:
   b=T@v+noise*rng.normal(size=8); lam=.01
   # Same observations, prior only for explicitly prior-based methods.
   methods={'pinv':la.pinv(T,rtol=1e-14)@b,'tsvd':la.pinv(T,rtol=.01)@b,'ridge':la.solve(T.T@T+lam**2*np.eye(8),T.T@b,assume_a='pos'), 'SR_prior':T.T@b+D.T@D@p,'ridge_prior':p+la.solve(T.T@T+lam**2*np.eye(8),T.T@(b-T@p),assume_a='pos'),'tsvd_prior':p+la.pinv(T,rtol=.01)@(b-T@p)}
   for method,x in methods.items():rows.append(dict(trial=trial,sigma=sig,noise=noise,method=method,error=norm(x-v),residual=norm(T@x-b),prior_error=norm(p-v),isometry_defect=iso))
save('inverse.csv',rows)
# 2. Matrix ODE: exact manufactured rank-changing path. A, B skew generators in moving basis.
# Y=U(t) diag(s(t)) V(t)^T; fixed 3 modes, 3 transient modes, 2 weak modes.
def rk4(fun,t,y,h):
 k1=fun(t,y);k2=fun(t+h/2,y+h*k1/2);k3=fun(t+h/2,y+h*k2/2);k4=fun(t+h,y+h*k3);return y+h*(k1+2*k2+2*k3+k4)/6

def svdcut(y,tol,cap=None,fixed=None):
 u,s,vh=la.svd(y,full_matrices=False); tail=np.sqrt(np.r_[np.cumsum(s[::-1]**2)[::-1],0]); r=fixed if fixed is not None else int(np.flatnonzero(tail<=tol)[0]); r=max(1,min(r,len(s),cap if cap else len(s))); return (u[:,:r]*s[:r])@vh[:r],u[:,:r],vh[:r].T,r,float(tail[r])

def orth(x):
 u,s,_=la.svd(x,full_matrices=False);return u[:,s>max(1e-12,s[0]*1e-12)] if len(s) else u

def setup(n,case):
 U=la.qr(rng.normal(size=(n,n)))[0]; V=la.qr(rng.normal(size=(n,n)))[0]; a=np.zeros((n,n)); b=a.copy();
 for i in range(0,n-1,2):a[i,i+1]=.2+.1*i/n;a[i+1,i]=-a[i,i+1];b[i,i+1]=.4+.1*i/n;b[i+1,i]=-b[i,i+1]
 A=U@a@U.T;B=V@b@V.T
 # Use analytic rotations for only first 8 columns, derivative exact.
 def rot(Q,K,t):
  C=Q[:,:8].copy()
  for j in range(0,8,2):
   w=K[j,j+1]; c=np.cos(w*t); s=np.sin(w*t); C[:,j]=c*Q[:,j]-s*Q[:,j+1]; C[:,j+1]=s*Q[:,j]+c*Q[:,j+1]
  return C
 def ref(t):
  # transient channels start at rank zero and vanish again
  z=np.sin(np.pi*t/2); dz=np.pi/2*np.cos(np.pi*t/2)
  s=np.array([1,.65,.25,.3*z*z,.16*z*z,.08*z*z,.006*z*z,.003*z*z]); ds=np.r_[np.zeros(3),2*z*dz*np.array([.3,.16,.08,.006,.003])]
  X=rot(U,a,t);W=rot(V,b,t);Y=(X*s)@W.T; dY=A@Y-Y@B+(X*ds)@W.T;return Y,dY
 gamma={'linear':.4,'nonlinear':.4,'stiff':20}[case];nl=.4 if case=='nonlinear' else 0
 def F(t,Y):
  R,dR=ref(t); e=Y-R;return dR+A@e-e@B-gamma*e+nl*np.tanh(e)
 return ref,F

def bug(t,Y,h,F,tol,enrich):
 U,s,Vh=la.svd(Y,full_matrices=False); r=max(1,int(np.sum(s>1e-11)));U=U[:,:r];V=Vh[:r].T
 K=rk4(lambda t,k:F(t,k@V.T)@V,t,Y@V,h);L=rk4(lambda t,l:F(t,U@l.T).T@U,t,Y.T@U,h)
 X=orth(np.column_stack((U,K)));W=orth(np.column_stack((V,L)))
 if enrich:
  # Midpoint defect probe: full vector field, new normal-normal directions. Count dense cost.
  mid=Y+h/2*F(t,Y); f=F(t+h/2,mid); N=f-X@(X.T@f);N=N-(N@W)@W.T
  _,N1,N2,k,tail=svdcut(h*N,tol/2,cap=4)
  if norm(h*N)>tol/2:X=orth(np.column_stack((X,N1)));W=orth(np.column_stack((W,N2)))
 S=rk4(lambda t,s:X.T@F(t,X@s@W.T)@W,t,X.T@Y@W,h); Ynew=X@S@W.T
 return Ynew,X.shape[1],W.shape[1]

rows=[]; traces=[]
for n in [16,32]:
 for case in ['linear','nonlinear','stiff']:
  ref,F=setup(n,case)
  for steps in [40,80,160]:
   h=2/steps;tol=1e-3*h
   for method in ['full_RK4','fixed_rank3','step_truncate','BUG_basic','RAD_defect']:
    Y=ref(0)[0]; t0=time.perf_counter(); ranks=[]; maxerr=0.; maxbasis=0; totaldiscard=0.; fcount=0
    for k in range(steps):
     t=k*h
     if method.startswith('BUG') or method=='RAD_defect':
      z,a,b=bug(t,Y,h,F,tol,method=='RAD_defect');maxbasis=max(maxbasis,a,b);fcount+=14 if method=='RAD_defect' else 12
     else:z=rk4(F,t,Y,h);fcount+=4
     if method=='full_RK4':Y=z;r=n;d=0
     else:Y,_,_,r,d=svdcut(z,tol,fixed=3 if method=='fixed_rank3' else None)
     ranks.append(r);totaldiscard+=d;err=norm(Y-ref(t+h)[0]);maxerr=max(maxerr,err)
     if n==32 and case=='nonlinear' and steps==80:traces.append(dict(method=method,t=t+h,rank=r,error=err,discard=d))
    rows.append(dict(n=n,case=case,steps=steps,method=method,final_error=norm(Y-ref(2)[0]),max_error=maxerr,mean_rank=float(np.mean(ranks)),max_rank=max(ranks),max_basis=maxbasis,discard_sum=totaldiscard,field_evals=fcount,seconds=time.perf_counter()-t0))
save('dynamics.csv',rows);save('rank_trace.csv',traces)
# 3. Quantum: coherent amplitude damping + unitary step; exact channel via Liouvillian exponential.
rows=[]
for n in [2,4,8]:
 H=rng.normal(size=(n,n))+1j*rng.normal(size=(n,n));H=(H+H.conj().T)/(2*n);L=np.diag(np.sqrt(np.arange(1,n)),1)*.35; I=np.eye(n); C=L.conj().T@L
 G=-1j*(np.kron(I,H)-np.kron(H.T,I))+np.kron(L.conj(),L)-.5*(np.kron(I,C)+np.kron(C.T,I)); psi=rng.normal(size=n)+1j*rng.normal(size=n);psi/=norm(psi);R=np.outer(psi,psi.conj());R0=R.copy()
 for steps in [20,80]:
  h=2/steps; E=la.expm(h*G); true=(la.expm(2*G)@R0.flatten(order='F')).reshape((n,n),order='F')
  for method in ['full','fixed1','adaptive_PSD']:
   R=R0.copy(); rankmax=1; min_eig=0; trace_err=0; tail_sum=0; maxbound=0
   for k in range(steps):
    Z=(E@R.flatten(order='F')).reshape((n,n),order='F');Z=(Z+Z.conj().T)/2
    if method!='full':
     s,U=la.eigh(Z);s=np.maximum(s[::-1],0);U=U[:,::-1];tail=np.r_[np.cumsum(s[::-1])[::-1],0];r=1 if method=='fixed1' else max(1,int(np.flatnonzero(tail<=h*1e-3)[0]));d=float(tail[r]);R=(U[:,:r]*(s[:r]/sum(s[:r])))@U[:,:r].conj().T;tail_sum+=d
    else:R=Z;r=n
    rankmax=max(rankmax,r);min_eig=min(min_eig,float(la.eigvalsh(R)[0]));trace_err=max(trace_err,abs(np.trace(R).real-1));
    target=(la.expm((k+1)*h*G)@R0.flatten(order='F')).reshape((n,n),order='F') if n<=4 else None
    if target is not None:maxbound=max(maxbound,float(sum(abs(la.eigvalsh((R-target+R.conj().T-target.conj().T)/2)))/2-tail_sum))
   err=float(sum(abs(la.eigvalsh((R-true+R.conj().T-true.conj().T)/2)))/2); rows.append(dict(n=n,steps=steps,method=method,trace_distance=err,tail_bound=tail_sum,max_rank=rankmax,min_eig=min_eig,trace_error=trace_err,bound_violation=max(maxbound,err-tail_sum)))
save('quantum.csv',rows)
print('DONE', {f.name:sum(1 for _ in f.open())-1 for f in P.glob('*.csv')})
