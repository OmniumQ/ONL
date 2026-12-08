import numpy as np, csv, json, time
from pathlib import Path
from scipy.linalg import svd
from scipy.integrate import solve_ivp
from scipy.special import zeta
P=Path(__file__).parent
rng=np.random.default_rng(82126)
def save(name,rows):
 with (P/(name+'.csv')).open('w') as f:
  w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
def norm(x):return np.linalg.norm(x)
# l2 heat semigroup: exact coefficients and certified infinite tail bound.
rows=[]
for p in [.75,1,1.5,2,3]:
 for t in [.001,.01,.1,1]:
  for n in [8,16,32,64,128,256]:
   j=np.arange(n+1,200001,dtype=float);tail=np.sum(j**(-2*p)*(-np.expm1(-j*j*t))**2)
   # j>200000 remaining tail upper bound; estimate interval, not exact infinite tail.
   rem=200000**(1-2*p)/(2*p-1); bound=n**(1-2*p)/(2*p-1)
   assert tail<=bound+1e-15
   rows.append(dict(p=p,t=t,N=n,tail_lower=np.sqrt(tail),tail_upper=np.sqrt(min(bound,tail+rem)),certificate=np.sqrt(bound)))
save('infinite',rows)
# nonlinear chart Phi(a,b)=(a,ab), a=t, b smooth. At a=0 recover b from derivative.
# divided-difference source: b(t)=integral_0^1 y'(st) ds, Gauss quadrature.
x,w=np.polynomial.legendre.leggauss(12);x=(x+1)/2;w=w/2
rows=[]
for k in [.3,1,3,7]:
 for t in [-.1,-.01,-1e-4,-1e-8,0,1e-8,1e-4,.01,.1]:
  b=lambda a: np.cos(k*a)+.2*np.sin(2*k*a)
  db=lambda a: -k*np.sin(k*a)+.4*k*np.cos(2*k*a)
  dy=lambda a:b(a)+a*db(a)
  exact=b(t)
  for noise in [0,1e-8,1e-5]:
   # same deterministic uniform error bound on samples; independent y error and derivative sample errors.
   ey=noise*rng.uniform(-1,1); ed=noise*rng.uniform(-1,1,len(x))
   q=np.dot(w,dy(x*t)+ed); q0=np.dot(w,dy(x*t))
   direct=(t*exact+ey)/t if t else np.nan
   assert abs(q-q0)<=noise+1e-14
   rows.append(dict(k=k,t=t,noise=noise,direct_error=abs(direct-exact),source_error=abs(q-exact),quadrature_error=abs(q0-exact),source_bound=noise+abs(q0-exact)))
save('nonlinear',rows)
# stiff matrix dynamics diagonal dissipative, independent source; no exact trajectory inside field.
# Y'= -lambda_ij Y + B, closed-form steady Y*=B/lambda. exact exponential update and BE.
rows=[]
n=24;ii=np.arange(n)/max(n-1,1); B=rng.normal(size=(n,n)); Y0=rng.normal(size=(n,n));
for kap in [10,100,1000,10000]:
 lam=1+kap*(ii[:,None]+ii[None,:])/2; steady=B/lam
 exact=steady+np.exp(-lam)*(Y0-steady)
 for steps in [10,20,40,80,160]:
  h=1/steps
  for method in ['RK4','BE','exp']:
   z=-h*lam
   R={'RK4':1+z+z*z/2+z**3/6+z**4/24,'BE':1/(1-z),'exp':np.exp(z)}[method]
   # scalar update factors applied to matrix; flag predicted overflow before integration
   if steps*np.log(max(1,np.max(abs(R))))>300:
    err=float('inf'); status='overflow_predicted'
   else:
    y=Y0.copy()
    for _ in range(steps): y=steady+R*(y-steady)
    err=norm(y-exact)/norm(exact);status='stable' if np.max(abs(R))<=1 else 'unstable'
   rows.append(dict(kappa=kap,steps=steps,method=method,max_amplification=np.max(abs(R)),relative_error=err,status=status))
save('stiff',rows)
# orthogonal factor tools for dense-reference midpoint BUG and normal defect augmentation.
def orth(A):
 U,s,V=svd(A,full_matrices=False);return U[:,s>max(1e-13,1e-12*s[0])] if len(s) and s[0]>0 else U[:,:0]
def factors(Y,tol=1e-9):
 U,s,V=svd(Y,full_matrices=False);r=max(1,int(np.sum(s>tol)));return U[:,:r],V[:r].T
# truncation uses Frobenius tail budget
def trunc(Y,tol):
 U,s,V=svd(Y,full_matrices=False);tail=np.sqrt(np.r_[np.cumsum(s[::-1]**2)[::-1],0]);r=max(1,int(np.argmax(tail<=tol)));return (U[:,:r]*s[:r])@V[:r],r

def rk4(f,t,Y,h):
 a=f(t,Y);b=f(t+h/2,Y+h*a/2);c=f(t+h/2,Y+h*b/2);d=f(t+h,Y+h*c);return Y+h*(a+2*b+2*c+d)/6

def gal(f,t,Y,h,U,V):
 S=U.T@Y@V
 return U@rk4(lambda t,s:U.T@f(t,U@s@V.T)@V,t,S,h)@V.T

def midpoint(f,t,Y,h,rad,tol):
 U,V=factors(Y); K=rk4(lambda t,k:f(t,k@V.T)@V,t,Y@V,h/2); L=rk4(lambda t,l:f(t,U@l.T).T@U,t,Y.T@U,h/2)
 Uh=orth(np.c_[U,K]);Vh=orth(np.c_[V,L]);Yh=gal(f,t,Y,h/2,Uh,Vh)
 G=f(t+h/2,Yh);Ubar=orth(np.c_[Uh,h*G@Vh]);Vbar=orth(np.c_[Vh,h*G.T@Uh]);extra=0
 if rad:
  # normal component relative to augmented bases; add enough singular directions to meet h*tail budget
  N=G-Ubar@(Ubar.T@G);N=N-(N@Vbar)@Vbar.T
  a,s,b=svd(N,full_matrices=False);tail=h*np.sqrt(np.r_[np.cumsum(s[::-1]**2)[::-1],0]);q=int(np.argmax(tail<=tol));extra=q
  if q:Ubar=orth(np.c_[Ubar,a[:,:q]]);Vbar=orth(np.c_[Vbar,b[:q].T])
 out=gal(f,t,Y,h,Ubar,Vbar);Ynew,r=trunc(out,tol)
 return Ynew,r,max(Ubar.shape[1],Vbar.shape[1]),extra
rows=[]
for n in [12,24]:
 U,_=np.linalg.qr(rng.normal(size=(n,n)));V,_=np.linalg.qr(rng.normal(size=(n,n)));A=U@np.diag(-np.linspace(.1,2,n))@U.T;C=V@np.diag(-np.linspace(.1,1,n))@V.T
 Y0=U[:,:1]@V[:,:1].T
 for kind in ['normal_birth','rotating','nonlinear']:
  B=U[:,1:5]@np.diag([1,.2,.05,.01])@V[:,1:5].T
  if kind=='rotating': B=rng.normal(size=(n,2))@rng.normal(size=(2,n))/n
  def f(t,y):
   return A@y+y@C+np.cos(2*t)*B+(.3*np.tanh(y) if kind=='nonlinear' else 0)
  ref=solve_ivp(lambda t,y:f(t,y.reshape(n,n)).ravel(),[0,1],Y0.ravel(),rtol=1e-11,atol=1e-13,method='DOP853').y[:,-1].reshape(n,n)
  for steps in [10,20,40,80]:
   for tol in [1e-5,1e-3]:
    for method in ['midpoint_BUG','RAD_normal','dense_RK4_SVD']:
     y=Y0.copy();rs=[];bs=[];qs=[];start=time.perf_counter()
     for k in range(steps):
      h=1/steps;t=k*h
      if method=='dense_RK4_SVD':y,r=trunc(rk4(f,t,y,h),tol);b=n;q=0
      else:y,r,b,q=midpoint(f,t,y,h,method=='RAD_normal',tol)
      rs.append(r);bs.append(b);qs.append(q)
     rows.append(dict(n=n,kind=kind,steps=steps,tol=tol,method=method,error=norm(y-ref)/norm(ref),mean_rank=np.mean(rs),max_basis=max(bs),added=sum(qs),seconds=time.perf_counter()-start))
save('midpoint',rows)
# 4-mode two-level hierarchical SVD: leaf projections first, then parent split in compressed leaf space.
# sequential orthogonal losses are mutually orthogonal; exact squared error identity.
rows=[]
for n in [4,6,8]:
 for seed in range(4):
  # nonorthogonal CP plus dense perturbation
  X=sum(np.einsum('i,j,k,l->ijkl',*[rng.normal(size=n) for _ in range(4)])/(j+1) for j in range(6));X+=.01*rng.normal(size=X.shape);X/=norm(X)
  for r in [1,2,3,4]:
   # Counterexample check: top-down projections need not preserve the previous subspace.
   u,s,v=svd(X.reshape(n*n,n*n),full_matrices=False);Y=((u[:,:r]*s[:r])@v[:r]).reshape(X.shape);badloss=np.sum(s[r:]**2)
   for mode in range(4):
    mat=np.moveaxis(Y,mode,0).reshape(n,-1);a,b,c=svd(mat,full_matrices=False);badloss+=np.sum(b[r:]**2);Y=np.moveaxis(((a[:,:r]*b[:r])@c[:r]).reshape(np.moveaxis(Y,mode,0).shape),0,mode)
   discrepancy=abs(norm(X-Y)**2-badloss)
   # Bottom-up: orthogonal compression into the leaf bases, then parent SVD in that space.
   core=X.copy();bases=[];loss=0.
   for mode in range(4):
    mat=np.moveaxis(core,mode,0).reshape(core.shape[mode],-1);a,b,c=svd(mat,full_matrices=False);bases.append(a[:,:r]);loss+=np.sum(b[r:]**2)
    core=np.moveaxis((a[:,:r].T@mat).reshape((r,)+np.moveaxis(core,mode,0).shape[1:]),0,mode)
   u,s,v=svd(core.reshape(r*r,r*r),full_matrices=False);loss+=np.sum(s[r:]**2);Y=((u[:,:r]*s[:r])@v[:r]).reshape(core.shape)
   for mode,Q in enumerate(bases):
    Z=np.moveaxis(Y,mode,0);Y=np.moveaxis((Q@Z.reshape(r,-1)).reshape((n,)+Z.shape[1:]),0,mode)
   error=norm(X-Y)**2;assert abs(error-loss)<1e-12
   rows.append(dict(n=n,seed=seed,rank=r,squared_error=error,sum_losses=loss,identity_error=abs(error-loss),topdown_identity_discrepancy=discrepancy))
save('tree',rows)
print('DONE',[(p.name,sum(1 for _ in p.open())-1) for p in P.glob('*.csv')])
