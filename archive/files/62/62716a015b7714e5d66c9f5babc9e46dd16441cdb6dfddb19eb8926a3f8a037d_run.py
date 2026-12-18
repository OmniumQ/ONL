import numpy as np, pandas as pd, math, json
from pathlib import Path
from scipy.linalg import expm, norm
from scipy.integrate import solve_ivp, trapezoid
from scipy.sparse import diags
from scipy.sparse.linalg import expm_multiply
from scipy.special import gammaln
from scipy.stats import beta
PTH=Path(__file__).resolve().parent
rng=np.random.default_rng(20261206); checks=[]
def test(f,e,tol):
 checks.append(dict(family=f,error=float(e),tolerance=tol,passed=bool(e<=tol)))
def save(n,rows):pd.DataFrame(rows).to_csv(PTH/(n+'.csv'),index=False)
def herm(n):
 a=rng.normal(size=(n,n))+1j*rng.normal(size=(n,n));a=(a+a.conj().T)/2;return a/norm(a,2)
Y=np.array([[0,-1j],[1j,0]]); X=np.array([[0,1],[1,0]],complex); Z=np.diag([1.,-1.]); e0=np.array([1.,0.],complex)
hbar=6.582119569e-16 # eV s
# Arbitrary geometric / Hilbert rotation pulses. Each angle represents a parameter, not automatically FS distance.
rows=[]
for deg in [1,15,30,45,60,90,120,135,180,270,360]:
 a=np.deg2rad(deg); U=expm(-1j*a*Y); pr=abs((U@e0)[1])**2
 for T in [1e-12,1e-18,1e-21,1e-24,1e-30]:
  rows.append(dict(angle_deg=deg,duration_s=T,rate_rad_s=a/T,hamiltonian_eV=hbar*a/T,transition=pr,FS_angle_deg=np.rad2deg(np.arccos(np.clip(abs(U[0,0]),0,1)))))
  test('pulse',abs(pr-np.sin(a)**2),2e-15)
save('pulse',rows)
# Rotating basis / projector optimal correction and residual bounds, general complex dimensions
rows=[]
for n in [2,3,4,5,8,16,32,64]:
 for r in sorted(set([1,n//2])):
  P=np.diag([1.]*r+[0.]*(n-r)); Q=np.eye(n)-P
  for speed in [.1,1,10,100]:
   G=herm(n)*speed; H=herm(n); D=-1j*(G@P-P@G); R=Q@(H-1j*D)@P
   K=-(R+R.conj().T); Kato=1j*(D@P-P@D)
   res=norm(Q@(H+K-1j*D)@P,2)
   opt=abs(norm(K,2)-norm(R,2)); frob=abs(norm(K,'fro')**2-2*norm(R,'fro')**2)
   test('optimal_correction',res/max(1,speed),1e-13);test('minimum_operator_norm',opt/max(1,speed),1e-13);test('minimum_frobenius',frob/max(1,speed**2),1e-12)
   test('kato_transport',norm(D+1j*(Kato@P-P@Kato),2)/max(1,speed),1e-13)
   T=.2/speed; U=expm(-1j*G*T); x=P@rng.normal(size=n);x=x/norm(x)
   # H_lab(t)=U(t)H U(t)^*, rotating coordinates exact
   xf=expm(-1j*(H-G)*T)@x; xc=expm(-1j*(H+K-G)*T)@x
   leak=norm(Q@xf); bound=T*norm(R,2); corrected=norm(Q@xc)
   test('leak_bound',max(0,leak-bound),2e-13);test('corrected_transport',corrected,2e-13)
   rows.append(dict(n=n,rank=r,speed=speed,residual_norm=norm(R,2),correction_norm=norm(K,2),leakage=leak,bound=bound,corrected_leakage=corrected))
save('projectors',rows)
# Noncommuting rotation paths, 3D geometry rotations in planes
rows=[]
for a in [15,30,60,90,120]:
 for b in [15,45,90,135]:
  def R(i,j,deg):
   z=np.eye(3);t=np.deg2rad(deg);z[i,i]=z[j,j]=np.cos(t);z[i,j]=-np.sin(t);z[j,i]=np.sin(t);return z
  A=R(0,1,a); B=R(1,2,b); x=np.eye(3)[0];u=B@A@x;v=A@B@x
  test('rotation_norm',max(abs(norm(u)-1),abs(norm(v)-1)),1e-14)
  rows.append(dict(a_deg=a,b_deg=b,path_difference=norm(u-v),angle_deg=np.rad2deg(np.arccos(np.clip(u@v,-1,1)))))
save('order',rows)
# Berry phase of rank-one spinor: polygon overlap product and analytic geometric phase
rows=[]
for theta in [15,30,60,90,120,150]:
 th=np.deg2rad(theta); exact=-np.pi*(1-np.cos(th))
 for n in [32,128,512,2048]:
  ph=np.arange(n+1)*2*np.pi/n; z=np.stack([np.full(n+1,np.cos(th/2)),np.sin(th/2)*np.exp(1j*ph)],axis=1)
  phase=-np.angle(np.prod(np.sum(z[:-1].conj()*z[1:],axis=1)));err=abs(np.angle(np.exp(1j*(phase-exact))))
  test('berry',err,20/n**2);rows.append(dict(colatitude_deg=theta,steps=n,phase_rad=phase,exact_mod_2pi=np.angle(np.exp(1j*exact)),error=err))
save('berry',rows)
# state dependent nonlinear rotating chart (complex) with exact coordinate relation; independent lab ODE
rows=[]
for om in [.5,5,50,200]:
 for lam in [0.,1.,3.]:
  eta=1.2; H=.4*X+.3*Z; z0=np.array([np.sqrt(.7),1j*np.sqrt(.3)]); T=1.
  def rot(a):return np.cos(a)*np.eye(2)-1j*np.sin(a)*Y
  def f(t,y):
   z=y[:2]; w=om+eta*abs(z[0])**2;return np.r_[-1j*(H@z+lam*abs(z)**2*z),w]
  rr=solve_ivp(f,[0,T],np.r_[z0,0j],rtol=2e-11,atol=2e-13,method='DOP853');zr=rr.y[:2,-1];ar=rr.y[2,-1].real;ref=rot(ar)@zr
  for with_conn in [True,False]:
   def lab(t,y):
    x=y[:2];a=y[2].real; U=rot(a);z=U.conj().T@x;w=om+eta*abs(z[0])**2
    return np.r_[-1j*(U@(H@z+lam*abs(z)**2*z)+(w*Y@x if with_conn else 0)),w]
   ll=solve_ivp(lab,[0,T],np.r_[z0,0j],rtol=2e-11,atol=2e-13,method='DOP853');err=norm(ll.y[:2,-1]-ref);ne=abs(norm(ll.y[:2,-1])-1)
   if with_conn:test('nonlinear_chart',err,2e-8)
   test('nonlinear_norm',ne,2e-8);rows.append(dict(omega=om,nonlinear=lam,connection=with_conn,error=err,norm_error=ne,nfev=ll.nfev))
save('nonlinear',rows)
# Brownian rotating direction exact U=exp(-iY(theta)); Ito correction required. Ensemble errors
paths=2048; nf=2048; dw=rng.normal(scale=1/np.sqrt(nf),size=(paths,nf));np.savez_compressed(PTH/'brownian_inputs.npz',dW=dw)
rows=[]
for sig in [.2,.7,1.2]:
 drift=.4; th=drift+sig*dw.sum(axis=1);ref=np.stack([np.cos(th),np.sin(th)],axis=1)
 for n in [32,128,512,2048]:
  inc=dw.reshape(paths,n,nf//n).sum(axis=2);h=1/n
  for method in ['Euler_Ito','Euler_no_correction','exact_rotation']:
   x=np.zeros((paths,2));x[:,0]=1
   for j in range(n):
    da=drift*h+sig*inc[:,j]; Jx=np.stack([-x[:,1],x[:,0]],axis=1)
    if method=='exact_rotation':x=np.cos(da)[:,None]*x+np.sin(da)[:,None]*Jx
    else:x=x+da[:,None]*Jx-(.5*sig**2*h*x if method=='Euler_Ito' else 0)
   err=np.sqrt(np.mean(np.sum((x-ref)**2,axis=1)));ne=np.mean(np.sum(x*x,axis=1))
   if method=='exact_rotation':test('stochastic_rotation',err,3e-12)
   rows.append(dict(sigma=sig,steps=n,method=method,RMS_error=err,mean_norm_sq=ne))
save('stochastic',rows)
# Infinite nearest neighbor chain, norm <=1, residual bound from Taylor series. 
rows=[]; g=.5
for T in [1.,5.,10.]:
 for N in [4,8,12,16,24,32]:
  full=diags([g*np.ones(127),g*np.ones(127)],[-1,1],shape=(128,128),format='csr'); h=diags([g*np.ones(N-1),g*np.ones(N-1)],[-1,1],shape=(N,N),format='csr');x=np.eye(128)[0]; y=np.eye(N)[0]
  u=expm_multiply(-1j*T*full,x);v=expm_multiply(-1j*T*h,y);err=norm(u-np.pad(v,(0,128-N)))
  # |boundary amplitude| <= sum_{j>=N-1} t^j/j!, integral <= g sum_{k>=N} T^k/k!
  bound=g*sum(np.exp(k*np.log(T)-gammaln(k+1)) for k in range(N,300))
  vv=expm_multiply(-1j*h,y,start=0,stop=T,num=1001,endpoint=True); residual=trapezoid(g*abs(vv[:,-1]),dx=T/1000)
  test('chain_bound',max(0,err-bound),2e-13);test('chain_norm',abs(norm(v)-1),2e-13)
  rows.append(dict(T=T,N=N,error_vs_128=err,analytic_bound=bound,integrated_residual_approx=residual))
save('infinite_chain',rows)
# Source moment invariant: hidden internal dimension accessible from exterior.
rows=[]
for n in [2,3,4,5,8,12]:
 for m in [1,2,3]:
  C=np.diag(np.linspace(-.8,.8,n)); B=rng.normal(size=(m,n)); B[:,n//2:]=0 # only first n//2 visible
  for k in [0,1,2,4,8,12]:
   L=np.vstack([B@np.linalg.matrix_power(C,j) for j in range(k+1)]); Hank=L@L.T; sv=np.linalg.svd(L,compute_uv=False); rank=int(np.sum(sv>1e-10)); expect=min(n//2,m*(k+1))
   test('moment_rank',abs(rank-expect),0);test('moment_gram',norm(Hank-np.block([[B@np.linalg.matrix_power(C,i+j)@B.T for j in range(k+1)] for i in range(k+1)]),2),1e-12)
   rows.append(dict(internal_dimension=n,external_dimension=m,depth=k,rank=rank,expected=expect))
save('moments',rows)
# Fock cut-off CCR and bosonic coherent-state tail; rigged distributions approximation
rows=[]
for N in [4,8,16,32,64]:
 a=np.diag(np.sqrt(np.arange(1,N)),1); comm=a@a.T-a.T@a; target=np.eye(N);target[-1,-1]-=N
 test('CCR',norm(comm-target,2),1e-12);rows.append(dict(N=N,full_CCR_defect=norm(comm-np.eye(N),2),interior_defect=norm((comm-np.eye(N))[:-1,:-1],2)))
save('fock',rows)
rows=[]
for eps in [.5,.1,.01,.001,1e-6]:
 # delta_eps normal Gaussian variance eps², test phi=exp(-x²/2)
 exact=1/np.sqrt(1+eps**2);nrm=1/np.sqrt(2*np.sqrt(np.pi)*eps);rows.append(dict(epsilon=eps,test_function_integral=exact,L2_norm=nrm))
save('rigged',rows)
# fixed 500 topic list, targeted mappings, no blanket completion
p=pd.read_csv(PTH/'inventory_R3_reference.csv'); maps={'MAT':{4:'projectors;moments',9:'order',13:'order',18:'pulse',21:'projectors;berry',22:'berry',24:'pulse',30:'pulse',41:'projectors;infinite_chain;rigged',44:'order',47:'infinite_chain',51:'nonlinear',54:'infinite_chain',55:'projectors',56:'nonlinear',82:'stochastic',83:'stochastic',87:'infinite_chain',88:'projectors',91:'projectors',97:'fock;berry'},'GR':{40:'berry (analogous connection, not GR-specific recalculation)',185:'order (Euclidean example)',186:'projectors',187:'projectors',200:'infinite_chain (analogous truncation, not resolvent calculation)'},'QFT':{11:'nonlinear (linear case)',12:'nonlinear;stochastic',19:'pulse',20:'berry',41:'fock',42:'fock',43:'fock',44:'fock',61:'infinite_chain (Taylor bound)',65:'pulse (finite unitary only)',106:'moments (resolvent relation analytical)',179:'projectors',188:'order (finite rotations)',189:'nonlinear',194:'infinite_chain (norm convergence example)'}}
p['R6_evidence']= [maps.get(d,{}).get(n,'') for d,n in zip(p.domain,p.no)];p['R6_status']=np.where(p.R6_evidence!='','REPRESENTATIVE_OR_ANALOGY','NOT_TESTED_R6');p.to_csv(PTH/'inventory500_R6.csv',index=False)
save('checks',checks);c=pd.DataFrame(checks);print(c.groupby('family').passed.agg(['count','sum']).to_string());print('failed',c[~c.passed].to_string(index=False));print('TOTAL',len(c),c.passed.sum());(PTH/'summary.json').write_text(json.dumps({'checks':len(c),'passed':int(c.passed.sum()),'inventory_R6_mapped':int((p.R6_evidence!='').sum())},indent=2))
