from pathlib import Path
import numpy as np, math, csv, json
from scipy.integrate import solve_ivp, quad
from scipy.linalg import expm
from scipy.sparse import diags, eye, kron
from scipy.sparse.linalg import eigsh
from scipy.special import xlogy
P=Path(__file__).parent;A=.35;T=2*np.pi;I=np.eye(2);Z=np.zeros((2,2));J=np.block([[Z,I],[-I,Z]])
def write(n,r):
 with (P/n).open('w',newline='',encoding='utf-8-sig') as f:
  w=csv.DictWriter(f,fieldnames=list(r[0]));w.writeheader();w.writerows(r)
def bg(t):return np.exp(2*A*np.sin(t/2)**2),A*np.sin(t),A*np.cos(t)
def mat(t,k,g,profile,phase=0):
 a,h,hd=bg(t);z=k*k/a**2-1.5*hd-2.25*h*h
 mix=g*(np.sin(t+phase) if profile=='single' else (np.sin(t+phase)+.5*np.sin(2*t+2*phase))/np.sqrt(1.25)) if profile!='off' else 0.
 W=np.array([[1.2**2+z,mix],[mix,1.6**2+z]])
 return np.block([[Z,I],[-W,Z]])
def mon(k,g,pr,phase=0,tol=2e-11):
 sol=solve_ivp(lambda t,y:(mat(t,k,g,pr,phase)@y.reshape(4,4)).ravel(),[0,T],np.eye(4).ravel(),rtol=tol,atol=tol/100,method='DOP853',max_step=.12);assert sol.success
 return sol.y[:,-1].reshape(4,4)
def mu(M):return max(0.,float(np.log(max(abs(np.linalg.eigvals(M))))/T))
# refined grid, test if coarse stability finding survives
rows=[]
for k in np.linspace(0,4,401):
 for pr,g in [('off',0.),('single',.35),('mixed',.35)]:
  M=mon(k,g,pr);rows.append(dict(k=k,profile=pr,mu=mu(M),symplectic_error=np.max(abs(M.T@J@M-J))))
write('floquet_refined.csv',rows)
for pr in ['off','single','mixed']:
 r=[x for x in rows if x['profile']==pr];print(pr,'unstable',sum(x['mu']>1e-7 for x in r),'peak',max(r,key=lambda x:x['mu']))
# sample uncertain phase and coupling at k=.9 (not inferred posterior)
rng=np.random.default_rng(2026);unc=[]
for i in range(48):
 g=rng.uniform(.25,.45);phase=rng.uniform(0,2*np.pi)
 for pr in ['single','mixed']:
  M=mon(.9,g,pr,phase);unc.append(dict(sample=i,g=g,phase=phase,profile=pr,mu=mu(M)))
write('uncertain_sources.csv',unc)
for pr in ['single','mixed']:
 r=[x['mu'] for x in unc if x['profile']==pr];print('random',pr,'unstable',sum(x>1e-7 for x in r),'max',max(r))
# Exact-integrated fast potential kick + slow exponential; compare equal step counts with full midpoint. Both symplectic.
B=np.zeros((4,4));B[2,1]=B[3,0]=-.35
slow=lambda t:mat(t,.9,.35,'mixed')
rr=[]
for f in [4,32,128]:
 def full(t):return slow(t)+np.sin(f*t)*B
 ref=solve_ivp(lambda t,y:(full(t)@y.reshape(4,4)).ravel(),[0,T],np.eye(4).ravel(),method='DOP853',rtol=2e-12,atol=2e-14,max_step=T/(f*10)).y[:,-1].reshape(4,4)
 for n in [64,256,1024]:
  h=T/n;M=np.eye(4);S=np.eye(4)
  for i in range(n):
   t=i*h;mid=t+h/2;M=expm(h*full(mid))@M
   E=expm(.5*h*slow(mid));integral=2*np.sin(f*mid)*np.sin(f*h/2)/f;S=E@(np.eye(4)+integral*B)@E@S
  rr.append(dict(freq=f,n=n,mid_error=np.linalg.norm(M-ref),split_error=np.linalg.norm(S-ref),mid_sympl=np.max(abs(M.T@J@M-J)),split_sympl=np.max(abs(S.T@J@S-J))))
write('dual_gear.csv',rr);print('gear',rr)
# genuinely quartic interaction in finite two-mode QFT, on external cyclic metric; time-dependent coupling same RMS for each nonzero profile
out=[]; k=.9; w=np.sqrt(np.array([1.2**2,1.6**2])+k*k-1.5*A)
for d in [8,12,16]:
 q=[];p=[]
 for j in range(2):
  a=diags(np.sqrt(np.arange(1,d)),1,shape=(d,d),format='csr');x=(a+a.T)/np.sqrt(2*w[j]);mom=1j*np.sqrt(w[j]/2)*(a.T-a)
  q.append(kron(x,eye(d),format='csr') if j==0 else kron(eye(d),x,format='csr'));p.append(kron(mom,eye(d),format='csr') if j==0 else kron(eye(d),mom,format='csr'))
 q2=[x@x for x in q];q4=[x@x for x in q2];S=q2[0]+q2[1];X=q[0]@q[1]
 free=.5*(p[0]@p[0]+p[1]@p[1]+w[0]**2*q2[0]+w[1]**2*q2[1]);free=free.tocsr()
 for lam in [0.,.2,.8]:
  base=(free+lam/4*(q4[0]+q4[1])).tocsr();e,vec=eigsh(base,k=1,which='SA',tol=1e-12,v0=np.ones(d*d));v0=vec[:,0].astype(complex)
  for pr in ['off','single','mixed']:
   def rhs(t,y):
    a,h,hd=bg(t);z=.5*(k*k/a**2-1.5*hd-2.25*h*h-(k*k-1.5*A));mix=.35*(np.sin(t) if pr=='single' else (np.sin(t)+.5*np.sin(2*t))/np.sqrt(1.25)) if pr!='off' else 0.
    return -1j*(base@y+z*(S@y)+mix*(X@y))
   sol=solve_ivp(rhs,[0,3*T],v0,t_eval=[T,2*T,3*T],method='DOP853',rtol=2e-9,atol=2e-11,max_step=.08);assert sol.success
   for n,v in enumerate(sol.y.T,1):
    norm=np.vdot(v,v).real;v=v/np.sqrt(norm);energy=np.vdot(v,base@v).real-e[0];sv=np.linalg.svd(v.reshape(d,d),compute_uv=False)**2;mi=-2*np.sum(xlogy(sv,sv))/np.log(2);tail=np.sum(abs(v.reshape(d,d)[-2:,:])**2)+np.sum(abs(v.reshape(d,d)[:,-2:])**2)
    out.append(dict(d=d,lambda_=lam,profile=pr,cycle=n,E_exc=energy,I_bits=mi,norm_error=abs(norm-1),tail_bound_proxy=tail))
write('quartic_qft.csv',out)
print('quartic final', [x for x in out if x['d']==16 and x['cycle']==3]);print('maxnorm',max(x['norm_error'] for x in out))
# standard QED running at redshifting physical scale, electron loop only; not measured variation of alpha0
r=[];alpha=1/137.035999177
for k in [1e-15,1.,100.]:
 for th in [0.,np.pi/2,np.pi,3*np.pi/2,2*np.pi]:
  a,h,hd=bg(th);q=k/a;pol=2*alpha/np.pi*quad(lambda x:x*(1-x)*np.log1p(q*q*x*(1-x)),0,1,epsabs=1e-90,epsrel=1e-10)[0]
  r.append(dict(k_over_me=k,phase=th,Q_over_me=q,Pi=pol,alpha_eff_inv=(1-pol)/alpha,delta_alpha=alpha*pol/(1-pol)))
write('alpha_scale.csv',r)
