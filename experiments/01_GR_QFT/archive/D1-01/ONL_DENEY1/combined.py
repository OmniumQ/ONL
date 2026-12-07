from pathlib import Path
import numpy as np, csv, json
from scipy.integrate import solve_ivp
from scipy.linalg import eigh
from scipy.sparse import diags, eye, kron, csr_matrix
from scipy.sparse.linalg import eigsh
P=Path(__file__).parent

def save(n,r):
 with (P/(n+'.csv')).open('w',encoding='utf-8-sig',newline='') as f:
  w=csv.DictWriter(f,fieldnames=list(r[0]));w.writeheader();w.writerows(r)
 print(n,r)
def ds(R,s=1.):
 u=s/R**2; n=np.arange(-max(10,int(np.ceil(10/np.sqrt(u)))),max(10,int(np.ceil(10/np.sqrt(u))))+1);w=np.exp(-u*n*n);return 4+2*u*np.dot(n*n,w)/sum(w)
# 5D GR, spatial R^3 x S^1; no dimensional transition in topological sense.
r=[]
for K0 in [-.05,.05]:
 for g in [0.,2.,8.]:
  rho0=.09; H0=(-K0+np.sqrt(K0*K0+4*rho0/3))/2; q0=c0=.1; V0=.02+.5*(q0*q0+c0*c0)+g*q0*q0*c0*c0/2; v0=np.sqrt(2*(rho0-V0))
  def f(t,y):
   q,c,v,w,A,B,H,K,I=y;th=3*H+K; V=.02+.5*(q*q+c*c)+g*q*q*c*c/2;return [v,w,-th*v-q-g*q*c*c,-th*w-c-g*c*q*q,H,K,2*V/3-th*H,2*V/3-th*K,th*(v*v+w*w)]
  sol=solve_ivp(f,[0,20],[q0,c0,v0,0,0,np.log(.2),H0,K0,0],rtol=1e-11,atol=1e-13,method='DOP853',dense_output=True); assert sol.success
  q,c,v,w,A,B,H,K,I=sol.sol(np.linspace(0,20,1001));rho=.02+.5*(q*q+c*c+v*v+w*w)+g*q*q*c*c/2
  r.append(dict(K0=K0,g=g,a_final=np.exp(A[-1]),R_initial=.2,R_final=np.exp(B[-1]),d_s_initial=ds(.2),d_s_final=ds(np.exp(B[-1])),constraint_max=float(np.max(abs(3*H*H+3*H*K-rho))),conservation_max=float(np.max(abs(rho+I-rho0)))))
save('dynamic_5D',r)
# 4D classical FLRW plus two quantum homogeneous oscillator modes in unit coordinate cell.
# Reduced Planck units; finite matrices only; no renormalization or continuum QFT.
r=[]
for n in [10,16,24]:
 b=diags(np.sqrt(np.arange(1,n)),1,shape=(n,n),format='csr'); x=(b+b.T)/np.sqrt(2); p=(b-b.T)/(1j*np.sqrt(2)); I=eye(n,format='csr'); x2=x@x;p2=p@p
 T=kron(p2,I)+kron(I,p2);T=T.tocsr()/2; V0=(kron(x2,I)+kron(I,x2)).tocsr()/2; Vint=kron(x2,x2).tocsr()/2
 for g in [0.,.5,2.]:
  V=V0+g*Vint; Hm=T+V; vals,vecs=eigsh(Hm,k=1,which='SA',tol=1e-12); psi0=vecs[:,0].astype(complex); vac=.1
  def ep(A,psi):
   a3=np.exp(3*A); K=np.vdot(psi,T@psi).real/a3;W=np.vdot(psi,V@psi).real*a3;return K,W
  k0,v0=ep(0,psi0); H0=np.sqrt((vac+k0+v0)/3)
  def fun(t,y):
   psi=y[:-3]; A,H,J=y[-3:].real; a3=np.exp(3*A); K,W=ep(A,psi); rho=vac+(K+W)/a3; press=-vac+(K-W)/a3
   return np.r_[-1j*(T@psi/a3+a3*(V@psi)), H,-(rho+press)/2,3*H*(rho+press)]
  def end(t,y):return y[-3].real-np.log(2)
  end.terminal=True;end.direction=1
  sol=solve_ivp(fun,[0,10],np.r_[psi0,0,H0,0],events=end,rtol=2e-10,atol=2e-12,method='DOP853',dense_output=True); assert sol.success and len(sol.t_events[0]); ts=np.linspace(0,sol.t[-1],201); Y=sol.sol(ts); norms=[]; cons=[]; fried=[]; tails=[]
  for i,t in enumerate(ts):
   psi=Y[:-3,i];A,H,J=Y[-3:,i].real;K,W=ep(A,psi);rho=vac+(K+W)/np.exp(3*A); norms.append(abs(np.vdot(psi,psi).real-1)); cons.append(abs(rho+J-(vac+k0+v0))); fried.append(abs(3*H*H-rho)); pp=abs(psi.reshape(n,n))**2;tails.append(pp[-2:,:].sum()+pp[:,-2:].sum()-pp[-2:,-2:].sum())
  psi=Y[:-3,-1];A,H,J=Y[-3:,-1].real;K,W=ep(A,psi)
  r.append(dict(n=n,g=g,t_to_a2=sol.t[-1],H_initial=H0,H_final=H,rho_initial=vac+k0+v0,rho_final=vac+(K+W)/8,max_norm_error=max(norms),max_constraint_error=max(fried),max_conservation_error=max(cons),max_Fock_edge_probability=max(tails)))
save('semiclassical_finite',r)
