import numpy as np,pandas as pd,json
from scipy.linalg import expm,norm
from pathlib import Path
PTH=Path(__file__).resolve().parent;rng=np.random.default_rng(20261207);checks=[]
def ck(f,e,t=1e-12):checks.append(dict(family=f,error=float(e),tolerance=t,passed=bool(e<=t)))
def save(n,r):pd.DataFrame(r).to_csv(PTH/(n+'.csv'),index=False)
# Arbitrary multi-sector orthogonal decomposition and least Hilbert-Schmidt transport
rows=[]
for sizes in [[1,1],[1,1,1],[2,1,2],[2,3,4],[4,5,7]]:
 n=sum(sizes);E=np.eye(n);p=[];i=0
 for r in sizes:p.append(E[:,i:i+r]@E[:,i:i+r].T);i+=r
 for speed in [.1,1,100]:
  G=rng.normal(size=(n,n))+1j*rng.normal(size=(n,n));G=(G+G.conj().T)/2;G*=speed/norm(G,2)
  dp=[-1j*(G@q-q@G) for q in p];K=1j*sum(d@q for d,q in zip(dp,p));off=G-sum(q@G@q for q in p)
  ck('multi_source_transport',norm(K-off,2)/max(1,speed));ck('multi_source_HS_identity',abs(norm(K,'fro')**2-.5*sum(norm(d,'fro')**2 for d in dp))/max(1,speed**2))
  rows.append(dict(n=n,sectors=len(p),speed=speed,transport_norm=norm(K,2),sum_speed_sq=sum(norm(d,'fro')**2 for d in dp),HS_sq=norm(K,'fro')**2))
save('multi_source',rows)
# Rotating coordinates, exact Minkowski pullback; naive determinant at high frequency loses precision.
rows=[]
for d in [2,3,4,5]:
 x=np.arange(1,d+1)*.1; eta=np.diag([-1.]+[1.]*d)
 for w in [.1,1,1e3,1e6,1e8]:
  W=np.zeros((d,d));W[1,0]=w;W[0,1]=-w;R=expm(.37*W/w);v=W@x
  J=np.eye(d+1);J[1:,0]=R@v;J[1:,1:]=R
  g=J.T@eta@J;det=np.linalg.det(g);sg,log=np.linalg.slogdet(J);stable=-np.exp(2*log)
  ck('rotating_metric_det_factorized',abs(stable+1),1e-12)
  # exact metric evaluation by factoring Jacobian, using a timelike vector at origin-independent velocity
  u=np.r_[1.,-v];j_u=J@u;ck('rotating_metric_norm_factorized',abs(j_u@eta@j_u+1),1e-12)
  direct=u@g@u
  rows.append(dict(d=d,omega=w,g00=g[0,0],direct_determinant=det,factorized_determinant=stable,direct_norm=direct,factorized_norm=j_u@eta@j_u))
save('rotating_metric',rows)
# Two noncommuting Brownian rotations in R3, common increments, Lie splitting reference approximate
npath=256;nf=2048;dw=rng.normal(scale=1/np.sqrt(nf),size=(npath,nf,2));np.savez_compressed(PTH/'noncommuting_noise.npz',dW=dw)
def evol(n,reverse=False):
 x=np.zeros((npath,3));x[:,0]=1;inc=dw.reshape(npath,n,nf//n,2).sum(2)
 for k in range(n):
  aa=.7*inc[:,k,0];bb=.9*inc[:,k,1];ca,sa=np.cos(aa),np.sin(aa);cb,sb=np.cos(bb),np.sin(bb)
  if reverse:
   x[:,1],x[:,2]=cb*x[:,1]-sb*x[:,2],sb*x[:,1]+cb*x[:,2];x[:,0],x[:,1]=ca*x[:,0]-sa*x[:,1],sa*x[:,0]+ca*x[:,1]
  else:
   x[:,0],x[:,1]=ca*x[:,0]-sa*x[:,1],sa*x[:,0]+ca*x[:,1];x[:,1],x[:,2]=cb*x[:,1]-sb*x[:,2],sb*x[:,1]+cb*x[:,2]
 return x
ref=evol(nf);rows=[]
for n in [16,32,64,128,256,512,1024]:
 a=evol(n);b=evol(n,True);rms=lambda a,b:np.sqrt(np.mean(np.sum((a-b)**2,axis=1)));err=np.max(abs(np.sum(a*a,axis=1)-1));ck('noncommuting_stochastic_norm',err,1e-12);rows.append(dict(steps=n,RMS_vs_fine=rms(a,ref),RMS_order_difference=rms(a,b),max_norm_sq_error=err))
save('noncommuting_stochastic',rows)
# Rank change at a single fixed geometry: projection norms and actual loss.
rows=[]
for n in [3,5,16,64]:
 for r in [1,n//2]:
  P=np.diag([1.]*r+[0.]*(n-r));Q=P.copy();Q[r,r]=1;ck('rank_jump_norm',abs(norm(Q-P,2)-1));
  for x in [np.eye(n)[0],np.eye(n)[r],(np.eye(n)[0]+np.eye(n)[r])/np.sqrt(2)]:
   loss=norm((np.eye(n)-P)@Q@x);rows.append(dict(n=n,rank_before=r,rank_after=r+1,norm_jump=norm(Q-P,2),loss_if_shrinking=loss))
save('rank_jump',rows)
save('extra_checks',checks);c=pd.DataFrame(checks);print(c.groupby('family').passed.agg(['count','sum']));print(c[~c.passed]);print(pd.read_csv(PTH/'noncommuting_stochastic.csv').to_string(index=False));print(pd.read_csv(PTH/'rotating_metric.csv').tail().to_string(index=False))
