from experiment import build,reachable,save,D
import numpy as np
from scipy.integrate import solve_ivp
import itertools as it
rows=[]
t=np.linspace(0,12,121)
for E,lam,beta in it.product([5,11,17,20],[0,2],[.5,2.]):
 labels,o,X0,X,Y,J,P=build(E); N=len(labels); i=labels.index((E,0,0,0,0)); x=np.eye(N,dtype=complex)[:,i]; K=X+Y+J+lam*P; scale=1+int(np.max(np.abs(K).sum(axis=1))); A=K/scale
 R=reachable(K,i); G=o['K4']; M=o['matter_present'];
 # Mutual effective feedback from geometry and matter; energy functional E+<A>+beta <G><M>.
 def run(A,G,M,x):
  def rhs(_,y):
   p=abs(y)**2; return -1j*(A@y+beta*((M@p)*G+(G@p)*M)*y)
  return solve_ivp(rhs,(0,12),x,t_eval=t,method='DOP853',rtol=2e-11,atol=2e-13).y
 F=run(A,G,M,x); f=run(A[np.ix_(R,R)],G[R],M[R],x[R]); emb=np.zeros_like(F);emb[R]=f;p=abs(F)**2
 en=E+np.einsum('it,ij,jt->t',F.conj(),A,F).real+beta*(G@p)*(M@p)
 from scipy.linalg import eigh
 ev,V=eigh(A); lin=V@((V.T@x)[:,None]*np.exp(-1j*ev[:,None]*t))
 row=dict(E=E,portal=lam,beta=beta,norm_error=np.max(abs(p.sum(0)-1)),energy_error=np.max(abs(en-E)),charge_error=max(np.max(abs(o[k]@p)) for k in ['B','L','charge']),reduction_error=np.max(np.linalg.norm(F-emb,axis=0)),difference_linear=np.max(np.linalg.norm(F-lin,axis=0)),max_geometry=np.max(G@p),max_matter=np.max(M@p))
 assert row['energy_error']<1e-8 and row['norm_error']<1e-8 and row['reduction_error']<1e-8
 rows.append(row)
save('nonlinear.csv',rows)
print('NONLINEAR',len(rows),{k:max(r[k] for r in rows) for k in ['norm_error','energy_error','charge_error','reduction_error','difference_linear']})
