from pathlib import Path
import numpy as np, csv
from scipy.linalg import eigh
from scipy.integrate import solve_ivp
from scipy.sparse import csr_matrix
P=Path(__file__).parent; rows=[]
for N in [12,16,20,28]:
 a=np.diag(np.sqrt(np.arange(1,N)),1); q=(a+a.T)/np.sqrt(2); h=np.diag(np.arange(N)+.5); I=np.eye(N); Q1=np.kron(q,I);Q2=np.kron(I,q); q2=q@q; q4=q2@q2
 V=csr_matrix((np.kron(q2,I)+np.kron(I,q2))/2); H0=np.kron(h,I)+np.kron(I,h)+.25*(Q1-Q2)@(Q1-Q2)
 for lam in [0.,.5,1.]:
  H=H0+lam/4*(np.kron(q4,I)+np.kron(I,q4)); ev,v=eigh(H,subset_by_index=[0,0]); ground=v[:,0].astype(complex); E0=ev[0]; H=csr_matrix(H);T=4*2*np.pi
  for typ in ['harmonic','mixed','second_harmonic']:
   def F(t):
    if typ=='harmonic':return np.sin(t)
    if typ=='mixed':return (np.sin(t)+.5*np.sin(2*t))/np.sqrt(1.25)
    return np.sin(2*t)
   def fun(t,y):return -1j*(H@y+.3*F(t)*(V@y))
   sol=solve_ivp(fun,(0,T),ground,method='DOP853',rtol=5e-10,atol=1e-12,max_step=.08); assert sol.success
   y=sol.y[:,-1]; rows.append(dict(N=N,lambda4=lam,profile=typ,E0=E0,excitation_energy=float(np.vdot(y,H@y).real-E0),ground_survival=float(abs(np.vdot(ground,y))**2),norm_error=abs(np.vdot(y,y).real-1),steps=len(sol.t)))
   if N==28: print(rows[-1],flush=True)
with open(P/'coupled_driven.csv','w',encoding='utf-8-sig',newline='') as f:
 w=csv.DictWriter(f,fieldnames=rows[0].keys());w.writeheader();w.writerows(rows)
