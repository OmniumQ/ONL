import numpy as np,pandas as pd
from pathlib import Path
from scipy.linalg import expm
from scipy.sparse.linalg import expm_multiply
out=Path(__file__).parent
I=np.eye(2);X=np.array([[0,1],[1,0]]);Y=np.array([[0,-1j],[1j,0]]);Z=np.diag([1,-1]);SW=np.array([[1,0,0,0],[0,0,1,0],[0,1,0,0],[0,0,0,1]]);H=np.kron((np.eye(4)-SW)/2,I);d=8;ID=np.eye(d)
# logical A,B,R with a maximally entangled A,R and fresh B, no physical encoding/gates.
z=np.zeros((2,2,2),complex);z[0,0,0]=z[1,0,1]=1/np.sqrt(2);rho=np.outer(z.ravel(),z.ravel().conj());bell=np.eye(2).ravel()/np.sqrt(2)
Lh=-1j*(np.kron(ID,H)-np.kron(H.T,ID));L=np.zeros((64,64),complex)
for i in range(2):
 for P in [X,Y,Z]:
  Q=np.kron(np.kron(P if i==0 else I,P if i==1 else I),I);L+=(np.kron(Q.conj(),Q)-np.eye(64))/3
rows=[]
for gamma in [0,.002,.02,.1,.3]:
 for duration in [.01,.05,.1,.25,.5,1.]:
  f=expm((np.pi*Lh+gamma*duration*L))@rho.ravel(order='F');r=f.reshape(8,8,order='F');rt=r.reshape(2,4,2,4);new=np.trace(rt,axis1=0,axis2=2);fe=float((bell@new@bell).real);rows.append(dict(gamma_per_ms=gamma,duration_ms=duration,Fe=fe,trace_error=abs(np.trace(r)-1),min_eig=np.linalg.eigvalsh(r).min()))
pd.DataFrame(rows).to_csv(out/'swap_noise.csv',index=False);print(pd.DataFrame(rows).query('gamma_per_ms==.1').to_string(index=False))
