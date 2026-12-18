# Signed OONL directions as a finite quantum-controlled Hamiltonian, separate from classical controller.
import numpy as np,pandas as pd
from scipy.linalg import expm
from pathlib import Path
out=Path(__file__).parent
X=np.array([[0,1],[1,0]],complex);Y=np.array([[0,-1j],[1j,0]]);Z=np.diag([1.,-1.]);I=np.eye(2);pa=np.array([X,Y,Z]);T=np.pi/4;target=expm(-1j*T*X)
rows=[]
for M in [1,3,6,12,24]:
 # 1: commuting direction; higher: nonorthogonal directions distributed over sphere. Antipodal pairs exact.
 if M==1:n=np.array([[1.,0,0]])
 else:
  z=1-2*(np.arange(M)+.5)/M;phi=np.arange(M)*2.399963229728653;n=np.array([np.sqrt(1-z*z)*np.cos(phi),np.sqrt(1-z*z)*np.sin(phi),z]).T
 for delta in [.1,.5,1.]:
  branches=[np.einsum('i,ijk->jk',s*v,pa) for v in n for s in [1,-1]]
  for echo in [False,True]:
   U=[]
   for B in branches:
    if echo:u=expm(-1j*T*(X-delta*B)/2)@expm(-1j*T*(X+delta*B)/2)
    else:u=expm(-1j*T*(X+delta*B))
    U.append(u)
   F=np.mean([abs(np.trace(target.conj().T@u))**2/4 for u in U]);psi=np.array([1,0]);rho=sum(np.outer(u@psi,(u@psi).conj()) for u in U)/len(U);pur=np.trace(rho@rho).real;rows.append(dict(pairs=M,dimension=2*M,delta=delta,echo=echo,Fe=F,purity=pur,mean_direction_norm=np.linalg.norm(sum(branches)/len(branches))))
pd.DataFrame(rows).to_csv(out/'quantum_source.csv',index=False);print(pd.DataFrame(rows).query('delta==.5').to_string(index=False))
