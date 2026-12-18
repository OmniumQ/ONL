import numpy as np,pandas as pd
from scipy.linalg import expm
from itertools import product
from pathlib import Path
from source import select_c,labels
out=Path(__file__).parent
I=np.eye(2);X=np.array([[0,1],[1,0]],complex);Y=np.array([[0,-1j],[1j,0]]);Z=np.diag([1.,-1.]);pa=[X,Y,Z];V=np.eye(4)[:,[1,2]];P=V@V.T;I4=np.eye(4);ops=[np.kron(a,b) for a,b in product(pa,repeat=2)]
XL=(ops[0]+ops[4])/2;YL=(ops[3]-ops[1])/2;ZL=(np.kron(Z,I)-np.kron(I,Z))/2;J=(np.kron(Z,I)+np.kron(I,Z))/2
assert np.allclose(V.T@YL@V,Y)
rows=[]
for name,A in zip(labels[3:],ops):
 B=V.T@A@V;rows.append(dict(op=name,I=np.trace(B).real/2,X=np.trace(X@B).real/2,Y=np.trace(Y@B).real/2,Z=np.trace(Z@B).real/2,leak=np.linalg.norm((I4-P)@A@V)))
pd.DataFrame(rows).to_csv(out/'xyz_projection.csv',index=False)
def diss(A):
 N=A.conj().T@A;return np.kron(A.conj(),A)-.5*(np.kron(I4,N)+np.kron(N.T,I4))
def ham(A):return -1j*(np.kron(I4,A)-np.kron(A.T,I4))
local=[np.kron(a,I) for a in pa]+[np.kron(I,a) for a in pa];amp=[np.kron(np.array([[0,1],[0,0]]),I),np.kron(I,np.array([[0,1],[0,0]]))]
# Same model of paired correlated noise paths. Independent local Pauli and amplitude damping remain.
# All Pauli pair directions are present, including six cross directions.
Ds=[diss(a)+diss(b) for a,b in zip(local[:3],local[3:])]+[diss(a) for a in ops]
basis=np.column_stack([np.outer(V[:,i],V[:,j]).ravel(order='F') for i in range(2) for j in range(2)])
seq_direct=[(YL,np.pi/2)]
# U=Rz(pi/2) Rx(pi/2) Rz(-pi/2); chronological right-to-left
seq_comp=[(ZL,-np.pi/2),(XL,np.pi/2),(ZL,np.pi/2)]
Utarget=expm(-1j*np.pi*Y/4)
results=[]
for noise in [0.,.01,.1]:
 for corr in [0.,.9,1.]:
  for kind in ['none','ONL','OMNL','OONL']:
   w=noise*np.array([.1,.3,.6,.3,.2,.1,.1,.1,.1,.1,.2,.4]);c=select_c(w,corr,kind,1.);z=w*(.15+.85*(1+c*c-2*corr*c));L=sum(x*d for x,d in zip(z,Ds))+.4*diss(J)+noise*.1*sum(map(diss,amp));
   for mode,seq in [('direct',seq_direct),('composite',seq_comp)]:
    S=basis.copy();U=np.eye(4,dtype=complex);duration=0.
    for A,angle in seq:
     dt=abs(angle)/5;U=expm(-1j*A*angle/2)@U;S=expm(ham(A)*angle/2+L*dt)@S;duration+=dt
    A=V.T@U@V;phase=np.trace(Utarget.conj().T@A)/2;err=np.linalg.norm(A-phase*Utarget);fe=surv=tr=0.
    for i in range(2):
     for j in range(2):
      rho=S[:,2*i+j].reshape(4,4,order='F');rr=V.T@rho@V;fe+=(Utarget[:,i].conj()@rr@Utarget[:,j]).real/4
      if i==j:surv+=np.trace(rr).real/2;tr+=np.trace(rho).real/2
    results.append(dict(noise=noise,corr=corr,kind=kind,mode=mode,Fe=fe,survival=surv,trace=tr,duration=duration,ideal_error=err,budget=c@c))
pd.DataFrame(results).to_csv(out/'xyz_gates.csv',index=False)
# A physical, two-level quantum source can entangle with data. Check finite direction modes independently.
A=sum(np.kron(a,b) for a,b in zip(pa,[ops[0],ops[4],ops[8]]));print('mediator squared',np.linalg.norm(A@A-3*np.eye(8)))
print(pd.DataFrame(rows));print(pd.DataFrame(results).query('noise==.1 and corr==.9').to_string(index=False))
