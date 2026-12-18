import numpy as np,pandas as pd
from scipy.sparse import csr_matrix,eye,kron
from scipy.sparse.linalg import expm_multiply
from scipy.linalg import expm
from pathlib import Path
out=Path(__file__).parent
I=np.eye(2);X=np.array([[0,1],[1,0]],complex);Y=np.array([[0,-1j],[1j,0]],complex);Z=np.diag([1.,-1.]);pa=[X,Y,Z]
def K(*a):
 z=np.array([[1.]])
 for b in a:z=np.kron(z,b)
 return z
V2=np.eye(4)[:,[1,2]];V=K(V2,V2);W=np.eye(4)
xl=(K(X,X)+K(Y,Y))/2;yl=(K(Y,X)-K(X,Y))/2;zl=(K(Z,I)-K(I,Z))/2
assert np.allclose(V2.T@xl@V2,X) and np.allclose(V2.T@yl@V2,Y) and np.allclose(V2.T@zl@V2,Z)
def model(enc):
 v=V if enc else W; ib=np.eye(4 if enc else 2);x,y,z=(xl,yl,zl) if enc else (X,Y,Z);d=v.shape[0];id=np.eye(d);X1=K(x,ib);Z1=K(z,ib);X2=K(ib,x);Z2=K(ib,z)
 hs={'H1':np.pi*(X1+Z1)/(2*np.sqrt(2)),'H2':np.pi*(X2+Z2)/(2*np.sqrt(2)),'T1':np.pi*Z1/8,'CZ':np.pi*(id-Z1)@(id-Z2)/4,'SWAP':np.pi*(id-K(x,x)-K(y,y)-K(z,z))/4}
 j=(K(Z,I)+K(I,Z))/2 if enc else Z/2;obs=[K(j,ib),K(ib,j)]
 local=[];amp=[]
 for j in range(4 if enc else 2):
  for p in pa:local.append(K(*[p if k==j else I for k in range(4 if enc else 2)]))
  amp.append(K(*[np.array([[0,1],[0,0]]) if k==j else I for k in range(4 if enc else 2)]))
 def liou(H):return -1j*(kron(eye(d),csr_matrix(H))-kron(csr_matrix(H.T),eye(d)))
 def diss(L):
  a=csr_matrix(L);n=a.getH()@a;return kron(a.conjugate(),a)-.5*(kron(eye(d),n)+kron(n.T,eye(d)))
 return v,hs,liou,sum(map(diss,obs)),sum(map(diss,local))/3,sum(map(diss,amp)),diss(K(z,ib)),obs
seq=['H1','CZ','T1','H2','SWAP','CZ','H1','T1'];rows=[];checks=[]
for enc in [False,True]:
 v,hs,liou,Lc,Ll,La,Lcross,obs=model(enc);d=v.shape[0];P=v@v.T;basis=np.column_stack([np.outer(v[:,i],v[:,j].conj()).ravel(order='F') for i in range(4) for j in range(4)])
 for g,H in hs.items():
  U=expm(-1j*H);checks.append(dict(encoded=enc,gate=g,unitarity=np.max(abs(U.conj().T@U-np.eye(d))),leak_norm=np.linalg.norm((np.eye(d)-P)@U@v),common_commutator=max(np.linalg.norm(H@L-L@H) for L in obs)))
 for gc,gl,ga in [(0,0,0),(1,0,0),(1,.01,.005),(1,.1,.05),(.05,.1,.05)]:
  for duration in [.05,.2,.5]:
   for cross in [0,.02]:
    z=basis.copy();target=np.eye(4,dtype=complex)
    for name in seq:
     H=hs[name];target=(v.conj().T@expm(-1j*H)@v)@target;z=expm_multiply(liou(H)+duration*(gc*Lc+gl*Ll+ga*La+cross*Lcross),z)
    fe=0;surv=0;tr=0
    for i in range(4):
     for j in range(4):
      r=z[:,4*i+j].reshape(d,d,order='F');rr=v.conj().T@r@v;fe+=(target[:,i].conj()@rr@target[:,j]).real/16
      if i==j:surv+=np.trace(rr).real/4;tr+=np.trace(r).real/4
    rows.append(dict(encoded=enc,common=gc,local=gl,loss=ga,crosstalk=cross,gate_ms=duration,Fe=fe,survival=surv,trace=tr))
pd.DataFrame(rows).to_csv(out/'physical_gates.csv',index=False);pd.DataFrame(checks).to_csv(out/'gate_checks.csv',index=False)
print(pd.DataFrame(rows).query('gate_ms==.2 and crosstalk==0').to_string(index=False));print(pd.DataFrame(checks).to_string(index=False))
