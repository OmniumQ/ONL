import numpy as np,pandas as pd
from scipy.linalg import expm,logm
from scipy.sparse import csr_matrix,eye,kron
from scipy.sparse.linalg import expm_multiply
from itertools import product
from run import coeff,weights,G,modes,D
I=np.eye(2);X=np.array([[0,1],[1,0]],complex);Y=np.array([[0,-1j],[1j,0]]);Z=np.diag([1.,-1.]);pa=[X,Y,Z];I4=np.eye(4);S=np.diag([1,1j]);T=np.diag([1,np.exp(1j*np.pi/4)]);H=(X+Z)/np.sqrt(2);P0=np.diag([1,0]);P1=np.diag([0,1]);V2=np.eye(4)[:,[1,2]];V=np.kron(V2,V2);SW=np.eye(4)[[0,2,1,3]];ctrl=lambda A:np.kron(P0,I)+np.kron(P1,A);rot=lambda A:expm(-1j*np.pi*A/4)
gates={n:np.kron(a,I) for n,a in [('I',I),('X',X),('Y',Y),('Z',Z),('H',H),('S',S),('T',T),('RX',rot(X)),('RY',rot(Y)),('RZ',rot(Z))]}
gates.update({'CNOT':ctrl(X),'CY':ctrl(Y),'CZ':ctrl(Z),'CP':ctrl(T),'SWAP':SW,'iSWAP':np.array([[1,0,0,0],[0,0,1j,0],[0,1j,0,0],[0,0,0,1]]),'sqrtSWAP':expm(-1j*np.pi*(np.eye(4)-SW)/4)})
for a,b in product(range(3),repeat=2):gates['R'+ 'XYZ'[a]+'XYZ'[b]]=rot(np.kron(pa[a],pa[b]))
checks=[];rows=[];summary=[]
def K(arr):
 q=np.array([[1.]])
 for a in arr:q=np.kron(q,a)
 return q
for enc in [False,True]:
 v=V if enc else I4;d=v.shape[0];n=4 if enc else 2;Id=eye(d,format='csr');P=v@v.conj().T;B=np.column_stack([np.outer(v[:,i],v[:,j]).ravel(order='F') for i in range(4) for j in range(4)])
 def Dp(a):
  a=csr_matrix(a);z=a.getH()@a;return kron(a.conjugate(),a)-.5*(kron(Id,z)+kron(z.T,Id))
 def op(places):return K([places.get(i,I) for i in range(n)])
 Ds=[sum(Dp(op({i:a})) for i in range(n)) for a in pa]+[sum(Dp(op({i:a,i+1:b})) for i in range(n-1)) for a,b in product(pa,repeat=2)]
 Lc=sum(Dp((op({i:Z})+op({i+1:Z}))/2) for i in range(0,n,2)) if enc else sum(Dp(op({i:Z})/2) for i in range(n))
 La=sum(Dp(op({i:np.array([[0,1],[0,0]])})) for i in range(n));Llocal=sum(Ds[:3])/3
 def metric(out,u):
  fe=surv=tr=0.
  for i in range(4):
   for j in range(4):
    rr=out[:,4*i+j].reshape(d,d,order='F');q=v.conj().T@rr@v;fe+=(u[:,i].conj()@q@u[:,j]).real/16
    if i==j:surv+=np.trace(q).real/4;tr+=np.trace(rr).real/4
  return fe,surv,tr
 for name,u in gates.items():
  h=1j*logm(u);h=(h+h.conj().T)/2;hh=v@h@v.conj().T;uu=expm(-1j*hh);checks.append(dict(encoded=enc,gate=name,ideal_error=np.linalg.norm(v.conj().T@uu@v-u),leak=np.linalg.norm((np.eye(d)-P)@uu@v),unitary=np.linalg.norm(uu.conj().T@uu-np.eye(d))));lh=-1j*(kron(Id,csr_matrix(hh))-kron(csr_matrix(hh.T),Id))
  for prof in ['uniform','grouped','focused']:
   w,r=weights(3.5,0,prof,0,.045);dt=.2;best=[]
   for m in modes if enc else ['none']:
    c=coeff(w,r,m);ng=len(G[m]);rates=w*(.15+.85*(1+c*c-2*r*c));L=sum(a*b for a,b in zip(rates,Ds))+.5*Lc+.005*La+.00012*max(ng-1,0)*Llocal;extra=.06*(c@c)+.003*max(ng-1,0);out=expm_multiply((lh+dt*L).tocsr(),B);fe,surv,tr=metric(out,u);record=dict(encoded=enc,profile=prof,gate=name,mode=m,Fe=fe,survival=surv,trace=tr,control_pJ=extra*dt);rows.append(record);best.append((1-fe+.003*extra*dt,record))
   if enc:summary.append(min(best,key=lambda v:v[0])[1])
# Three logical controlled gates: ideal reference checks only, no noisy 6-physical simulation.
for name,u in [('Toffoli',np.kron(P0,I4)+np.kron(P1,ctrl(X))),('Fredkin',np.kron(P0,I4)+np.kron(P1,SW))]:
 v=np.kron(V,V2);hh=1j*logm(u);hh=(hh+hh.conj().T)/2;U=expm(-1j*v@hh@v.T);checks.append(dict(encoded=True,gate=name,ideal_error=np.linalg.norm(v.T@U@v-u),leak=np.linalg.norm((np.eye(64)-v@v.T)@U@v),unitary=np.linalg.norm(U.conj().T@U-np.eye(64))))
pd.DataFrame(rows).to_csv(D/'gates.csv',index=False);pd.DataFrame(checks).to_csv(D/'gate_checks.csv',index=False);pd.DataFrame(summary).to_csv(D/'gate_selection.csv',index=False);print(pd.DataFrame(summary).groupby(['profile','mode']).agg(n=('Fe','size'),Fe=('Fe','mean')));print('checks',pd.DataFrame(checks).max(numeric_only=True));print('n',len(rows))
