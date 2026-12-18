import numpy as np,pandas as pd
from pathlib import Path
from functools import reduce
from scipy.linalg import expm
out=Path(__file__).parent
I=np.eye(2);X=np.array([[0,1],[1,0]],complex);Y=np.array([[0,-1j],[1j,0]]);Z=np.diag([1.,-1.]);H=(X+Z)/np.sqrt(2);T=np.diag([1,np.exp(1j*np.pi/4)]);CZ=np.diag([1,1,1,-1]);S=np.eye(4)[[0,2,1,3]]
def op(s):return reduce(np.kron,[dict(I=I,X=X,Y=Y,Z=Z)[c] for c in s])
P=np.eye(32,dtype=complex)
for g in ['XZZXI','IXZZX','XIXZZ','ZXIXZ']:P=P@(np.eye(32)+op(g))/2
P0=P@(np.eye(32)+op('ZZZZZ'))/2;v=P0[:,np.argmax(P0.diagonal().real)];v/=np.linalg.norm(v);V=np.column_stack([v,op('XXXXX')@v]);errs=[np.eye(32)]+[op('I'*i+c+'I'*(4-i)) for i in range(5) for c in 'XYZ'];U=np.column_stack([e@V for e in errs]);rows=[]
def add(n,e):rows.append(dict(check=n,error=float(e)))
add('SEP_U_unitary',np.linalg.norm(U.conj().T@U-np.eye(32)))
for s,E in enumerate(errs):
 target=np.zeros((32,2));target[2*s:2*s+2]=I;add(f'SEP_syndrome_{s}',np.linalg.norm(U.conj().T@E@V-target))
K=[np.kron(np.eye(16)[:,[0]]@np.eye(16)[[s],:],I) for s in range(16)]
add('RESET_Kraus_completeness',np.linalg.norm(sum(a.conj().T@a for a in K)-np.eye(32)))
rng=np.random.default_rng(26)
for j in range(16):
 # random joint syndrome/logical state, check reduced state is preserved by reset
 x=rng.normal(size=32)+1j*rng.normal(size=32);x/=np.linalg.norm(x);r=np.outer(x,x.conj());q=sum(a@r@a.conj().T for a in K);target=np.trace(r.reshape(16,2,16,2),axis1=0,axis2=2);add(f'RESET_logical_preservation_{j}',np.linalg.norm(q[:2,:2]-target));add(f'RESET_zero_syndrome_{j}',np.linalg.norm(q[2:,:]))
# coherent controlled logical swap: selector is a physical ancillary qubit, not a free oracle.
Kroute=np.kron(np.diag([1,0]),np.eye(4))+np.kron(np.diag([0,1]),S)
add('ROUTE_controlled_unitarity',np.linalg.norm(Kroute.conj().T@Kroute-np.eye(8)))
for j in range(8):
 ctrl,a,b=j>>2,(j>>1)&1,j&1;dest=4*ctrl+2*(b if ctrl else a)+(a if ctrl else b);add(f'ROUTE_basis_{j}',np.linalg.norm(Kroute[:,j]-np.eye(8)[:,dest]))
# gate references to ordinary matrices, up to global phase, not merely self-target
xl=(np.kron(X,X)+np.kron(Y,Y))/2;yl=(np.kron(Y,X)-np.kron(X,Y))/2;zl=(np.kron(Z,I)-np.kron(I,Z))/2;v2=np.eye(4)[:,[1,2]];w=np.kron(v2,v2);i4=np.eye(4);i16=np.eye(16);Z1=np.kron(zl,i4);Z2=np.kron(i4,zl)
for name,h,g in [('H',np.pi*np.kron(xl+zl,i4)/(2*np.sqrt(2)),np.kron(H,I)),('T',np.pi*Z1/8,np.kron(T,I)),('CZ',np.pi*(i16-Z1)@(i16-Z2)/4,CZ),('SWAP',np.pi*(i16-np.kron(xl,xl)-np.kron(yl,yl)-np.kron(zl,zl))/4,S)]:
 a=w.conj().T@expm(-1j*h)@w;phase=np.trace(g.conj().T@a)/4;add('logical_gate_reference_'+name,np.linalg.norm(a-phase*g))
pd.DataFrame(rows).to_csv(out/'keys_checks.csv',index=False);print(len(rows),max(r['error'] for r in rows));print(pd.DataFrame(rows).tail(5).to_string(index=False))
