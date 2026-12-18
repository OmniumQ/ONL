from run import *
from functools import reduce
I=np.eye(2,dtype=complex); X=np.array([[0,1],[1,0]],complex); Y=np.array([[0,-1j],[1j,0]]); Z=np.diag([1.,-1.]);paulis=dict(I=I,X=X,Y=Y,Z=Z)
def op(s):return reduce(np.kron,[paulis[c] for c in s])
P=np.eye(32,dtype=complex)
for g in ['XZZXI','IXZZX','XIXZZ','ZXIXZ']:P=P@(np.eye(32)+op(g))/2
P0=P@(np.eye(32)+op('ZZZZZ'))/2;v=P0[:,np.argmax(np.diag(P0).real)];v/=np.linalg.norm(v);V=np.column_stack([v,op('XXXXX')@v]);errs=[np.eye(32)]+[op('I'*i+c+'I'*(4-i)) for i in range(5) for c in 'XYZ'];U=np.column_stack([e@V for e in errs]);ortho=np.max(abs(U.conj().T@U-np.eye(32)))
# code+reference maximally entangled state; after decoding syndrome, trace syndrome.
psi=V.reshape(32,2)/np.sqrt(2);bell=np.eye(2).reshape(4)/np.sqrt(2)
def extract(Ks):
 rho=np.zeros((4,4),complex)
 for K in Ks:
  z=(U.conj().T@K@psi).reshape(16,4);rho+=z.T@z.conj()
 return float(np.real(bell.conj()@rho@bell)),float(np.trace(rho).real),float(np.linalg.eigvalsh(rho).min())
rows=[]
for j,e in enumerate(errs):rows.append(dict(test='single_pauli',param=j,Fe=extract([e])[0],trace=extract([e])[1],min_eig=extract([e])[2]))
for i in range(1,16):
 for j in range(i+1,16):
  # distinct-site pair vs same site, reported individually
  f,t,m=extract([errs[i]@errs[j]]);rows.append(dict(test='two_pauli',param=f'{i},{j}',Fe=f,trace=t,min_eig=m))
for damp in [.01,.1,.5,1.]:
 K0=np.diag([1,np.sqrt(1-damp)]);K1=np.array([[0,np.sqrt(damp)],[0,0]]);ks=[np.kron(K,np.eye(16)) for K in [K0,K1]]
 f,t,m=extract(ks);rows.append(dict(test='amplitude_damping_single_site',param=damp,Fe=f,trace=t,min_eig=m))
 # two independent sites
 ks2=[np.kron(np.kron(a,b),np.eye(8)) for a in [K0,K1] for b in [K0,K1]];f,t,m=extract(ks2);rows.append(dict(test='amplitude_damping_two_sites',param=damp,Fe=f,trace=t,min_eig=m))
# logical SWAP gate between old A/new B, reference R. H=(I-SWAP)g/2, t=pi/g.
SW=np.array([[1,0,0,0],[0,0,1,0],[0,1,0,0],[0,0,0,1]],complex);H=(np.eye(4)-SW)/2
# axes old A,new B,R: entanglement A,R and fresh B
z=np.zeros((2,2,2),complex);z[0,0,0]=z[1,0,1]=1/np.sqrt(2)
for fraction in [0,.25,.5,.75,1.]:
 zz=(expm(-1j*np.pi*fraction*H)@z.reshape(4,2)).reshape(2,2,2)
 rnew=zz.reshape(2,4);rnew=rnew.T@rnew.conj();rold=zz.transpose(1,0,2).reshape(2,4);rold=rold.T@rold.conj()
 rows.append(dict(test='swap_new',param=fraction,Fe=float(np.real(bell@rnew@bell)),trace=float(np.trace(rnew).real),min_eig=float(np.linalg.eigvalsh(rnew).min())))
 rows.append(dict(test='swap_old',param=fraction,Fe=float(np.real(bell@rold@bell)),trace=float(np.trace(rold).real),min_eig=float(np.linalg.eigvalsh(rold).min())))
df=pd.DataFrame(rows);df.to_csv(out/'physical_checks.csv',index=False)
print('unitary',ortho,'single',df.query('test=="single_pauli"').Fe.min(),'pairs',df.query('test=="two_pauli"').Fe.value_counts().to_dict());print(df.tail(18).to_string(index=False))
(out/'physical_summary.json').write_text(json.dumps(dict(unitarity_max=float(ortho),single_min=float(df.query('test=="single_pauli"').Fe.min()),trace_max=float(abs(df.trace-1).max()),min_eig=float(df.min_eig.min()),rows=len(df)),indent=2))
