# Reuse numerical definitions without running the first sweep.
from pathlib import Path
exec((Path(__file__).parent/'run.py').read_text().split('# ideal null and logical algebra')[0])
from scipy.sparse import csr_matrix
from scipy.sparse.linalg import expm_multiply
from itertools import combinations
from functools import reduce
from time import perf_counter
n=4; d=16; Id=np.eye(d,dtype=complex)
def op4(a,k):return reduce(np.kron,[a if i==k else I for i in range(4)])
A4=[[op4(a,k) for k in range(4)] for a in ps]; J=[sum(A4[j])/2 for j in range(3)]
# explicit singlet pair and spin-1 pair coupled to singlet
s=np.array([0,1,-1,0],complex)/np.sqrt(2); t0=np.array([0,1,1,0],complex)/np.sqrt(2);tp=np.array([1,0,0,0],complex);tm=np.array([0,0,0,1],complex)
V4=np.stack([np.kron(s,s),(np.kron(tp,tm)-np.kron(t0,t0)+np.kron(tm,tp))/np.sqrt(3)],axis=1); P4=V4@V4.conj().T
sw=[]; names=[]
for i,j in combinations(range(4),2):
 sw.append((Id+sum(A4[k][i]@A4[k][j] for k in range(3)))/2); names.append(f'{i+1}{j+1}')
# build two-local exchange logical control operators by real least squares on code
basis=[Id]+sw; B=np.stack([vec(V4.conj().T@q@V4).real for q in basis],axis=1)
Hs=[]; coeffs=[]
for a in [X,Z]:
 c=np.linalg.lstsq(B,vec(a).real,rcond=None)[0]; H=sum(v*q for v,q in zip(c,basis)); Hs.append(H);coeffs.append(c.tolist())
checks={'orthogonality_error':float(np.linalg.norm(V4.conj().T@V4-I)), 'collective_null_norm_max':float(max(np.linalg.norm(q@V4) for q in J)), 'exchange_logical_error':float(max(np.linalg.norm(V4.conj().T@q@V4-a) for q,a in zip(Hs,[X,Z]))), 'exchange_leakage_max':float(max(np.linalg.norm((Id-P4)@q@V4) for q in Hs)), 'exchange_commutator_max':float(max(np.linalg.norm(q@j-j@q) for q in Hs for j in J)), 'exchange_coefficients':dict(zip(['X','Z'],[dict(zip(['I']+names,c)) for c in coeffs]))}
M0=np.stack([vec(np.outer(V4[:,i],V4[:,j].conj())) for i in range(2) for j in range(2)],axis=1)
# full Lindblad, sparse; same rates as other methods. No rotation / switch overhead.
local_gen=sum(dis(a/2) for sub in A4 for a in sub)/3; amp_gen=sum(dis(op4(A,k)) for k in range(4))
def calc(C,loc,amp):
 l,U=np.linalg.eigh(C); return csr_matrix(sum(max(l[k],0)*dis(sum(U[j,k]*J[j] for j in range(3))) for k in range(3))+loc*local_gen+amp*amp_gen)
def metric4(M,U):
 W=V4@U
 F=sum(np.vdot(W[:,i],mat(M[:,2*i+j],d)@W[:,j]) for i in range(2) for j in range(2)).real/4
 surv=sum(np.trace(P4@mat(M[:,2*i+i],d)).real for i in range(2))/2
 tr=max(abs(np.trace(mat(M[:,2*i+j],d))-(i==j)) for i in range(2) for j in range(2))
 C=np.block([[mat(M[:,2*i+j],d)/2 for j in range(2)] for i in range(2)])
 return F,1-surv,tr,np.linalg.eigvalsh((C+C.conj().T)/2).min()
scenarios={'static':(np.zeros(8),.8,.015,.03,.01), 'slow':(np.deg2rad([0,8,16,24,32,40,48,56]),.8,.015,.03,.01),'rotate':(np.deg2rad([0,30,60,90,120,150,180,210]),.8,.015,.03,.01),'jump':(np.deg2rad([0,90,0,90,0,90,0,90]),.8,.015,.03,.01),'isotropic':(np.zeros(8),0.,.28,.03,.01),'local_dominant':(np.deg2rad([0,30,60,90,120,150,180,210]),.08,.015,.55,.2),'ideal_isotropic':(np.zeros(8),0.,.28,0.,0.)}
rows=[]
for label,(angles,g,tr,loc,amp) in scenarios.items():
 for task in ['idle','gate']:
  M=M0.copy();U=I.copy(); t=perf_counter(); dt=.5
  for k,theta in enumerate(angles):
   L=calc(Cmat(theta,g,tr),loc,amp)
   if task=='gate':
    h=np.pi/8/dt; L=L+csr_matrix(hgen(h*Hs[k%2]));U=expm(-1j*h*[X,Z][k%2]*dt)@U
   M=expm_multiply(L*dt,M)
  f,leak,trerr,ch=metric4(M,U);rows.append(dict(scenario=label,task=task,F_e=f,leakage=leak,trace_error=trerr,choi_min=ch,elapsed=4.,switches=0,cpu_seconds=perf_counter()-t))
pd.DataFrame(rows).to_csv(D/'four_qubit.csv',index=False)
(D/'four_qubit_checks.json').write_text(json.dumps(checks,indent=2));print(json.dumps(checks,indent=2));print(pd.DataFrame(rows).to_string(index=False))
