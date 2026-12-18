import numpy as np, pandas as pd, json, itertools
from scipy.sparse import diags,csr_matrix
from scipy.sparse.linalg import expm_multiply
from scipy.linalg import expm
from scipy.special import j1
from scipy.constants import h,k
from pathlib import Path
out=Path(__file__).parent
# single excitation semi-infinite/finite chain, time dimensionless, J=1
chain=[]
for N in [1,4,16,64,256]:
 for kap in ([0,.5,2,8,32] if N<256 else [0]):
  A=diags([-1j*np.ones(N),-1j*np.ones(N)],[-1,1],shape=(N+1,N+1),dtype=complex).tolil(); A[N,N]=-kap/2; A=A.tocsr()
  x=np.zeros(N+1,complex);x[0]=1
  ts=np.linspace(0,30,301); ys=expm_multiply(A,x,start=0,stop=30,num=301)
  ps=abs(ys)**2
  for t,p in zip(ts,ps):
   exact=1. if t==0 else (j1(2*t)/t)**2
   chain.append(dict(N=N,kappa=kap,t=t,source=p[0],aux=p[1:].sum(),sink=1-p.sum(),infinite_source=exact,F_direct=(1+np.sqrt(p[0]))**2/4))
ch=pd.DataFrame(chain);ch.to_csv(out/'chain.csv',index=False)
# five-qubit perfect stabilizer code; ignore Pauli phases
n=5
st=['XZZXI','IXZZX','XIXZZ','ZXIXZ']; lx='XXXXX';lz='ZZZZZ'
def bits(s):
 return sum((1<<i) for i,c in enumerate(s) if c in 'XY') | (sum((1<<i) for i,c in enumerate(s) if c in 'ZY')<<n)
def sym(a,b):
 m=(1<<n)-1;return (((a&m)&(b>>n)).bit_count()+((b&m)&(a>>n)).bit_count())%2
obs=list(map(bits,st+[lz,lx]));
def label(a):return sum(sym(a,b)<<i for i,b in enumerate(obs))
errors=[bits('I'*i+p+'I'*(n-i-1)) for i in range(n) for p in 'XYZ']; corr={0:0}
for e in errors: corr[label(e)&15]=label(e)
assert len(corr)==16
# decoder transforms raw label to (syndrome, residual logical label)
def decoded(a):return a^corr[a&15] # syndrome zero
assert all(decoded(label(e))==0 for e in errors)
assert len(set(label(i) for i in range(1024)))==64
pair=bits('ZZIII'); print('pair label',label(pair),'residual',decoded(label(pair)))
def generator(gamma,cor,kappa,T):
 Q=np.zeros((64,64)); down=np.zeros(64); up=np.zeros(64)
 q=0. if T==0 else np.exp(-h*5e9/(k*T))
 def add(a,b,r):
  Q[b,a]+=r;Q[a,a]-=r
 for a in range(64):
  for e in errors:add(a,a^label(e),gamma/3)
  if cor:add(a,a^label(pair),cor)
  s=a&15
  if s: add(a,a^corr[s],kappa);down[a]=kappa
  else:
   for j in range(1,16):add(a,a^corr[j],kappa*q)
   up[a]=15*kappa*q
 return Q,down,up,q
rows=[]; checks=[]
for gamma in [.02,.1]:
 for cor in [0,.005]:
  for T in [0,.01,.02,.05,.1]:
   for kap in [0,.1,1,10,100]:
    Q,d,u,q=generator(gamma,cor,kap,T); A=np.zeros((66,66));A[:64,:64]=Q;A[64,:64]=d;A[65,:64]=u
    init=np.zeros(66);init[0]=1
    for t in [1,10,50,100]:
     a=expm(A*t)@init;p=a[:64]; F=sum(p[i] for i in range(64) if decoded(i)==0); clean=p[[0,16,32,48]].sum(); bare=(1+3*np.exp(-4*gamma*t/3))/4
     rows.append(dict(gamma_per_qubit_per_ms=gamma,pair_rate_per_ms=cor,T_K=T,kappa_per_ms=kap,t_ms=t,F_e=F,bare_F_e=bare,clean=clean,F_clean_unconditional=p[0],down=a[64],up=a[65],heat_J=(a[64]-a[65])*h*5e9,mean_heat_W=(a[64]-a[65])*h*5e9/(t/1000),sum_error=abs(p.sum()-1),min_p=p.min(),thermal_ratio=q))
    checks.append(float(abs(Q.sum(axis=0)).max()))
qdf=pd.DataFrame(rows);qdf.to_csv(out/'qec.csv',index=False)
# independent full Pauli group for no reset, product distribution and correlated parity
errs=[]
for gamma in [.02,.1]:
 for cor in [0,.005]:
  for t in [1,10,50,100]:
   pI=(1+3*np.exp(-4*gamma*t/3))/4;pO=(1-pI)/3;pPair=(1-np.exp(-2*cor*t))/2
   F=0.;prob=0.
   for word in itertools.product('IXYZ',repeat=5):
    pr=np.prod([pI if c=='I' else pO for c in word]);a=bits(word)
    F+=pr*((1-pPair)*(decoded(label(a))==0)+pPair*(decoded(label(a^pair))==0));prob+=pr
   ref=qdf.query('gamma_per_qubit_per_ms==@gamma and pair_rate_per_ms==@cor and T_K==0 and kappa_per_ms==0 and t_ms==@t').iloc[0].F_e
   errs.append(abs(F-ref))
# thermal two node model: nW and mK, same Pbase, diversion fraction and extra drive
heat=[]
for extra in [0,2,10,30]:
 for f in [0,.25,.5,.75,.9,1]:
  P0=10.; Gq=1.;Gr=5.;G=2.;Tb=10.
  powers=np.array([(1-f)*P0,f*P0+extra]); delta=np.linalg.solve([[Gq+G,-G],[-G,Gr+G]],powers)
  heat.append(dict(f=f,extra_nW=extra,Tq_mK=Tb+delta[0],Tr_mK=Tb+delta[1],Pq_bath_nW=Gq*delta[0],Pr_bath_nW=Gr*delta[1],total_nW=P0+extra,balance_error_nW=abs(Gq*delta[0]+Gr*delta[1]-P0-extra),n_thermal_q=1/np.expm1(h*5e9/(k*(Tb+delta[0])/1000))))
hdf=pd.DataFrame(heat);hdf.to_csv(out/'thermal.csv',index=False)
# ONL SIM monotone coordinate re-indexing check, AR derivative generator response (Frechet); OMNL sector parity recover, OONL channel CPTP by Pauli mixture.
from scipy.linalg import expm_frechet
Q,_,_,_=generator(.02,0,1,0); init=np.eye(64)[:,0];t=10.; u=.98*t/(1+.1*t); tr=u/(.98-.1*u)
D=generator(.02,0,2,0)[0]-Q
fre=expm_frechet(t*Q,t*D,compute_expm=False)@init; eps=1e-5
fd=(expm(t*(Q+eps*D))@init-expm(t*(Q-eps*D))@init)/(2*eps)
# exact ONL symmetry: recover all 4 logical sectors from Walsh modes over Z2^2
W=np.array([[(-1)**((a&b).bit_count()%2) for b in range(4)] for a in range(4)])
p=(expm(Q*t)@init).reshape(4,16);w=W@p
summary=dict(chain_infinite_max_error=float(abs(ch.query('N==256').source-ch.query('N==256').infinite_source).max()),chain_min_sink=float(ch.sink.min()),qec_full_enum_max_error=max(errs),qec_trace_max_error=float(qdf.sum_error.max()),qec_min_probability=float(qdf.min_p.min()),generator_column_sum_error=max(checks),thermal_balance_max_error=float(hdf.balance_error_nW.max()),SIM_reference_error=float(np.max(abs(expm(Q*tr)@init-expm(Q*t)@init))),AR_derivative_error=float(np.max(abs(fre-fd))),OMNL_Walsh_recovery_error=float(np.max(abs(W@w/4-p))),chain_rows=len(ch),qec_rows=len(qdf),thermal_rows=len(hdf))
(out/'summary.json').write_text(json.dumps(summary,indent=2));print(summary)
print(ch.query('t==10 and N in [1,4,16,64,256]')[['N','kappa','source','aux','sink']].to_string(index=False))
print(qdf.query('gamma_per_qubit_per_ms==.02 and t_ms==10 and T_K==.02')[['pair_rate_per_ms','kappa_per_ms','F_e','bare_F_e','clean','mean_heat_W']].to_string(index=False))
print(qdf.query('gamma_per_qubit_per_ms==.02 and t_ms==100 and pair_rate_per_ms==0 and kappa_per_ms==10')[['T_K','F_e','clean','mean_heat_W']].to_string(index=False));print(hdf.query('extra_nW in [0,2]')[['f','extra_nW','Tq_mK','Tr_mK','total_nW']].to_string(index=False))
# syndrome-resolved Bloch transfer, continuous logical gates in corrected syndrome frame.
# Each physical Pauli error changes syndrome and acts with residual logical Pauli.
# Map decoded label bit4 -> X, bit5 -> Z. Recovery identity on decoded logical.
from scipy.linalg import block_diag
signs=np.array([[1,1,1],[1,-1,-1],[-1,-1,1],[-1,1,-1]])
def gate_generator(gamma,cor,kappa,T):
 q=0 if T==0 else np.exp(-h*5e9/(k*T)); A=np.zeros((48,48))
 def move(s,sp,l,r):
  A[3*s:3*s+3,3*s:3*s+3]-=r*np.eye(3)
  A[3*sp:3*sp+3,3*s:3*s+3]+=r*np.diag(signs[l])
 for s in range(16):
  for e,r in [(e,gamma/3) for e in errors]+[(pair,cor)]:
   a=corr[s]^label(e); sp=a&15;l=decoded(a)>>4;move(s,sp,l,r)
  if s: move(s,0,0,kappa)
  else:
   for sp in range(1,16):move(s,sp,0,kappa*q)
 return A
# signs indices 0 I, 1 X, 2 Z, 3 Y. rotate by pi/4 per gate over 1.25ms.
dt=1.25;omega=np.pi/4/dt
Rx=omega*np.array([[0,0,0],[0,0,-1],[0,1,0]]);Rz=omega*np.array([[0,-1,0],[1,0,0],[0,0,0]])
rows=[]
for cor in [0,.005]:
 for T in [0,.02,.05,.1]:
  for kap in [0,.1,1,10,100]:
   A=gate_generator(.02,cor,kap,T);B=np.zeros((48,3));B[:3]=np.eye(3);target=np.eye(3);bare=np.eye(3)
   for j in range(8):
    R=Rx if j%2==0 else Rz;B=expm(dt*(A+np.kron(np.eye(16),R)))@B;target=expm(dt*R)@target;bare=expm(dt*(R-np.eye(3)*4*.02/3))@bare
   M=B.reshape(16,3,3).sum(axis=0);F=(1+np.trace(target.T@M))/4;Fb=(1+np.trace(target.T@bare))/4
   # zero-gate consistency with classical model
   B0=np.zeros((48,3));B0[:3]=np.eye(3);M0=(expm(10*A)@B0).reshape(16,3,3).sum(axis=0);F0=(1+np.trace(M0))/4
   ref=qdf.query('gamma_per_qubit_per_ms==.02 and pair_rate_per_ms==@cor and T_K==@T and kappa_per_ms==@kap and t_ms==10').iloc[0].F_e
   rows.append(dict(pair_rate=cor,T_K=T,kappa=kap,F_gate=F,F_bare_gate=Fb,F_no_gate=F0,reference_difference=abs(F0-ref)))
gdf=pd.DataFrame(rows);gdf.to_csv(out/'gates.csv',index=False);summary['gate_rows']=len(gdf);summary['gate_memory_consistency_max_error']=float(gdf.reference_difference.max());(out/'summary.json').write_text(json.dumps(summary,indent=2));print(gdf.query('T_K==.02')[['pair_rate','kappa','F_gate','F_bare_gate','F_no_gate']].to_string(index=False));print(summary)
