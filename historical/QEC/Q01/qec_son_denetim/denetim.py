import numpy as np
from scipy.linalg import expm
from scipy.sparse import csc_matrix, eye, kron
from scipy.sparse.linalg import expm_multiply
from itertools import product
from functools import reduce
import json
from pathlib import Path
I=np.eye(2); X=np.array([[0,1],[1,0]]); Z=np.diag([1,-1]); sm=np.array([[0,1],[0,0]]); kprod=lambda xs:reduce(np.kron,xs)
ops=lambda a:[kprod([a if j==i else I for j in range(3)]) for i in range(3)]
zs=ops(Z); xs=ops(X); sms=ops(sm); eye8=np.eye(8); plus=np.array([1,1])/np.sqrt(2); minus=np.array([1,-1])/np.sqrt(2)
V=np.stack([kprod([plus]*3),kprod([minus]*3)],axis=1); P=[E@V@V.T@E for E in [eye8]+zs]; R=[E@p for E,p in zip([eye8]+zs,P)]
# Physical parameters from latest TXT. Units: microseconds, rad/us.
chi=120**2*250/(1200*1450); g=2*np.pi*chi; Gamma=2*np.pi*1.8
T1=1/(.01+Gamma*(120/1200)**2*.01); T2=80.; phi=1/T2-1/(2*T1); corr=.0025; local=phi-corr
# Q, O, C auxiliary; conditional coupling and ideal correction jump; reset rate = cavity loss by hypothesis.
mat=lambda i,j:np.eye(3)[:,[i]]@np.eye(3)[[j],:]
H=g*np.kron(mat(0,1)+mat(1,0),eye8-P[0]); reset=np.kron(mat(0,2),P[0]); jumps=[np.kron(mat(2,1),r) for r in R[1:]]
# wrong actuator selects wrong correction (optional per successful correction), and jumps to C; reset unconditional option is used to avoid deadlock when new faults arrive in C.
# main: reset unconditional; archive P0-conditional also tested.
resetU=np.kron(mat(0,2),eye8)
enc=np.kron(np.eye(3)[:,[0]],V); v0=enc.reshape(-1)/np.sqrt(2); rho0=np.outer(v0,v0); target=V.reshape(-1)/np.sqrt(2)
def liou(H,jumps):
 d=H.shape[0]; h=csc_matrix(H); ii=eye(d,format='csc'); L=-1j*(kron(ii,h,format='csc')-kron(h.T,ii,format='csc'))
 for A in jumps:
  a=csc_matrix(A); aa=a.getH()@a; L+=kron(a.conjugate(),a,format='csc')-.5*(kron(ii,aa,format='csc')+kron(aa.T,ii,format='csc'))
 return L

def sim(full=True,active=True,conditional=False,wrong=0.,scale=1.,ts=[1.57,3.14,6.28,10.]):
 J=[np.sqrt(local/2)*np.kron(np.eye(3),z) for z in zs]+[np.sqrt(corr/2)*np.kron(np.eye(3),sum(zs))]
 if full:J += [np.sqrt(1/T1)*np.kron(np.eye(3),s) for s in sms]
 if active:
  J += [np.sqrt(Gamma*scale*(1-wrong))*a for a in jumps]+[np.sqrt(Gamma*scale)*(reset if conditional else resetU)]
  if wrong:
   for s in range(1,4):
    for j in range(1,4):
     if j!=s:J.append(np.sqrt(Gamma*scale*wrong/2)*np.kron(mat(2,1),zs[j-1]@P[s]))
 L=liou(np.kron(H*active,I),[np.kron(a,I) for a in J]); out=[]; rr=rho0.reshape(-1,order='F'); t0=0
 for t in ts:
  rr=expm_multiply(L*(t-t0),rr);t0=t;rho=rr.reshape((48,48),order='F');rd=np.trace(rho.reshape(3,16,3,16),axis1=0,axis2=2)
  rec=sum(np.kron(r,I)@rd@np.kron(r,I).conj().T for r in R)
  fe=np.vdot(target,rec@target).real
  fraw=np.vdot(target,rd@target).real
  popC=np.trace(rho[32:48,32:48]).real
  out.append(dict(t=t,pL=1-fe,raw=1-fraw,pC=popC,trace=float(np.trace(rho).real),min_eig=float(np.linalg.eigvalsh(rho).min())))
 return out
res={'params':dict(chi_MHz=chi,g_rad_us=g,Gamma_us=Gamma,T1_us=T1,T2_us=T2,local_phi_us=local,corr_phi_us=corr),'runs':{}}
for name,kw in [('phase_active',dict(full=False)),('phase_off',dict(full=False,active=False)),('full_active',{}),('full_off',dict(active=False)),('full_conditional',dict(conditional=True)),('full_wrong1pct',dict(wrong=.01)),('full_wrong5pct',dict(wrong=.05))]:
 res['runs'][name]=sim(**kw);print(name,[(x['t'],round(x['pL'],8),round(x['pC'],6)) for x in res['runs'][name]],flush=True)
res['bare']=[dict(t=t,full=1-(1+np.exp(-t/T1)+2*np.exp(-t/T2))/4,phase=(1-np.exp(-phi*t))/2) for t in [1.57,3.14,6.28,10.]]
# Auxiliary transfer in single syndrome: expected capture and reset time from coherent Q<->O, O->C, C->Q.
# integrated survival before capture: 2/Gamma + Gamma/(4g^2); reset adds 1/Gamma.
res['aux']={'capture_mean_us':2/Gamma+Gamma/(4*g*g),'cycle_mean_us':3/Gamma+Gamma/(4*g*g),'optimal_Gamma_for_cycle':np.sqrt(12)*g,'T1_loss_unfiltered_us':1/(.01+Gamma*(120/1200)**2)}
print(res['params'],res['bare'],res['aux'],flush=True)
Path(__file__).with_name('sonuclar.json').write_text(json.dumps(res,indent=2))
