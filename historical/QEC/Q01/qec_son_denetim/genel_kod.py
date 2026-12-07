import numpy as np, json, math
from functools import reduce
from itertools import product
from pathlib import Path
I=np.eye(2); X=np.array([[0,1],[1,0]]); Y=np.array([[0,-1j],[1j,0]]); Z=np.diag([1,-1]); Pa={'I':I,'X':X,'Y':Y,'Z':Z}; tp=lambda xs:reduce(np.kron,xs)
word=lambda s:tp([Pa[c] for c in s]); d=32; n=5
v=np.eye(d)[:,0].astype(complex)
for s in ('XZZXI','IXZZX','XIXZZ','ZXIXZ'):v=(v+word(s)@v)/2
v/=np.linalg.norm(v); w=word('XXXXX')@v; V=np.stack([v,w],axis=1); E=[np.eye(d)]+[word('I'*i+a+'I'*(n-i-1)) for i in range(n) for a in 'XYZ']; P=[e@V@V.conj().T@e for e in E]; assert np.linalg.norm(sum(P)-np.eye(d))<1e-12
# entangled input, same fidelity definition as bare; encoded final overlap after one correction.
psi=V.reshape(-1)/np.sqrt(2); rho0=np.outer(psi,psi.conj()); basis=[np.kron(e,I)@psi for e in E]
T1=89.83940290581512; T2=80; phi=1/T2-1/(2*T1); c=.0025; l=phi-c
zz=np.array([sum(1-2*int(b) for b in format(i,'05b')) for i in range(d)])
def channel(t,qgate=0.):
 rho=rho0.copy(); a=1-np.exp(-t/T1); b=(1-np.exp(-l*t))/2
 A=[np.diag([1,np.sqrt(1-a)]),np.array([[0,np.sqrt(a)],[0,0]])]
 for i in range(n):
  def apply(K):
   nonlocal rho
   J=[np.kron(tp([k if j==i else I for j in range(n)]),I) for k in K]
   rho=sum(k@rho@k.conj().T for k in J)
  apply(A);apply([np.sqrt(1-b)*I,np.sqrt(b)*Z]);
  if qgate:apply([np.sqrt(1-qgate)*I]+[np.sqrt(qgate/3)*p for p in [X,Y,Z]])
 # collective Gaussian phase damping, D[sqrt(c/2) sum Z], one-time exact (commutes with amplitude damping superoperator).
 fac=np.exp(-c*t*(zz[:,None]-zz[None,:])**2/4);rho*=np.repeat(np.repeat(fac,2,axis=0),2,axis=1)
 vals=np.array([np.vdot(b,rho@b).real for b in basis]); return vals.sum(),vals[0],np.trace(rho).real,np.linalg.eigvalsh(rho).min()
rows=[]
for t in [1.1,1.57,3.14,6.28,10.]:
 bare=1-(1+np.exp(-t/T1)+2*np.exp(-t/T2))/4
 for gate in [0.,.002]:
  f,p0,tr,emin=channel(t,gate)
  row=dict(t=t,extra_per_data_depolarizing=gate,bare_error=bare,ideal_error=1-f,raw_error=1-p0,readout_bit_max_ideal_reset=max(0.,1-((1-bare)/f)**.25) if f>1-bare else 0.,trace=tr,min_eig=emin)
  for q in [0.,.001,.005,.01]:
   # correct syndrome four bits probability, erroneous recovery maps to different syndrome; failed actuation no correction.
   eta=.99; row[f'err_q{q}_eta99']=1-(eta*(1-q)**4*f+(1-eta)*p0)
  rows.append(row);print(row,flush=True)
Path(__file__).with_name('genel_kod_sonuclari.json').write_text(json.dumps(rows,indent=2))
