import numpy as np,pandas as pd
from scipy.optimize import brentq
from pathlib import Path
from r05_core import bits,lab,maps0,p0,pfull,recovery,fidelity
from source import ops,groups
from onl_sort import Source,Model
D=Path(__file__).parent
# effective Pauli events in common error frame: 1Q and DD on all five qubits, 5 CZ ring edges.
# Hypothetical effective error layer, NOT syndrome circuit or Willow code.
# Pauli Poisson rate for depolarizing channel of size q: rate=-log(1-q*p/(q-1))/q
p1=.00086; pi=.01115; pcz=.00454-2*p1
rate=lambda p,q:-np.log1p(-q*p/(q-1))/q
w=np.r_[np.full(3,rate(p1,4)+rate(pi,4)+2*rate(pcz,16)),np.full(9,rate(pcz,16))]
G={**groups,'OONL-Q':groups['OONL'],'none':[]}
def coeff(m,r):
 if m=='none':return np.zeros(12)
 v=w.copy()
 if m=='OONL-Q':v[3:]*=20
 gs=G[m];W=np.array([v[g].sum() for g in gs]);R=np.array([(v[g]*r[g]).sum() for g in gs]);N=np.array([len(g) for g in gs]);f=lambda l:R/(W+l*N)
 z=f(0)
 if N@(z*z)>1:z=f(brentq(lambda l:N@(f(l)**2)-1,0,100))
 c=np.zeros(12)
 for g,x in zip(gs,z):c[g]=x
 return c
# exact stochastic Pauli convolution. Each cycle has ideal correction; no faulty measurements or leakage included.
def calc(m,r,native,N=100):
 c=coeff(m,r);v=w*(.15+.85*(1+c*c-2*r*c));a=maps0[native][0];p=(p0 if native else pfull).copy();before=fidelity(p,native);f1=0
 for i in range(N):
  for x,gg in zip(v,ops):
   b=-np.expm1(-2*x)/2
   for e in gg:p=(1-b)*p+b*p[a^(lab[e] if native else e)]
  p=recovery(p,native,0)
  if i==0:f1=fidelity(p,native)
 return dict(mode=m,Fe_initial=before,Fe_1=f1,Fe_100=fidelity(p,native),control_norm=c@c,trace_error=abs(p.sum()-1)),p if native else np.bincount(lab,weights=p,minlength=64)
rows=[];checks=[]
for case,r in [('unknown_zero',np.zeros(12)),('uniform_0p8',np.full(12,.8)),('pair_axis_0p9',np.array([.1]*3+[.9,.1,.1,.1,.9,.1,.1,.1,.9]))]:
 candidates=[]
 for m in G:
  a,p=calc(m,r,True);b,q=calc(m,r,False);rows.append(dict(case=case,**a));checks.append(dict(case=case,mode=m,L1=abs(p-q).sum(),Fe_delta=abs(a['Fe_100']-b['Fe_100'])));candidates.append(a)
 idx=Model([Source(p=(1-x['Fe_100'],0,0),q=(0,0,0),v=(j,0),state=j%6) for j,x in enumerate(candidates)],0).sort()[0]
 print(case,'offline best',candidates[idx]['mode'])
pd.DataFrame(rows).to_csv(D/'five_qubit_diagnostic.csv',index=False);pd.DataFrame(checks).to_csv(D/'five_qubit_matched.csv',index=False)
print(pd.DataFrame(rows).to_string(index=False));print('max difference',pd.DataFrame(checks).L1.max())
