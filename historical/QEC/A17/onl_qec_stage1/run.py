import numpy as np, csv, math, json
from pathlib import Path
from scipy.stats import binom
from scipy.linalg import null_space
from itertools import product
D=Path(__file__).parent
I=np.eye(2); X=np.array([[0,1],[1,0]]); Y=np.array([[0,-1j],[1j,0]]); Z=np.diag([1,-1]); P={'I':I,'X':X,'Y':Y,'Z':Z}
def mat(s):
 a=np.array([[1]])
 for c in s:a=np.kron(a,P[c])
 return a
codes={'bare':([], 'X','Z'),'rep3Z':(['XXI','IXX'],'ZZZ','XII'),'rep3X':(['ZZI','IZZ'],'XXX','ZII'),'rep5Z':(['XXIII','IXXII','IIXXI','IIIXX'],'ZZZZZ','XIIII'),'rep7Z':(['I'*i+'XX'+'I'*(5-i) for i in range(6)],'ZZZZZZZ','XIIIIII'),'five':(['XZZXI','IXZZX','XIXZZ','ZXIXZ'],'XXXXX','ZZZZZ'),'Steane':([s.replace('1',c).replace('0','I') for c in 'XZ' for s in ['1111000','1100110','1010101']],'XXXXXXX','ZZZZZZZ'),'Shor':(['ZZIIIIIII','IZZIIIIII','IIIZZIIII','IIIIZZIII','IIIIIIZZI','IIIIIIIZZ','XXXXXXIII','IIIXXXXXX'],'ZIIZIIZII','XXXIIIIII')}
def enc(s):
 return np.array([c in 'XY' for c in s],np.uint8),np.array([c in 'ZY' for c in s],np.uint8)
def build(g,lx,lz):
 n=len(lx); m=len(g); idx=np.arange(4**n,dtype=np.uint32); e=((idx[:,None] >> (2*np.arange(n,dtype=np.uint32)))&3).astype(np.uint8); x=e&1; z=e>>1
 # 0 I,1 X,2 Z,3 Y
 def anti(s):
  a,b=enc(s);return ((x@b+z@a)&1).astype(np.int64)
 syn=np.zeros(len(e),np.int64)
 for j,s in enumerate(g):syn|=anti(s)<<j
 lab=anti(lz)+2*anti(lx); groups=4*syn+lab
 mask=(sum(2<<(2*i) for i in range(n)))
 counts=np.stack([(e==j).sum(1) for j in range(4)],1)
 # distance: zero syndrome, nonzero logical label
 dist=int((n-counts[:,0])[(syn==0)&(lab!=0)].min())
 return n,m,groups,counts,mask,dist
B={k:build(*v) for k,v in codes.items()}
def masses(name,p,b,q):
 n,m,group,c,mask,d=B[name]; probs=np.array([1-p,p*(1-b)/2,p*b,p*(1-b)/2]); w=np.prod(probs**c,axis=1)
 w=(1-q)*w+q*w[np.arange(len(w))^mask]
 mass=np.bincount(group,weights=w,minlength=4*2**m).reshape(-1,4)
 assert abs(mass.sum()-1)<1e-10
 return mass
def risk(name,p,b,q):return max(0,1-masses(name,p,b,q).max(1).sum())
def write(name,rows):
 with open(D/name,'w') as f:
  w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
rows=[]
for p,b,q in product([.001,.01,.03,.05,.1],[1/3,.8,.95,.99],[0,.001,.01]):
 for name in B:rows.append(dict(p=p,Z_fraction=b,common_Z_probability=q,code=name,n=B[name][0],distance=B[name][-1],logical_error=risk(name,p,b,q)))
write('pauli_scan.csv',rows)
# exact collective noise KL, four singlet states from J^2 kernel
J=[sum(mat('I'*i+c+'I'*(3-i)) for i in range(4))/2 for c in 'XYZ']; V=null_space(sum(j@j for j in J)); assert V.shape==(16,2)
def kl(V,Es):
 vals=[]
 for a in Es:
  for b in Es:
   m=V.conj().T@a.conj().T@b@V;vals.append(np.linalg.norm(m-np.trace(m)/2*np.eye(2),2))
 return float(max(vals))
local=[np.eye(16)]+[mat('I'*i+c+'I'*(3-i)) for i in range(4) for c in 'XYZ']
checks={'DFS_collective_KL':kl(V,[np.eye(16)]+J),'DFS_local_KL':kl(V,local),'DFS_JP_max':max(float(np.linalg.norm(j@V)) for j in J)}
# exact repetition code coherent logical channel, no measurement error
coh=[]
for n,p,N in product([3,5,7],[.001,.01,.03],[1,100,1000,10000]):
 t=(n-1)//2; pl=binom.sf(t,n,p); b=math.comb(n-1,t)*(p*(1-p))**(n/2); a=1-2*pl; lam=complex(a,2*b); assert abs(lam)<=1+1e-12
 coh.append(dict(n=n,p=p,rounds=N,single_logical_error=pl,coherent_coefficient=b,coherent_total=(1-(lam**N).real)/2,twirled_total=-math.expm1(N*math.log1p(-2*pl))/2))
write('coherent.csv',coh)
# Bayesian source selects a code AND syndrome decoder, not given true bias; calibration counts Z among known nonidentity errors
# equal priors over four biases; p known; no code migration cost. restrict same maximum budget, not equal n.
bias=np.array([1/3,.8,.95,.99]); names=['rep3Z','rep5Z','rep7Z','five','Steane','Shor']; p=.01
adapt=[]
for q in [0,.001,.01]:
 M={c:np.array([masses(c,p,b,q) for b in bias]) for c in names}
 R={c:1-M[c].max(2).sum(1) for c in names}
 # fixed code with optimal decoder under prior, oracle code/decoder knowing true b
 fixed={c:1-M[c].mean(0).max(1).sum() for c in names}; f=min(fixed,key=fixed.get); oracle=np.min(np.stack(list(R.values())),axis=0).mean()
 for m in [0,1,5,20,100]:
  avg=0; same={c:0. for c in names}; choice={c:0. for c in names}
  for zc in range(m+1):
   joint=binom.pmf(zc,m,bias)/len(bias); mass=joint.sum()
   if mass==0:continue
   risks={c:mass-np.einsum('b,bsl->sl',joint,M[c]).max(1).sum() for c in names}; c=min(risks,key=risks.get);avg+=risks[c];choice[c]+=mass
   for c0 in names:same[c0]+=risks[c0]
  adapt.append(dict(q=q,calibration_errors=m,fixed_code=f,fixed_risk=fixed[f],adaptive_risk=avg,best_fixed_adaptive_decoder=min(same,key=same.get),fixed_adaptive_decoder_risk=min(same.values()),oracle_risk=oracle,choices=json.dumps(choice)))
write('adaptive.csv',adapt)
(D/'checks.json').write_text(json.dumps(checks,indent=2))
print('checks',checks)
for b in bias:
 print('p=.01 bias',b, [(c,round(risk(c,.01,b,0),9)) for c in B])
for q in [.001,.01]:
 print('q',q,'bias .99',[(c,round(risk(c,.01,.99,q),9)) for c in B])
print('coh', [a for a in coh if a['p']==.01 and a['rounds']==1000]);print('adapt',adapt)
