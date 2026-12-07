import numpy as np, csv, math
from pathlib import Path
from scipy.stats import norm
from scipy.integrate import quad
P=Path(__file__).parent
T1=89.83940290581512; T2=80.; PHI=1/T2-1/(2*T1); CORR=.0025
def pc(x):return int(x).bit_count()
def parse(s):return (sum((a in 'XY')<<i for i,a in enumerate(s)),sum((a in 'YZ')<<i for i,a in enumerate(s)))
def anti(a,b):return (pc(a[0]&b[1])+pc(a[1]&b[0]))%2
def act(a,v):
 j=np.arange(v.shape[0]); ph=np.array([(-1)**pc(int(k)&a[1]) for k in j]); out=np.empty_like(v);out[j^a[0]]=ph.reshape((-1,)+(1,)*(v.ndim-1))*v;return out
class Code:
 def __init__(self,name,gens,lx,lz,minus=()):
  self.name=name;self.n=len(lx);self.g=list(map(parse,gens));self.m=len(gens);self.lx=parse(lx);self.lz=parse(lz);n=self.n;d=2**n
  for k in range(d):
   v=np.eye(d,dtype=complex)[:,k];v=(v+act(self.lz,v))/2
   for j,g in enumerate(self.g):v=(v+(-1 if j in minus else 1)*act(g,v))/2
   if np.linalg.norm(v)>1e-9:break
  v/=np.linalg.norm(v);w=act(self.lx,v);self.V=np.stack([v,w],axis=1);assert abs(np.vdot(v,w))<1e-9
  assert all(anti(a,b)==0 for a in self.g for b in self.g)
  self.rep={};self.corr={};self.cls=np.zeros((d,d),np.int16);self.synd=np.zeros((d,d),np.int16)
  for x in range(d):
   for z in range(d):
    s=self.syndrome(x,z);l=anti((x,z),self.lz)+2*anti((x,z),self.lx);key=(s,l);wt=pc(x|z)
    if key not in self.rep or wt<pc(self.rep[key][0]|self.rep[key][1]):self.rep[key]=(x,z)
    if s not in self.corr or wt<pc(self.corr[s][0]|self.corr[s][1]):self.corr[s]=(x,z)
    self.synd[x,z]=s;self.cls[x,z]=l
  self.cx=np.array([self.corr[s][0] for s in range(2**self.m)]);self.cz=np.array([self.corr[s][1] for s in range(2**self.m)])
  psi=self.V/np.sqrt(2);self.basis=np.stack([act(self.rep[s,l],psi).reshape(-1) for s in range(2**self.m) for l in range(4)],axis=1)
  assert np.max(abs(self.basis.conj().T@self.basis-np.eye(2*d)))<1e-10
  self.minclass=np.array([anti(self.corr[s],self.lz)+2*anti(self.corr[s],self.lx) for s in range(2**self.m)])
  self.rho=np.outer(psi.ravel(),psi.ravel().conj());j=np.arange(d);self.zz=np.repeat(np.array([n-2*pc(x) for x in j]),2);self.ham=np.repeat(np.repeat(np.array([[pc(x^y) for y in j] for x in j]),2,0),2,1)
 def syndrome(self,x,z):return sum(anti((x,z),a)<<i for i,a in enumerate(self.g))
 def quantum(self,t,t1,phi,c,pg=0):
  n=self.n;d=2**n;rho=self.rho.copy();a=-np.expm1(-t/t1);j=np.arange(2*d);qidx=j//2
  for k in range(n):
   b=(qidx>>k)&1;exc=j[b==1];gr=j[b==0];scale=np.where(b==1,np.sqrt(1-a),1.);old=rho;rho=old*scale[:,None]*scale[None,:];rho[np.ix_(gr,gr)]+=a*old[np.ix_(exc,exc)]
  rho*=np.exp(-(phi-c)*t*self.ham-c*t*(self.zz[:,None]-self.zz[None,:])**2/4)
  for k in range(n):
   if not pg:break
   flip=j^(2<<k);sign=(-1.)**((qidx>>k)&1);rX=rho[np.ix_(flip,flip)];rZ=rho*sign[:,None]*sign[None,:];rY=rZ[np.ix_(flip,flip)];rho=(1-pg)*rho+pg/3*(rX+rY+rZ)
  probs=np.real(np.sum(self.basis.conj()*(rho@self.basis),axis=0)).reshape(-1,4);assert abs(probs.sum()-1)<1e-10 and probs.min()>-1e-10
  return dict(ideal=1-probs[np.arange(len(probs)),self.minclass].sum(),optimal=1-probs.max(axis=1).sum(),raw=1-probs[0,0],prob=probs)
CODES=[Code('DFS2',['ZZ'],'XX','ZI',minus=(0,)),Code('phase3',['XXI','IXX'],'ZZZ','XII'),Code('bit3',['ZZI','IZZ'],'XXX','ZII'),Code('perfect5',['XZZXI','IXZZX','XIXZZ','ZXIXZ'],'XXXXX','ZZZZZ'),Code('Steane7',['XXXXIII','XXIIXXI','XIXIXIX','ZZZZIII','ZZIIZZI','ZIZIZIZ'],'XXXXXXX','ZZZZZZZ')]
def bare(t,t1,phi):return 1-(1+np.exp(-t/t1)+2*np.exp(-t*(1/(2*t1)+phi)))/4
def bound17(t,t1,phi,c,pg=0):
 a=-np.expm1(-t/t1);p=-np.expm1(-(phi-c)*t)/2;p0=(1-a)**7*(1-p)**17*(1-pg)**17;return 1-p0*(1+7*a/(1-a)+17*p/(1-p)+17*pg/(1-pg))
def qmax(f,raw,b,m,eta):
 r=(1-b-(1-eta)*(1-raw))/(eta*(1-f));return max(0,1-r**(1/m)) if 0<r<1 else (1 if r<=0 else 0)
def read_adapt(p,a,b):
 mu=norm.isf(p);pdf=lambda y:norm.pdf(y-mu);r1=norm.cdf(a-mu)-norm.cdf(-a-mu);r2=quad(lambda y:pdf(y)*(norm.cdf(b-y-mu)-norm.cdf(-b-y-mu)),-a,a,epsabs=1e-10)[0]
 er=norm.cdf(-a-mu)+quad(lambda y:pdf(y)*(norm.cdf(-b-y-mu)+quad(lambda z:pdf(z)*norm.cdf(-mu-y-z),-b-y,b-y,epsabs=1e-10)[0]),-a,a,epsabs=1e-10)[0]
 return er,r1,r2
if __name__=='__main__':
 regimes=[('reference',T1,PHI,CORR),('phase_only',1e15,PHI,CORR),('relax_only',T1,0,0),('local_phase',T1,PHI,0),('collective_90pct',T1,PHI,PHI*.9),('dephase_dominant',300,.05,.01),('collective_only',1e15,.05,.05)]
 rows=[]
 for name,t1,phi,c in regimes:
  for t in [.1,.2,.5,1.1,2,5,10]:
   for pg in [0,.002] if name=='reference' else [0]:
    b=bare(t,t1,phi)
    for co in CODES:
     f=co.quantum(t,t1,phi,c,pg);rows.append(dict(regime=name,t=t,pg=pg,code=co.name,bare=b,ideal=f['ideal'],optimal=f['optimal'],raw=f['raw'],qmax_eta99=qmax(f['optimal'],f['raw'],b,co.m,.99),qmax_eta100=qmax(f['optimal'],f['raw'],b,co.m,1.)))
    u=bound17(t,t1,phi,c,pg);rows.append(dict(regime=name,t=t,pg=pg,code='DFS17_bound',bare=b,ideal=u,optimal=u,raw=None,qmax_eta99=max(0,1-((1-b)/(.99*(1-u)))**(1/6)),qmax_eta100=max(0,1-((1-b)/(1-u))**(1/6))))
  print('done',name,flush=True)
 with (P/'ideal.csv').open('w') as f:w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
 rr=[]
 for p in [.001,.003,.01,.02,.05]:
  mu=norm.isf(p)
  for label,q,r1,r2 in [('one',p,0,0),('two',norm.cdf(-mu*np.sqrt(2)),1,0),('three',norm.cdf(-mu*np.sqrt(3)),1,1)]+[(f'ONL{a}',*read_adapt(p,a,a)) for a in [1.,1.6,2.,2.5,3.]]:
   rr.append(dict(p=p,policy=label,q=q,r1=r1,r2=r2,mean_single=1+r1+r2,**{f'max_mean_{m}':1+(1-(1-r1)**m)+(1-(1-r2)**m) for m in [1,2,4,6]}))
 with (P/'readout.csv').open('w') as f:w=csv.DictWriter(f,fieldnames=list(rr[0]));w.writeheader();w.writerows(rr)
 print('done rows',len(rows),len(rr))
