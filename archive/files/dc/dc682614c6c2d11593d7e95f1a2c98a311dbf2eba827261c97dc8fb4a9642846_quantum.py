from experiment import *
Z=bits(N);ii,jj=np.triu_indices(N,1);zp=Z[:,ii]*Z[:,jj]
def makeJ(d,t,s,x):
 o,h,sc,*_=old.chart(t,s);u,*_=old.coord(t,s);origin=np.zeros(d);origin[0]=o;k=np.array([np.cos(np.arange(d)+.31*j) for j in range(4)])
 feats=[]
 for i,p in enumerate(G.values()):
  Q=rotate(d,(-1)**i*(t*4+.1*i+.2*s));v=fct(p,k,Q,.5,sc,origin);feats.append(np.r_[v.real,v.imag])
 f=np.array(feats);J=.65*(f@f.T)/f.shape[1];np.fill_diagonal(J,0);b=.12*np.sin(np.arange(N)*.4+t)+.1*float(np.mean(R.qval(x)));return J,b
# Z bits in order -1,+1; rho_{+,-} = exp(-2ib)/2 * product cos(2A).
def reduced(A,b):
 c=np.cos(2*A);np.fill_diagonal(c,1.);return .5*np.exp(-2j*b)*c.prod(1)
def dense_reduced(psi,n):
 v=psi.reshape([2]*n);return np.array([np.sum(np.take(v,1,axis=i)*np.take(v,0,axis=i).conj()) for i in range(n)])
def dense_state(A,b):return np.exp(-1j*(Z@b+zp@A[ii,jj]))/np.sqrt(len(Z))
def entropy(c):
 p=np.clip(.5+abs(c),1e-15,1-1e-15);return -p*np.log2(p)-(1-p)*np.log2(1-p)
class GD(old.System):
 def __init__(self,d,mode,*args,**kw):
  super().__init__(*args,**kw);self.d=d;self.mode=mode;self.A=np.zeros((N,N));self.b=np.zeros(N);self.signal=0.;self.glog=[]
 def loc(self,t,x):return super().loc(t,x)-1j*.4*self.signal*np.einsum('ab,vbn->van',R.E,x)
 def step(self,t,x,dt,D):
  J,b=makeJ(self.d,t+dt/2,self.s,x);self.A+=dt*J;self.b+=dt*b;c=reduced(self.A,self.b) if self.mode=='factor' else dense_reduced(dense_state(self.A,self.b),N);self.signal=float(np.mean(1-2*c.real));self.glog.append(dict(t=t+dt,signal=self.signal,entropy_mean=float(entropy(c).mean()),entropy_max=float(entropy(c).max()),coherence_error=float(np.max(abs(c-reduced(self.A,self.b))))));return super().step(t,x,dt,D)
if __name__=='__main__':
 rows=[];hist=[];qb=[]
 for d in [3,4,5,6]:
  for p in [0,2]:
   pars=(p,0,10,.12,.2);init=GD(d,'factor',*pars,af=1.,lam=.35).init(.05,extended=True);cache={}
   for mode in ['dense','factor']:
    S=GD(d,mode,*pars,af=1.,lam=.35);y,h,metrics=old.solve(S,init,16,.001);cache[mode]=y;rows.append(dict(d=d,p=p,dimension=init.size,mode=mode,**metrics,entropy_mean=S.glog[-1]['entropy_mean'],entropy_max=S.glog[-1]['entropy_max'],coherence_error=max(g['coherence_error'] for g in S.glog),difference_vs_dense=norm(y-cache['dense'])));hist.extend(dict(d=d,p=p,mode=mode,**g) for g in S.glog)
   write('coupled_results.csv',rows);write('coupled_history.csv',hist);print(d,p,rows[-1]['difference_vs_dense'],flush=True)
 for n in [3,4,5,6,8,10,12,14,16,18,32,64,128,256,1024]:
  r=np.random.default_rng(n);features=r.normal(size=(n,4));A=.15*(features@features.T)/n;np.fill_diagonal(A,0);b=r.normal(size=n)*.1;c,tf=bench(lambda:reduced(A,b));td=err=None
  if n<=18:
   zz=bits(n)
   def densecalc():
    psi=np.exp(-1j*(zz@b+.5*np.einsum('ij,ij->i',zz@A,zz)))/np.sqrt(len(zz));return dense_reduced(psi,n)
   cd,td=bench(densecalc);err=float(np.max(abs(c-cd)))
  qb.append(dict(N=n,amplitudes=2**n,dense_bytes=16*2**n,phase_coefficients=n*(n-1)//2+n,dense_s=td,factor_s=tf,speedup=td/tf if td else None,error=err,entropy_mean=float(entropy(c).mean())))
 write('quantum_bench.csv',qb)
 print('coupled',len(rows),max(v['difference_vs_dense'] for v in rows),max(v['coherence_error'] for v in rows),flush=True)
