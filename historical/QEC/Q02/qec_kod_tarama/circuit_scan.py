import numpy as np,csv,math
from pathlib import Path
from scipy.stats import norm
from ideal_scan import CODES,T1,PHI,CORR,bare
P=Path(__file__).parent
# Pauli-twirled circuit; serial controlled-P gates 40ns, parallel frozen-ancilla reads 300ns,
# reset 100ns. No ancilla idle, leakage, 1q basis-change faults. Terminal perfect syndrome.
DUR=.04; READ=.3; RESET=.1

def data_noise(rng,x,z,n,dt,t1=T1,phi=PHI,c=CORR):
 dt=np.asarray(dt);a=-np.expm1(-dt/t1);px=a/4;pz=(1+np.exp(-dt/t1)-2*np.exp(-dt*(1/(2*t1)+phi-c)))/4
 theta=rng.normal(size=x.size)*np.sqrt(2*c*dt);q=np.sin(theta/2)**2
 for k in range(n):
  u=rng.random(x.size);x^=((u<2*px).astype(np.int32)<<k);z^=((((u>=px)&(u<2*px+pz))^(rng.random(x.size)<q)).astype(np.int32)<<k)

def increment(co,N,p2,policy,rng,pread=.01,prep=.001):
 x=np.zeros(N,np.int32);z=x.copy();s=x.copy();n=co.n;m=co.m
 for j,(gx,gz) in enumerate(co.g):
  ax=np.zeros(N,np.int32);az=(rng.random(N)<prep).astype(np.int32)
  for k in range(n):
   X=(gx>>k)&1;Z=(gz>>k)&1
   if not (X or Z):continue
   data_noise(rng,x,z,n,DUR)
   az^=(((x>>k)&1)*Z)^(((z>>k)&1)*X)
   x^=(ax*X)<<k;z^=(ax*Z)<<k
   f=np.where(rng.random(N)<p2,rng.integers(1,16,N),0);ax^=f&1;az^=(f>>1)&1;x^=((f>>2)&1)<<k;z^=((f>>3)&1)<<k
  s|=az<<j
 mu=norm.isf(pread);maxread=np.ones(N,np.int32);obs=np.zeros(N,np.int32)
 for j in range(m):
  bit=(s>>j)&1;mean=(2*bit-1)*mu;y=rng.normal(mean,1.);nr=np.ones(N,np.int32)
  if policy=='three':y+=rng.normal(mean,1.)+rng.normal(mean,1.);nr[:]=3
  elif policy.startswith('ONL'):
   a=float(policy[3:]);r=np.abs(y)<=a;y+=np.where(r,rng.normal(mean,1.),0);nr+=r;r=r&(np.abs(y)<=a);y+=np.where(r,rng.normal(mean,1.),0);nr+=r
  obs|=(y>0).astype(np.int32)<<j;maxread=np.maximum(maxread,nr)
 dt=maxread*READ+RESET;data_noise(rng,x,z,n,dt)
 t=DUR*sum((a|b).bit_count() for a,b in co.g)+dt
 return x,z,obs,t

def simulate(co,N,p2,policy,cycles,seed):
 rng=np.random.default_rng(seed);x=np.zeros(N,np.int32);z=x.copy();elapsed=np.zeros(N);rows=[]
 for j in range(1,max(cycles)+1):
  dx,dz,o,t=increment(co,N,p2,policy,rng);o^=co.synd[x,z];x^=dx;z^=dz;elapsed+=t
  x^=co.cx[o];z^=co.cz[o]
  if j in cycles:
   sy=co.synd[x,z];cl=co.cls[x,z]^co.minclass[sy];err=(cl!=0);strict=(err|(sy!=0));b=bare(elapsed,T1,PHI).mean();p=err.mean()
   rows.append(dict(code=co.name,p2=p2,policy=policy,cycles=j,N=N,time_mean_us=elapsed.mean(),bare=b,logical=p,strict=strict.mean(),se=np.sqrt(p*(1-p)/N)))
 return rows

def bayes(co,p2,policy,Ncal,N,cycles,seed):
 rng=np.random.default_rng(seed);S=2**co.m;K=4*S;counts=np.zeros((S,S,4),np.int64)
 for k in range((Ncal+49999)//50000):
  nn=min(50000,Ncal-k*50000);x,z,o,t=increment(co,nn,p2,policy,rng);np.add.at(counts,(o,co.synd[x,z],co.cls[x,z]),1)
 T=counts/counts.sum();ix=np.arange(K);sy=ix//4;lo=ix%4
 mats=np.stack([T[o^sy[:,None],sy[:,None]^sy[None,:],lo[:,None]^lo[None,:]] for o in range(S)])
 x=np.zeros(N,np.int32);z=x.copy();elapsed=np.zeros(N);post=np.zeros((N,K));post[:,0]=1;rows=[]
 for j in range(1,max(cycles)+1):
  dx,dz,o,t=increment(co,N,p2,policy,rng);o^=co.synd[x,z];x^=dx;z^=dz;elapsed+=t
  for v in range(S):
   mask=o==v;post[mask]=post[mask]@mats[v]
  sums=post.sum(1);zero=sums==0;post[zero]=1/K;sums[zero]=1;post/=sums[:,None]
  if j in cycles:
   sy=co.synd[x,z];l=co.cls[x,z];guess=post.reshape(N,S,4)[np.arange(N),sy].argmax(1);err=guess!=l;p=err.mean();rows.append(dict(code=co.name,p2=p2,policy=policy,cycles=j,N=N,Ncal=Ncal,time_mean_us=elapsed.mean(),bare=bare(elapsed,T1,PHI).mean(),logical=p,se=np.sqrt(p*(1-p)/N)))
 return rows
if __name__=='__main__':
 rows=[];seed=20261205
 for co in [CODES[1],CODES[3],CODES[4]]:
  for p in [.0002,.002,.005]:
   for pol in ['one','ONL1.6','three']:
    seed+=1;rows+=simulate(co,20000,p,pol,[1,5,10],seed)
  print(co.name,'done',flush=True)
 with (P/'circuit.csv').open('w') as f:w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
 rr=[]
 for p in [.0002,.002]:
  for pol in ['one','ONL1.6','three']:
   seed+=1;rr+=bayes(CODES[3],p,pol,200000,20000,[1,5,10],seed);print('bayes',p,pol,rr[-1],flush=True)
 with (P/'bayes.csv').open('w') as f:w=csv.DictWriter(f,fieldnames=list(rr[0]));w.writeheader();w.writerows(rr)
