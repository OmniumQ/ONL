import numpy as np,csv
from pathlib import Path
from scipy.stats import norm
from ideal_scan import CODES,T1,PHI,bare
from circuit_scan import data_noise,increment,DUR,READ,RESET
P=Path(__file__).parent;co=CODES[3]

def read_bits(rng,bits,m,policy,pread=.01):
 N=bits.size;mu=norm.isf(pread);maxread=np.ones(N,np.int32);obs=np.zeros(N,np.int32)
 for j in range(m):
  bit=(bits>>j)&1;mean=(2*bit-1)*mu;y=rng.normal(mean,1.);nr=np.ones(N,np.int32)
  if policy=='three':y+=rng.normal(mean,1.)+rng.normal(mean,1.);nr[:]=3
  elif policy.startswith('ONL'):
   a=float(policy[3:]);r=np.abs(y)<=a;y+=np.where(r,rng.normal(mean,1.),0);nr+=r;r=r&(np.abs(y)<=a);y+=np.where(r,rng.normal(mean,1.),0);nr+=r
  obs|=(y>0).astype(np.int32)<<j;maxread=np.maximum(maxread,nr)
 return obs,maxread

def flag_increment(N,p2,policy,rng,flag_prep=.001):
 n=co.n;m=co.m;x=np.zeros(N,np.int32);z=x.copy();s=x.copy();flag=x.copy()
 for j,(gx,gz) in enumerate(co.g):
  ax=np.zeros(N,np.int32);az=(rng.random(N)<.001).astype(np.int32);fx=(rng.random(N)<flag_prep).astype(np.int32);fz=np.zeros(N,np.int32)
  seq=[(k,(gx>>k)&1,(gz>>k)&1) for k in range(n) if ((gx|gz)>>k)&1]
  for i,(k,X,Z) in enumerate(seq):
   if i in (1,3):
    data_noise(rng,x,z,n,DUR);az^=fz;fx^=ax
    f=np.where(rng.random(N)<p2,rng.integers(1,16,N),0);ax^=f&1;az^=(f>>1)&1;fx^=(f>>2)&1;fz^=(f>>3)&1
   data_noise(rng,x,z,n,DUR);az^=(((x>>k)&1)*Z)^(((z>>k)&1)*X);x^=(ax*X)<<k;z^=(ax*Z)<<k
   f=np.where(rng.random(N)<p2,rng.integers(1,16,N),0);ax^=f&1;az^=(f>>1)&1;x^=((f>>2)&1)<<k;z^=((f>>3)&1)<<k
  s|=az<<j;flag|=fx<<j
 obs,maxread=read_bits(rng,s|(flag<<m),2*m,policy);dt=maxread*READ+RESET;data_noise(rng,x,z,n,dt);return x,z,obs,24*DUR+dt

def run(flag,p2,policy,Ncal,N,cycles,seed):
 rng=np.random.default_rng(seed);S=16;K=64;O=256 if flag else 16;counts=np.zeros((O,S,4),np.int64)
 def step(nn):return flag_increment(nn,p2,policy,rng) if flag else increment(co,nn,p2,policy,rng)
 for k in range((Ncal+49999)//50000):
  nn=min(50000,Ncal-k*50000);x,z,o,t=step(nn);np.add.at(counts,(o,co.synd[x,z],co.cls[x,z]),1)
 T=counts/counts.sum();ix=np.arange(K);sy=ix//4;lo=ix%4;mats=np.stack([T[o^sy[:,None],sy[:,None]^sy[None,:],lo[:,None]^lo[None,:]] for o in range(O)])
 x=np.zeros(N,np.int32);z=x.copy();elapsed=np.zeros(N);post=np.zeros((N,K));post[:,0]=1;rows=[]
 for j in range(1,max(cycles)+1):
  dx,dz,o,t=step(N);o^=co.synd[x,z];x^=dx;z^=dz;elapsed+=t
  for v in np.unique(o):
   mask=o==v;post[mask]=post[mask]@mats[v]
  sums=post.sum(1);zero=sums==0;post[zero]=1/K;sums[zero]=1;post/=sums[:,None]
  if j in cycles:
   sy=co.synd[x,z];l=co.cls[x,z];guess=post.reshape(N,S,4)[np.arange(N),sy].argmax(1);err=guess!=l;p=err.mean();rows.append(dict(flag=flag,p2=p2,policy=policy,cycles=j,N=N,Ncal=Ncal,time_mean_us=elapsed.mean(),bare=bare(elapsed,T1,PHI).mean(),logical=p,se=np.sqrt(p*(1-p)/N)))
 return rows
if __name__=='__main__':
 rows=[];seed=177
 for flag in [False,True]:
  for p in [.0002,.001,.002,.003,.005]:
   for pol in ['ONL1.6']:
    seed+=1;rows+=run(flag,p,pol,200000,20000,[1,5,10,20],seed);print(rows[-2],flush=True)
 for pol in ['one','three','ONL1.0','ONL2.0']:
  seed+=1;rows+=run(True,.002,pol,200000,20000,[1,5,10,20],seed);print(rows[-2],flush=True)
 with (P/'flag.csv').open('w') as f:w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
