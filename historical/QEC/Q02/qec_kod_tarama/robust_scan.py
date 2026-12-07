import numpy as np,csv
from scipy.stats import norm
from pathlib import Path
import flag_scan as fs
from ideal_scan import bare,T1,PHI
P=Path(__file__).parent
# correlated repetitions within each bit, independent between distinct bits.
def correlated_read(rng,bits,m,policy,pread=.01,rho=.0):
 N=bits.size;mu=norm.isf(pread);maxread=np.ones(N,np.int32);obs=np.zeros(N,np.int32)
 for j in range(m):
  bit=(bits>>j)&1;mean=(2*bit-1)*mu;latent=np.sqrt(rho)*rng.normal(size=N);sd=np.sqrt(1-rho);sample=lambda:mean+latent+sd*rng.normal(size=N);y=sample();nr=np.ones(N,np.int32)
  if policy=='three':y+=sample()+sample();nr[:]=3
  elif policy.startswith('ONL'):
   a=float(policy[3:]);r=np.abs(y)<=a;y+=np.where(r,sample(),0);nr+=r;r=r&(np.abs(y)<=a);y+=np.where(r,sample(),0);nr+=r
  obs|=(y>0).astype(np.int32)<<j;maxread=np.maximum(maxread,nr)
 return obs,maxread

def run(rho,policy,Ncal=200000,N=20000,seed=20261205):
 rng=np.random.default_rng(seed);co=fs.co;S=16;K=64;O=256;counts=np.zeros((O,S,4),np.int64);p2=.002
 fs.read_bits=lambda rng,bits,m,policy,pread=.01:correlated_read(rng,bits,m,policy,pread,rho)
 def step(nn):return fs.flag_increment(nn,p2,policy,rng)
 for k in range((Ncal+49999)//50000):
  nn=min(50000,Ncal-k*50000);x,z,o,t=step(nn);np.add.at(counts,(o,co.synd[x,z],co.cls[x,z]),1)
 T=counts/counts.sum();ix=np.arange(K);sy=ix//4;lo=ix%4;mats=np.stack([T[o^sy[:,None],sy[:,None]^sy[None,:],lo[:,None]^lo[None,:]] for o in range(O)])
 x=np.zeros(N,np.int32);z=x.copy();elapsed=np.zeros(N);post=np.zeros((N,K));post[:,0]=1;rows=[]
 for j in range(1,21):
  dx,dz,o,t=step(N);o^=co.synd[x,z];x^=dx;z^=dz;elapsed+=t
  for v in np.unique(o):
   mask=o==v;post[mask]=post[mask]@mats[v]
  sums=post.sum(1);zero=sums==0;post[zero]=1/K;sums[zero]=1;post/=sums[:,None]
  if j in (1,10,20):
   sy=co.synd[x,z];l=co.cls[x,z];guess=post.reshape(N,S,4)[np.arange(N),sy].argmax(1);err=guess!=l;p=err.mean();strict=(post.argmax(1)!=4*sy+l).mean();rows.append(dict(rho=rho,policy=policy,cycles=j,N=N,Ncal=Ncal,time_mean_us=elapsed.mean(),bare=bare(elapsed,T1,PHI).mean(),logical=p,strict_no_perfect_terminal=strict,se=np.sqrt(p*(1-p)/N)))
 return rows
if __name__=='__main__':
 rows=[];rng=np.random.default_rng(20261205);M=3000000
 for rho in [0,.2,.5,.8]:
  for pol in ['ONL1.6','three']:
   wrong=total=0
   for _ in range(6):
    obs,n=correlated_read(rng,np.ones(M//6,np.int32),1,pol,rho=rho);wrong+=np.sum(obs==0);total+=np.sum(n)
   q=wrong/M;rows.append(dict(rho=rho,policy=pol,q=q,mean_reads=total/M,N=M,se=np.sqrt(q*(1-q)/M)))
 with (P/'readout_correlation.csv').open('w') as f:w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
 print(rows,flush=True)
 rows=[]
 for k,rho in enumerate([0.,.2,.5,.8]):
  rows+=run(rho,'ONL1.0',seed=3033+k);print(rows[-2],flush=True)
 with (P/'robust.csv').open('w') as f:w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
