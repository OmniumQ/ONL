import numpy as np,pandas as pd
from scipy.optimize import brentq
from r05_core import *
from source import ops,groups,evolve
from onl_sort import Source,Model
from onl_as import select
from pathlib import Path
D=Path(__file__).parent
G={**groups,'OONL-Q':groups['OONL'],'MIX':[list(range(3))]+[[i] for i in range(3,12)],'none':[]}; modes=list(G)
def coeff(w,r,m):
 if m=='none':return np.zeros(12)
 w=w.copy()
 if m=='OONL-Q':w[3:]*=20
 gs=G[m]; W=np.array([w[g].sum() for g in gs]); R=np.array([(w[g]*r[g]).sum() for g in gs]); N=np.array([len(g) for g in gs]); f=lambda l:R/(W+l*N+1e-30); a=f(0)
 if N@(a*a)>1:a=f(brentq(lambda l:N@(f(l)**2)-1,0,1+max(W)*100))
 c=np.zeros(12)
 for g,x in zip(gs,a):c[g]=x
 return c
def parity(x):
 x=x.copy();x^=x>>8;x^=x>>4;x^=x>>2;x^=x>>1;return x&1
W64=1-2*parity(np.arange(64)[:,None]&np.arange(64)); A64=np.array([parity(np.arange(64)[:,None]&lab[g]).sum(1) for g in ops]).T
def noise(p,w,t,native):
 return W64@(np.exp(-2*t*(A64@w))*(W64@p))/64 if native else evolve(p,w,t,False)
def weights(t,seed,profile,b,gm):
 rng=np.random.default_rng(seed+1000);jitter=rng.uniform(.8,1.2,12);phase=rng.uniform(0,6.28,12);a=np.ones(12);r=np.full(12,.85);pair=.002;ex=1.;p=int(t//5)%3
 if profile=='grouped':a[[3,7,11]]=5;r[[4,5,6,8,9,10]]=.3;pair=.005
 if profile=='focused':a*=.12;a[(int(t//2)+seed)%3]=7;a[3+(int(t//2)+seed)%9]=12;r[:]=.5;r[a>1]=.96;pair=.008
 if profile=='alternating':a[(int(t//5)+seed)%3]=4;a[3+(int(t//5)+seed)%9]=6;pair=.003;ex=.25 if b==int(t//5)%2 else 2.5;r=.6+.3*np.sin(.4*t+phase)**2
 if profile=='mixed':
  pair=[.0005,.004,.008][p];ex=.4 if b==int(t//5)%2 else 2.;r[:]=.8
  if p==1:a[[3,7,11]]=6;r[[4,5,6,8,9,10]]=.25
  if p==2:a[3+(int(t//5)+seed)%9]=20;r[:]=.3;r[np.argmax(a)]=.98
 if profile=='uncorrelated':r[:]=0;pair=.005
 a*=jitter;a[:3]/=a[:3].sum();a[3:]/=a[3:].sum();return a*np.r_[np.full(3,gm*ex),np.full(9,pair)],r

def sim(profile,seed,strategy,native=True,swerr=.0008,latent=1.,replay=None,policy='continuous',dt=.5,pattern=None,initial_mode="ONL"):
 p=p0.copy() if native else pfull.copy();y=np.r_[.12,2.,12.,11.,np.zeros(8)];dirty=np.full(2,.08);active=0;mode=initial_mode;events=[];peak=12.;trace=0.;ids=set(range(64));ranks=[];sizes=[];fallback=0;minp=1.;N=round(30/dt);gate_seq=['H','S','X','Z','Y','H','S','X','H','Z','S','H'];gidx=0
 for i in range(N):
  t=i*dt;A,P=inputs(t+dt/2,'R04');gm=flows(y,A,P,policy)[1];qth=np.exp(-gap/(k*y[3]/1000));hs=1/(1+y[0]/1.5+y[1]/30) if native else 1.;du=dt/hs;raw=[weights(t,seed,profile,b,gm) for b in (0,1)];choices=modes if strategy=='adaptive' else [strategy];cache={}
  wa,rr=raw[active];feat=[float(rr.mean()),float(wa[3:].sum()/wa.sum()),float(wa[3:].max()/wa[3:].sum()),float(wa[:3].max()/wa[:3].sum()),float(raw[1-active][0][:3].sum()/wa[:3].sum()),float(modes.index(mode))]
  if strategy=='pattern':choices=list(dict.fromkeys([mode,str(pattern.predict([feat])[0])]))
  for m in choices:
   for b in (0,1):
    w,r=raw[b];c=coeff(w,r,m);ng=len(G[m]);rate=latent*w*(.15+.85*(1+c*c-2*r*c));rate[:3]+=.00012*max(0,ng-1)/3;cache[m,b]=(rate,c,.06*(c@c)+.003*max(0,ng-1))
  def trial(pp,m,action):
   b=1-active if action=='move' else active;change=m!=mode;ra,_,pa=cache[m,active];rb,c,pb=cache[m,b];dur=.2 if action=='move' else .1 if action=='recover' else 0.;extra=.025*dur/dt+.015*.05/dt*change;ra=ra.copy();rb=rb.copy();ra[:3]+=extra/3;rb[:3]+=extra/3
   q=noise(pp,ra,dt/2,native);err=1-(1-.001)*(1-qth)*(1-(.01*dirty[b] if action=='move' else 0))
   if action!='wait':q=recovery(q,native,err)
   if change:
    a,_,_,_,xx,zz,_=maps0[native];q=(1-swerr)*q+swerr/3*(q[a^xx]+q[a^zz]+q[a^xx^zz])
   q=noise(q,rb,dt/2,native);cost=(.03 if action=='move' else .02 if action=='recover' else 0)+.012*change;work=(pa+pb)/2;pred=noise(q,rb,dt,native)
   return 1-fidelity(pred,native)+.003*(cost+work*dt),q,cost,work,b,c
  acts=[(m,a) for m in choices for a in ('wait','recover','move')];pp=p;bound=0.
  if native:
   ids=select(dict(enumerate(np.sqrt(np.maximum(p,0)))),ids,1e-4,.25,'cost');ap=p.copy();ap[list(set(range(64))-ids)]=0;U,s,Vh=np.linalg.svd(ap.reshape(4,16),full_matrices=False);r=next(r for r in range(1,5) if 8*np.linalg.norm(s[r:])<=1e-7);pp=((U[:,:r]*s[:r])@Vh[:r]).ravel();bound=np.abs(p-pp).sum();ranks.append(r);sizes.append(len(ids))
  if replay is None:
   vals=[trial(pp,*a)[0] for a in acts];o=np.argsort(vals,kind='stable')
   if vals[o[1]]-vals[o[0]]<=2*bound:vals=[trial(p,*a)[0] for a in acts];fallback+=1
   if native:idx=Model([Source(p=(float(v),0.,0.),q=(0.,0.,0.),v=(j,0),state=j%6) for j,v in enumerate(vals)],0.).sort()[0]
   else:idx=int(np.argmin(vals))
  else:idx=acts.index((replay[i]['mode'],replay[i]['action']))
  m,action=acts[idx];score,p,cost,work,b,c=trial(p,m,action);prev=mode;mode=m;active=b
  def rhs(z):
   f=flows(z,A,P,policy)[0];f[3]+=work/12;f[6]+=work;return hs*f
  z1=rhs(y);z2=rhs(y+du*z1/2);z3=rhs(y+du*z2/2);z4=rhs(y+du*z3);y+=du*(z1+2*z2+2*z3+z4)/6;y[3]+=cost/12;y[7]+=cost;dirty*=np.exp(-10*dt);dirty[active]=1.;peak=max(peak,y[2]);trace=max(trace,abs(p.sum()-1));minp=min(minp,p.min());gate=''
  if abs((t+dt)/2.5-round((t+dt)/2.5))<1e-8:
   gate=gate_seq[gidx];gidx+=1
   if gate in ('H','S'):p=np.bincount(maps0[native][2 if gate=='H' else 3],weights=p,minlength=len(p))
  w,r=raw[active];events.append(dict(profile=profile,seed=seed,strategy=strategy,step=i,t_start=t,t_end=t+dt,source='Omega0',origin=t,scale=hs,u_end=du,prev_mode=prev,mode=m,action=action,bank=active,gate=gate,Fe=fidelity(p,native),B=y[0],E=y[1],Tq=y[2],Tr=y[3],cost=cost,work=work,norm=float(c@c),r_mean=float(r.mean()),pair_frac=float(w[3:].sum()/w.sum()),concentration=float(w[3:].max()/w[3:].sum()),score=score,candidates=len(acts),f0=feat[0],f1=feat[1],f2=feat[2],f3=feat[3],f4=feat[4],f5=feat[5]))
 ebal=y[1]+4*(y[2]-10)+12*(y[3]-10)-22-y[4]+y[5]-y[6]-y[7]
 return dict(profile=profile,seed=seed,strategy=strategy,native=native,dt=dt,swerr=swerr,latent=latent,policy=policy,Fe=fidelity(p,native),Tq_peak=peak,control_pJ=y[6]+y[7],switches=sum(e['prev_mode']!=e['mode'] for e in events),moves=sum(e['action']=='move' for e in events),recoveries=sum(e['action']=='recover' for e in events),gates=gidx,trace_error=trace,min_p=minp,energy_balance=ebal,AS_mean=np.mean(sizes) if native else 0,rank_mean=np.mean(ranks) if native else 0,fallback=fallback),p if native else np.bincount(lab,weights=p,minlength=64),events

def main():
 import sys,time
 pr=sys.argv[1]; rows=[];ev=[];checks=[];t0=time.time()
 for seed in range(4):
  for st in modes+['adaptive']:
   r,p,e=sim(pr,seed,st);rows.append(r)
   if st=='adaptive':ev.extend(e)
   if seed==0 and st=='adaptive':
    s,q,f=sim(pr,seed,st,native=False);checks.append(dict(profile=pr,Fe_delta=abs(r['Fe']-s['Fe']),distribution_L1=np.abs(p-q).sum(),decisions=sum((a['mode'],a['action'])!=(b['mode'],b['action']) for a,b in zip(e,f)),energy_delta=abs(r['control_pJ']-s['control_pJ'])))
 print(pr,'elapsed',round(time.time()-t0,1),flush=True);pd.DataFrame(rows).to_csv(D/f'results_{pr}.csv',index=False);pd.DataFrame(ev).to_csv(D/f'events_{pr}.csv',index=False);pd.DataFrame(checks).to_csv(D/f'matched_{pr}.csv',index=False)
if __name__=='__main__':main()
