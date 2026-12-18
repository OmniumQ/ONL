import numpy as np,pandas as pd,json
from pathlib import Path
from scipy.linalg import expm
from scipy.constants import h,k
from scipy.special import roots_legendre
out=Path(__file__).parent
full=np.arange(1024); small=np.arange(64)
def bits(s):return sum(1<<i for i,c in enumerate(s) if c in 'XY') | (sum(1<<i for i,c in enumerate(s) if c in 'ZY')<<5)
def sym(a,b):return (((a&31)&(b>>5)).bit_count()+((b&31)&(a>>5)).bit_count())%2
obs=list(map(bits,['XZZXI','IXZZX','XIXZZ','ZXIXZ','ZZZZZ','XXXXX']));lab=np.array([sum(sym(int(a),b)<<i for i,b in enumerate(obs)) for a in full]);es=[bits('I'*i+c+'I'*(4-i)) for i in range(5) for c in 'XYZ'];pair=bits('ZZIII');C=np.zeros(16,dtype=int)
for e in es:C[lab[e]&15]=e
assert len(set(lab[es]&15))==15
cl=lab[C];rep=np.array([np.flatnonzero(lab==i)[0] for i in small]);assert np.all((lab[es]^cl[lab[es]&15])==0)
def maps(native):
 a=small if native else full;l=a if native else lab;d=l^cl[l&15];x=(d>>4)&1;z=(d>>5)&1;XX=16 if native else bits('XXXXX');ZZ=32 if native else bits('ZZZZZ');rec=a^(cl[l&15] if native else C[l&15]);return a,rec,a^((x^z)*XX)^((x^z)*ZZ),a^(x*ZZ),XX,ZZ,d
maps0={b:maps(b) for b in [False,True]}
def noise(p,rate,pr,dt,native):
 a=maps0[native][0];q=-np.expm1(-2*rate*dt/3)/2
 for e in es:p=(1-q)*p+q*p[a^(lab[e] if native else e)]
 q=-np.expm1(-2*pr*dt)/2;return (1-q)*p+q*p[a^(lab[pair] if native else pair)]
def recovery(p,native,err):
 a,rec,_,_,XX,ZZ,_=maps0[native];y=np.bincount(rec,weights=p,minlength=len(a));return (1-err)*y+err/3*(y[a^XX]+y[a^ZZ]+y[a^XX^ZZ])
def fidelity(p,native):return float(p[maps0[native][-1]==0].sum())
M=np.zeros((64,64));D=M.copy()
for i in small:
 for e in es:M[i^lab[e],i]+=1/3;M[i,i]-=1/3
 if i&15:D[i^cl[i&15],i]+=1;D[i,i]-=1
p0=expm(.02*M+10*D)[:,0];pfull=np.zeros(1024);pfull[rep]=p0
profiles={'R04':[(2,3.5,.5,10),(6,9,1,15),(9.5,10.2,.8,12),(15,20,1.5,20),(24,25,.6,8)],'long':[(2,13,1.1,15),(18,26,1.2,17)],'rapid':[(1+i*1.15,1.45+i*1.15,.9+.3*(i%3),12+2*(i%3)) for i in range(24)]}
gap=h*5e9;epj=gap/1e-12
def inputs(t,profile):
 for a,b,A,P in profiles[profile]:
  if a<=t<b:return A,P
 return 0.,0.
# R04 phenomenological buffer: B,E,Tq,Tr,input,cooling,valve work,transfer work,capture,dump,leak,incident
# ms, nW, pJ, mK. B is excitation proxy only.
def flows(y,A,P,policy):
 B,E,Tq,Tr=y[:4];v=0 if policy=='none' else (1 if policy=='continuous' or A==0 else (0 if policy=='event' else min(1,max(0,(max(B/1.5,E/30)-.3)/.3))))
 cb=0 if policy=='none' else .95*A*max(0,1-B/1.5);ce=0 if policy=='none' else .9*P*max(0,1-E/30);db=4*v*B;de=2*v*E;lb=.08*B;le=.02*E
 gamma=.002+(A-cb+lb)/5+.2/np.expm1(gap/(k*Tq/1000));control=.2*v;pq=.8+P-ce+le;pr=de+control;cool=Tq-10+5*(Tr-10)
 return np.array([cb-db-lb,ce-de-le,(pq-(Tq-10)-2*(Tq-Tr))/4,(pr-5*(Tr-10)+2*(Tq-Tr))/12,.8+P,cool,control,0,cb,db,lb,A]),gamma,v

def sim(profile='R04',mode='adaptive',period=.5,err=.001,pairrate=0,policy='continuous',native=True,reset=10.,banks=2,latent=1.,step=.05,keep=False,gate=True):
 p=p0.copy() if native else pfull.copy();y=np.r_[.12,2.,12.,11.,np.zeros(8)];dirty=np.full(banks,.08);active=0;hazard=0.;last=0.;origin=0.;scale=1/(1+y[0]/1.5+y[1]/30);ev=[];hist=[];count=0;gatecount=0;maxT=y[2];maxTr=y[3];maxerr=0.;maxdirty=0.;cumerr=0.;initial_energy=22.
 bounds={0.,30.};bounds.update(np.round(np.arange(0,30+step/2,step),10));bounds.update(round(v,10) for a,b,_,_ in profiles[profile] for v in (a,b));bounds.update(np.arange(2.5,30.1,2.5))
 if mode in ('fixed','stationary'):bounds.update(np.round(np.arange(period,30,period),10))
 ts=sorted(bounds);transfer=mode in ('fixed','adaptive')
 for a,b in zip(ts,ts[1:]):
  dt=b-a;A,P=inputs((a+b)/2,profile);f,g,v=flows(y,A,P,policy)
  hs=1/(1+y[0]/1.5+y[1]/30) if native else 1.;du=dt/hs
  def rhs(z):return hs*flows(z,A,P,policy)[0]
  mid=y+du/2*rhs(y);m2=y+du/2*rhs(mid);m3=y+du*rhs(m2);y+=du*(rhs(y)+2*rhs(mid)+2*rhs(m2)+rhs(m3))/6
  gm=flows(mid,A,P,policy)[1];p=noise(p,gm*latent,pairrate,dt,native);hazard+=dt*(5*gm+pairrate)
  dirty*=np.exp(-reset*dt);dirty[active]=1.
  if gate and abs(b/2.5-round(b/2.5))<1e-9:
   gatecount+=1;p=np.bincount(maps0[native][2 if gatecount%2 else 3],weights=p,minlength=len(p))
  dest=(active+1)%banks;d=dirty[dest] if transfer else 0.;qth=np.exp(-gap/(k*y[3]/1000));pe=1-(1-err)*(1-.01*d)*(1-qth)
  trigger=mode in ('fixed','stationary') and abs(b/period-round(b/period))<1e-8
  if mode in ('adaptive','adaptive_stationary'):trigger=hazard>=np.sqrt(2*max(pe,1e-12)) and b-last>=.1-1e-9
  if trigger and b<30-1e-9:
   old=fidelity(p,native);occ=float(p[((small if native else lab)&15)!=0].sum());p=recovery(p,native,pe);cost=(.03 if transfer else .02)+epj*occ;y[3]+=cost/12;y[7]+=cost
   if transfer:dirty[active]=1.;active=dest
   count+=1;cumerr+=pe;maxdirty=max(maxdirty,d)
   if keep:ev.append(dict(t_ms=b,source=count,origin_ms=origin,scale_ms=scale,u=(b-origin)/scale,bank=active,delta_ms=b-last,prior_hazard=hazard,dest_dirty=d,p_transfer=pe,pre_Fe=old,post_Fe=fidelity(p,native),B=y[0],E_pJ=y[1],Tq_mK=y[2],Tr_mK=y[3],cost_pJ=cost))
   hazard=0.;last=b;origin=b;scale=1/(1+y[0]/1.5+y[1]/30)
  maxT=max(maxT,y[2]);maxTr=max(maxTr,y[3]);maxerr=max(maxerr,abs(p.sum()-1))
  if keep:hist.append(dict(t_ms=b,source=count,bank=active,u=(b-origin)/scale,Fe=fidelity(p,native),B=y[0],E_pJ=y[1],Tq_mK=y[2],Tr_mK=y[3],valve=v,hazard=hazard,trace=p.sum()))
 p64=p if native else np.bincount(lab,weights=p,minlength=64);Ebal=y[1]+4*(y[2]-10)+12*(y[3]-10)-initial_energy-y[4]+y[5]-y[6]-y[7];Bbal=y[0]-.12-y[8]+y[9]+y[10]
 return dict(profile=profile,mode=mode,period=period,err=err,pair=pairrate,policy=policy,native=native,reset=reset,banks=banks,latent=latent,step=step,gate=gate,Fe=fidelity(p,native),cycles=count,gatecount=gatecount,control_pJ=y[6]+y[7],transfer_pJ=y[7],Tq_peak=maxT,Tr_peak=maxTr,B_final=y[0],E_final=y[1],energy_balance=Ebal,buffer_balance=Bbal,trace_error=maxerr,min_p=p64.min(),max_dirty=maxdirty,mean_transfer_error=cumerr/max(count,1)),p64,ev,hist

def run():
 rows=[];checks=[];events=[];hist=[]
 for prof in profiles:
  for cor in [0.,.005]:
   for md,period in [('none',.5),('fixed',.1),('fixed',.25),('fixed',.5),('fixed',1.),('fixed',2.),('fixed',4.),('adaptive',.5),('adaptive_stationary',.5),('stationary',.5)]:
    keep=prof=='R04' and cor==0 and md in ('adaptive','stationary','none');r,p,e,hh=sim(prof,md,period,pairrate=cor,keep=keep);rows.append(r)
    if keep:events.extend([dict(mode=md,**v) for v in e]);hist.extend([dict(mode=md,**v) for v in hh])
    if md in ('adaptive','stationary','fixed') and period==.5:
     b,q,_,_=sim(prof,md,period,pairrate=cor,native=False);checks.append(dict(mode=md,profile=prof,pair=cor,Fe_diff=abs(r['Fe']-b['Fe']),distribution_L1=np.abs(p-q).sum(),cycles_diff=r['cycles']-b['cycles'],Tq_diff=abs(r['Tq_peak']-b['Tq_peak'])))
 for err in [0.,.0001,.001,.005,.02]:
  for md in ['adaptive','fixed','adaptive_stationary']:rows.append(sim(mode=md,err=err)[0])
 for kap in [.1,1,10,100]:
  for banks in [2,3,4]:rows.append(sim(reset=kap,banks=banks)[0])
 for policy in ['none','event','guard','continuous']:
  for md in ['none','adaptive','stationary']:rows.append(sim(mode=md,policy=policy)[0])
 for step in [.1,.05,.025,.0125]:
  for md in ['fixed','adaptive']:rows.append(sim(mode=md,step=step)[0])
 df=pd.DataFrame(rows);df.to_csv(out/'results.csv',index=False);pd.DataFrame(checks).to_csv(out/'matched.csv',index=False);pd.DataFrame(events).to_csv(out/'source_events.csv',index=False);pd.DataFrame(hist).to_csv(out/'history.csv',index=False)
 print(df.iloc[:60][['profile','mode','period','pair','Fe','cycles','control_pJ','Tq_peak']].to_string(index=False));print('matched',checks);print('balance',df.energy_balance.abs().max(),df.buffer_balance.abs().max(),df.trace_error.max())
 # persistent common alpha=.5 rate mixture (capped 100), no latent oracle in schedule
 mem=[];nodes,w=roots_legendre(24);v=(nodes+1)/2;w=w/2;rate=np.minimum(np.tan(np.pi*v/2)**2,100.)
 for md in ['none','adaptive','stationary']:
  for z,ww in zip(rate,w):mem.append(dict(weight=ww,**sim(mode=md,latent=float(z))[0]))
  print('memory',md,sum(r['weight']*r['Fe'] for r in mem if r['mode']==md))
 pd.DataFrame(mem).to_csv(out/'memory.csv',index=False)
if __name__=='__main__':run()
