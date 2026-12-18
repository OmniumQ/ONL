import numpy as np, pandas as pd, json
from scipy.integrate import solve_ivp
from scipy.constants import h,k
from pathlib import Path
out=Path(__file__).parent
# R03 stabilizer labels, independently assembled from its published source.
n=5
st=['XZZXI','IXZZX','XIXZZ','ZXIXZ','ZZZZZ','XXXXX']
def bits(s):return sum((1<<i) for i,c in enumerate(s) if c in 'XY')|(sum(1<<i for i,c in enumerate(s) if c in 'ZY')<<n)
def sym(a,b):return ((((a&31)&(b>>5)).bit_count()+((b&31)&(a>>5)).bit_count())%2)
def label(a):return sum(sym(a,bits(s))<<i for i,s in enumerate(st))
errors=[label(bits('I'*i+c+'I'*(4-i))) for i in range(5) for c in 'XYZ']; corr={0:0,**{e&15:e for e in errors}}
assert len(corr)==16
correct=np.array([(i^corr[i&15])==0 for i in range(64)]); clean=np.array([i&15==0 for i in range(64)])
M=np.zeros((64,64));D=M.copy();U=M.copy();C=M.copy()
def add(A,a,b,r):A[b,a]+=r;A[a,a]-=r
for a in range(64):
 for e in errors:add(M,a,a^e,1/3)
 add(C,a,a^label(bits('ZZIII')),1)
 if a&15:add(D,a,a^corr[a&15],1)
 else:
  for s in range(1,16):add(U,a,a^corr[s],1)
# inherited nontrivial code state: independently evolved 1 ms prior source history
from scipy.linalg import expm
initial=expm((.02*M+10*D)*1)@np.eye(64)[:,0]
# t ms, heat nW, energy nW ms=pJ; noise excitation proxy (not J).
# each pulse: start,end, total excitation arrival /ms, heat nW
pulses=[(2,3.5,.5,10),(6,9,1.,15),(9.5,10.2,.8,12),(15,20,1.5,20),(24,25,.6,8)]
end=30.; Tb=10.; capB=1.5; capE=30.; leakB=.08; leakE=.02; eta=.95; etaE=.9; kd=4.; kh=2.; krec=10.; gap=h*5e9; epj=gap/1e-12
# state p[64], B,E,Tq,Tr, heat_in,heat_out, heat_control, heat_reset, incident_noise,captured_noise,dumped_noise,leaked_noise,residual_noise
x0=np.r_[initial,.12,2.,12.,11.,np.zeros(9)]
assert len(x0)==77
# thermal heat capacities pJ/mK and conductances nW/mK
Cq,Cr=4.,12.; Gq,Gr,Gqr=1.,5.,2.
def inputs(t):
 for a,b,A,P in pulses:
  if a<=t<b:return A,P
 return 0.,0.
def sense(t,delay):return inputs(t-delay)[0]>0

def rhs(x,A,P,on,policy,capacity=1.,pair=0.):
 p=x[:64]; B,E,Tq,Tr=x[64:68]; capture=policy!='none' and policy!='reset_only'
 drain=(policy in ['continuous','reset_only']) or (policy in ['event','hybrid'] and not on)
 reset=policy in ['continuous','hybrid','guard','reset_only'] or (policy=='event' and not on)
 if policy=='guard':
  # Source-conditioned valve: quiet=fully open; active=only open as capacity is approached.
  r=max(B/(capB*capacity), E/(capE*capacity))
  drain=1. if not on else np.clip((r-.30)/.30,0,1)
 # capture is causal; detection latency affects capture and release; continuous is always ready
 ready=capture and (policy=='continuous' or on)
 cb=eta*A*max(0,1-B/(capB*capacity)) if ready else 0.
 ce=etaE*P*max(0,1-E/(capE*capacity)) if ready else 0.
 db=kd*B*float(drain); de=kh*E*float(drain)
 lb=leakB*B; le=leakE*E
 gamma=.002+(A-cb+lb)/5 + .2/np.expm1(gap/(k*Tq/1000))
 kr=krec if reset else 0.; q=np.exp(-gap/(k*Tr/1000))
 pp=(gamma*M+pair*C+kr*D+kr*q*U)@p
 resetheat=epj*kr*(p[~clean].sum()-15*q*p[clean].sum())
 control=.2*float(drain)+.15*float(reset)
 pq=.8+P-ce+le; pr=de+control+resetheat
 cool=Gq*(Tq-Tb)+Gr*(Tr-Tb)
 return np.r_[pp,cb-db-lb,ce-de-le,(pq-Gq*(Tq-Tb)-Gqr*(Tq-Tr))/Cq,(pr-Gr*(Tr-Tb)+Gqr*(Tq-Tr))/Cr,.8+P,cool,control,resetheat,A,cb,db,lb,A-cb+lb]

def simulate(policy,delay=0.,capacity=1.,pair=0.,native=True,record=False):
 # source origin is event, scale selected from inherited state, not from future observation.
 boundaries=sorted(set([0.,end]+[v for a,b,_,_ in pulses for v in (a,b,a+delay,b+delay) if 0<v<end]))
 x=x0.copy(); rows=[]; event=[]
 for j,(a,b) in enumerate(zip(boundaries,boundaries[1:])):
  A,P=inputs((a+b)/2); on=sense((a+b)/2,delay)
  # scale h in ms; chosen from current source occupation and thermal energy, no future dependence
  hs=1/(1+x[64]/(capB*capacity)+x[65]/(capE*capacity)) if native else 1.
  o=a; duration=(b-a)/hs
  f=lambda u,y:hs*rhs(y,A,P,on,policy,capacity,pair)
  times=np.linspace(0,duration,max(2,int(np.ceil((b-a)/.025))+1))
  sol=solve_ivp(f,(0,duration),x,t_eval=times,rtol=2e-10,atol=2e-12,method='DOP853')
  assert sol.success
  if record:
   event.append(dict(event=j+1,origin_ms=o,scale_ms=hs,direction='+0' if on else '-0',inherited_B=x[64],inherited_E_pJ=x[65],inherited_Tq_mK=x[66],inherited_Fe=x[:64][correct].sum(),incoming=A,heat=P))
  for u,y in zip(sol.t,sol.y.T):
   if record or u==duration:
    t=o+hs*u; flow=rhs(y,A,P,on,policy,capacity,pair)
    Ebal=y[65]+Cq*(y[66]-Tb)+Cr*(y[67]-Tb)-(x0[65]+Cq*(x0[66]-Tb)+Cr*(x0[67]-Tb))-y[68]+y[69]-y[70]-y[71]
    Bbal=y[64]-x0[64]-y[73]+y[74]+y[75]
    rows.append(dict(t_ms=t,source_event=j+1,u=u,origin_ms=o,scale_ms=hs,phase='fill' if on else 'drain',input=A,B=y[64],E_pJ=y[65],Tq_mK=y[66],Tr_mK=y[67],Fe=y[:64][correct].sum(),clean=y[:64][clean].sum(),sum_error=abs(y[:64].sum()-1),min_p=y[:64].min(),energy_balance_pJ=Ebal,noise_balance=Bbal,incident=y[72],captured=y[73],dumped=y[74],leaked=y[75],residual=y[76],heat_in=y[68],heat_out=y[69],heat_control=y[70],heat_reset=y[71],B_dot=flow[64],E_dot=flow[65]))
  x=sol.y[:,-1]
 df=pd.DataFrame(rows); last=df.iloc[-1]
 return dict(policy=policy,delay_ms=delay,capacity_factor=capacity,pair_rate=pair,Fe=last.Fe,B_final=last.B,E_final=last.E_pJ,Tq_final=last.Tq_mK,Tq_peak=df.Tq_mK.max(),Tr_peak=df.Tr_mK.max(),B_peak=df.B.max(),E_peak=df.E_pJ.max(),captured=last.captured,dumped=last.dumped,leaked=last.leaked,residual=last.residual,incident=last.incident,heat_control_pJ=last.heat_control,heat_out_pJ=last.heat_out,energy_balance_max=abs(df.energy_balance_pJ).max(),noise_balance_max=abs(df.noise_balance).max(),trace_error_max=df.sum_error.max(),min_p=df.min_p.min()),df,pd.DataFrame(event)
results=[]; curves=[]; events=[]; checks=[]
for pol in ['none','reset_only','event','hybrid','guard','continuous']:
 a,d,e=simulate(pol,record=True);results.append(a);curves.append(d.assign(policy=pol));events.append(e.assign(policy=pol)); b,_,_=simulate(pol,native=False,record=True);checks.append(dict(policy=pol,Fe_diff=abs(a['Fe']-b['Fe']),Tq_diff=abs(a['Tq_final']-b['Tq_final']),B_diff=abs(a['B_final']-b['B_final'])))
for delay in [.05,.2,.5,1.]:
 for pol in ['event','hybrid','guard']:
  a,_,_=simulate(pol,delay,record=True);results.append(a)
for capacity in [.25,.5,2.,4.]:
 for pol in ['event','hybrid','guard','continuous']:
  a,_,_=simulate(pol,capacity=capacity,record=True);results.append(a)
for pol in ['event','hybrid','guard','continuous','reset_only']:
 a,_,_=simulate(pol,pair=.005,record=True);results.append(a)
pd.DataFrame(results).to_csv(out/'results.csv',index=False); pd.concat(curves).to_csv(out/'history.csv',index=False); pd.concat(events).to_csv(out/'source_events.csv',index=False);pd.DataFrame(checks).to_csv(out/'coordinate_checks.csv',index=False)
print(pd.DataFrame(results).to_string(index=False));print(checks)
