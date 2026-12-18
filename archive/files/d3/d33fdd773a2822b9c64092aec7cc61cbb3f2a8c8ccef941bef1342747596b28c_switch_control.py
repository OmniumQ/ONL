from r05_core import *
from onl_sort import Source,Model
from onl_as import select
from pathlib import Path
out=Path(__file__).parent
# Rate environment as in R05, present value only; no future knowledge in prediction.
def exposure(t,b,env):
 if env=='equal':return 1.
 if env=='alternating':return .25 if b==int(t//5)%2 else 2.5
 if env=='fixed_asym':return [.3,2.5][b]
 raise ValueError(env)
# OFF residual leakage, ON transition excess rate. Synthetic rates /ms.
# During gate midpoint, recovery/transfer is a CPTP map. Half-interval physical noise on either side.
def sim(env='alternating',mode='all',native=True,pairrate=0.,off=.01,on=.025,move_dt=.2,err=.001,policy='continuous',dt=.05,keep=False):
 p=p0.copy() if native else pfull.copy();y=np.r_[.12,2.,12.,11.,np.zeros(8)];d=np.full(2,.08);active=0;tick=0;N=round(30/dt);gate_ticks=set(round(t/dt) for t in np.arange(2.5,30.1,2.5));gates=0;origin=0.;ids=set(range(64));events=[];counts={'wait':0,'recover':0,'move':0};maxT=12.;maxTr=11.;maxtrace=0.;as_sum=0.;rank_sum=0.;checks=0;fallback=0;certmax=0.;dualerr=0.;mterr=0.;spliterr=0.;last=-1.;D=0.;next_period=.5
 def rate(g,t,b):return g*(exposure(t,b,env)+off*exposure(t,1-b,env))
 def localnoise(p,r,dt):return noise(p,r,pairrate,dt,native)
 def pulse(p,t,gm,name,b,dur,pe,horizon):
  src=rate(gm,t,active);dst=rate(gm,t,b);extra=on if name=='move' else (on/2 if name=='recover' else 0.)
  if name=='wait':return localnoise(p,src,horizon)
  q=localnoise(p,src+extra,dur/2);q=recovery(q,native,pe);q=localnoise(q,dst+extra,dur/2);return localnoise(q,dst,max(0,horizon-dur))
 def advance(p,n,bank,extra=0.):
  nonlocal tick,y,d,maxT,maxTr,maxtrace,gates,D
  for _ in range(n):
   t=(tick+.5)*dt;A,P=inputs(t,'R04');hs=1/(1+y[0]/1.5+y[1]/30) if native else 1.;du=dt/hs
   def rhs(z):return hs*flows(z,A,P,policy)[0]
   mid=y+du/2*rhs(y);m2=y+du/2*rhs(mid);m3=y+du*rhs(m2);y+=du*(rhs(y)+2*rhs(mid)+2*rhs(m2)+rhs(m3))/6
   gm=flows(mid,A,P,policy)[1];p=localnoise(p,rate(gm,t,bank)+extra,dt);d*=np.exp(-10*dt);d[bank]=1.;tick+=1;maxT=max(maxT,y[2]);maxTr=max(maxTr,y[3]);maxtrace=max(maxtrace,abs(p.sum()-1));D+=dt*extra
   # Frame update of ideal logical H/S, only at completed time steps.
   if tick in gate_ticks:
    gates+=1;p=np.bincount(maps0[native][2 if gates%2 else 3],weights=p,minlength=len(p))
  return p
 while tick<N:
  t=tick*dt;A,P=inputs(t+1e-8,'R04');gm=flows(y,A,P,policy)[1];qth=np.exp(-gap/(k*y[3]/1000));hs=1/(1+y[0]/1.5+y[1]/30)
  # Actions cannot cross scheduled logical gate; gate at endpoint allowed.
  avail=min([x-tick for x in gate_ticks if x>tick]+[N-tick]);nwait=min(2,avail);na=2;nm=round(move_dt/dt);assert nm%2==0
  acts=[('wait',active,nwait,0.,0.)]
  if avail>=na and mode in ['all','stay','fixed_stay']:
   acts.append(('recover',active,na,1-(1-err)*(1-qth),.02))
  if avail>=nm and mode in ['all','move','fixed_move']:
   b=1-active;pe=1-(1-err)*(1-.01*d[b])*(1-qth);acts.append(('move',b,nm,pe,.03))
  if mode.startswith('fixed'):
   idx=1 if t>=next_period-1e-8 and len(acts)>1 else 0
   if idx:next_period+=.5
  else:
   pp=p;bound=0.;r=4
   if native:
    ids=select(dict(enumerate(np.sqrt(np.maximum(p,0)))),ids,np.sqrt(1e-6),.25,'cost');ap=p.copy();ap[list(set(range(64))-ids)]=0
    U,s,Vh=np.linalg.svd(ap.reshape(4,16),full_matrices=False);r=next(r for r in range(1,5) if 8*np.linalg.norm(s[r:])<=1e-6);pp=((U[:,:r]*s[:r])@Vh[:r]).ravel();bound=float(np.abs(p-ap).sum()+8*np.linalg.norm(s[r:]));as_sum+=len(ids);rank_sum+=r
   horizon=max(.4,nm*dt)
   def score(v,act):
    name,b,n,pe,cost=act;return 1-fidelity(pulse(v,t,gm,name,b,n*dt,pe,horizon),native)+.003*cost
   vals=[score(pp,a) for a in acts];order=np.argsort(vals,kind='stable');cert=len(order)==1 or vals[order[1]]-vals[order[0]]>2*bound
   if not cert:vals=[score(p,a) for a in acts];fallback+=1
   certmax=max(certmax,bound);checks+=1
   if native:
    rr=[Source(p=(float(v),0.,0.),q=(float(a[4]),0.,0.),v=(a[1],j),state=j%6) for j,(v,a) in enumerate(zip(vals,acts))];m=Model(rr,0.);order=m.sort();assert order==m.eager();idx=order[0]
   else:idx=min(range(len(vals)),key=lambda j:(vals[j],acts[j][4],j))
  name,bank,n,pe,cost=acts[idx];counts[name]+=1;old=fidelity(p,native);f,_,valve=flows(y,A,P,policy);cb,db=f[8],f[9];aa=(cb+db)/2;bb=(cb-db)/2;spliterr=max(spliterr,abs(aa+bb-cb),abs(aa-bb-db));mterr=max(mterr,abs((old+y[0]/1.5-y[1]/30)+y[1]/30-y[0]/1.5-old))
  if name=='wait':p=advance(p,n,active)
  else:
   extra=on if name=='move' else on/2;p=advance(p,n//2,active,extra);occ=float(p[((small if native else lab)&15)!=0].sum());p=recovery(p,native,pe);cost+=epj*occ;y[3]+=cost/12;y[7]+=cost
   if name=='move':d[active]=1.;active=bank
   p=advance(p,n//2,active,extra);origin=tick*dt
  if keep:events.append(dict(t_start=t,t_end=tick*dt,source_event=counts['recover']+counts['move'],origin_ms=origin,scale_ms=hs,bank=active,action=name,pre_Fe=old,Fe=fidelity(p,native),B=y[0],E=y[1],Tq=y[2],Tr=y[3],valve=valve,pe=pe,cost_pJ=cost))
 p64=p if native else np.bincount(lab,weights=p,minlength=64);energy=y[1]+4*(y[2]-10)+12*(y[3]-10)-22-y[4]+y[5]-y[6]-y[7]
 return dict(env=env,mode=mode,native=native,pair=pairrate,off=off,on=on,move_ms=move_dt,err=err,policy=policy,dt=dt,Fe=fidelity(p,native),**counts,gates=gates,Tq_peak=maxT,Tr_peak=maxTr,control_pJ=y[6]+y[7],energy_balance=energy,trace_error=maxtrace,AS_mean=as_sum/max(checks,1),rank_mean=rank_sum/max(checks,1),fallback=fallback,decision_bound=certmax,OMNL_error=spliterr,MT_error=mterr,excess_exposure=D),p64,events
if __name__=='__main__':
 rows=[];matches=[];hist=[]
 for env in ['equal','alternating','fixed_asym']:
  for pair in [0.,.005]:
   for mode in ['fixed_stay','fixed_move','stay','move','all']:
    a,p,e=sim(env,mode,pairrate=pair,keep=True);rows.append(a)
    if mode=='all':
     b,q,f=sim(env,mode,native=False,pairrate=pair,keep=True);matches.append(dict(env=env,pair=pair,Fe_diff=abs(a['Fe']-b['Fe']),L1=np.abs(p-q).sum(),same_events=e and len(e)==len(f) and all(x['action']==y['action'] and x['bank']==y['bank'] and x['t_end']==y['t_end'] for x,y in zip(e,f))));hist.extend(dict(env=env,pair=pair,**x) for x in e)
 for off in [0,.01,.05,.2]:
  for on in [0,.025,.1,.3]:rows.append(sim(off=off,on=on)[0])
 for m in [.1,.2,.4,.8]:rows.append(sim(move_dt=m)[0])
 for policy in ['none','event','guard','continuous']:rows.append(sim(policy=policy)[0])
 for step in [.05,.025]:rows.append(sim(dt=step)[0])
 df=pd.DataFrame(rows);df.to_csv(out/'switch_results.csv',index=False);pd.DataFrame(matches).to_csv(out/'matched.csv',index=False);pd.DataFrame(hist).to_csv(out/'source_events.csv',index=False)
 print(df.iloc[:30][['env','mode','pair','Fe','recover','move','Tq_peak','control_pJ']].to_string(index=False));print(df.iloc[30:][['off','on','move_ms','policy','dt','Fe','recover','move','control_pJ']].to_string(index=False));print(pd.DataFrame(matches));print('balance',df.energy_balance.abs().max(),'trace',df.trace_error.max())
