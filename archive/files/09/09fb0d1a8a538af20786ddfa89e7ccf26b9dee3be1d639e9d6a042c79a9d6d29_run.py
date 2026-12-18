from switch_control import *
rows=[];matches=[];history=[]
def run(**kw):
 a,p,e=sim(**kw);rows.append(a);return a,p,e
for env in ['equal','alternating','fixed_asym']:
 for kind in ['none','ONL','OMNL','OONL']:
  a,p,e=run(kind=kind,env=env,pairrate=.003,keep=True);b,q,f=sim(kind=kind,env=env,pairrate=.003,native=False,keep=True);matches.append(dict(kind=kind,env=env,Fe_diff=abs(a['Fe']-b['Fe']),L1=np.abs(p-q).sum(),same_events=len(e)==len(f) and all(x['action']==y['action'] and x['bank']==y['bank'] and x['t_end']==y['t_end'] for x,y in zip(e,f))));history.extend(dict(kind=kind,env=env,**x) for x in e);print(kind,env,a['Fe'],a['control_pJ'],flush=True)
for r in [0.,.3,.6,.9,1.]:
 for kind in ['ONL','OMNL','OONL']:run(kind=kind,corr=r,pairrate=.003)
for policy in ['none','event','guard','continuous']:run(policy=policy,pairrate=.003)
for pair in [0.,.001,.01,.03]:run(pairrate=pair)
for mode in ['stay','move','all']:run(mode=mode,pairrate=.003)
for dt in [.05,.025]:run(dt=dt,pairrate=.003)
for budget in [0.,.25,1.,4.,12.]:run(budget=budget,pairrate=.003)
for move_dt in [.1,.2,.4,.8]:run(move_dt=move_dt,pairrate=.003)
for reset in [.1,1.,10.,100.]:run(reset=reset,pairrate=.003)
pd.DataFrame(rows).to_csv(out/'results.csv',index=False);pd.DataFrame(matches).to_csv(out/'matched.csv',index=False);pd.DataFrame(history).to_csv(out/'source_events.csv',index=False)
print('done',len(rows),flush=True)
