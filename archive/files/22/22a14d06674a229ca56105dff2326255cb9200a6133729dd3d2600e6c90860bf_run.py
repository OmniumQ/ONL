import numpy as np, pandas as pd
from scipy.linalg import expm
from pathlib import Path
import sys
D=Path(__file__).resolve().parent
# Eickbusch et al. arXiv:2611.21578v1 S3,S4, units us, fractions.
T={(0,1):4910,(1,2):2600,(2,3):1470,(0,2):135360,(1,3):34640,(2,1):36.57,(3,2):21.81}
components=[('reset',52,.00125,.00063,.00257),('1Q',104,.00086,.00067,.00058),('DQLR',49,.00211,.00172,.00122),('XEB',180,.00454,.00380,.00230),('readout',101,.00938,.00757,.00524),('idle_DD',55,.01115,.00816,.00874)]
pd.DataFrame(components,columns=['component','N','mean','median','std']).to_csv(D/'published_component_rates.csv',index=False)
pd.DataFrame([(i,j,t) for (i,j),t in T.items()],columns=['from','to','time_us']).to_csv(D/'published_transition_times.csv',index=False)
# Assumptions: T10=100 us; idle window .6us; cycle 1.1us (2025 experiment); no CZ leakage transport.
def kernel(window=.6,t10=100):
 G=np.zeros((4,4))
 for (i,j),t in {**T,(1,0):t10}.items():G[j,i]+=1/t;G[i,i]-=1/t
 def reset(eta2,eta3):
  R=np.eye(4)
  for j,e in [(2,eta2),(3,eta3)]:R[j,j]-=e;R[1,j]+=e
  return R
 return G,expm(G*window),reset(.98,.06),reset(0,.984)
# conditional leakage action: imperfect flag, never observe a true latent state directly; ensemble integrates P(flag|state).
# hypothetical extra state3 reset 98.4%, not measured for state3; readout flag FPR independently varied.
def sim(policy,period=10,sens=.9,fpr=.00938,window=.6,t10=100,n=1000,native=False,eta=.984):
 G,U,R,_=kernel(window,t10); X=np.eye(4);X[3,3]=1-eta;X[1,3]=eta
 # warm start: stationary distribution for baseline (not vacuum)
 A=R@U; p=np.linalg.matrix_power(A,20000)@np.array([1.,0,0,0]); start=p.copy()
 exposure=actions=proxy=0.; history=[]; discrepancy=0.
 for i in range(n):
  if native:
   # source reference and scale per event. State-dependent scale carries history, exact physical time mapping.
   scale=1.1/(1+1000*(p[2]+p[3]));du=window/scale; V=expm(G*scale*du);q=R@V@p
  else:q=A@p
  exposure+=q[3]
  flag=np.array([fpr,fpr,fpr,sens]);
  if policy=='baseline':flag*=0
  elif policy=='periodic':flag[:]=float((i+1)%period==0)
  elif policy=='always':flag[:]=1
  elif policy=='group_flag':flag[2]=sens
  elif policy=='selective_flag':pass
  else:raise ValueError(policy)
  actions+=flag@q;proxy+=.00211*(flag@q)
  p=q*(1-flag)+X@(q*flag)
  if (i+1)%100==0:history.append(dict(policy=policy,period=period,step=i+1,p0=p[0],p1=p[1],p2=p[2],p3=p[3],source='Omega0',origin_cycle=i,scale_us=scale if native else 1,exposure=exposure,actions=actions))
 return dict(policy=policy,period=period,sensitivity=sens,fpr=fpr,window_us=window,T10_us=t10,eta3_extra=eta,initial_p3=start[3],end_p3=p[3],mean_p3_exposure=exposure/n,extra_reset_per_cycle=actions/n,extra_fault_proxy=proxy/n,trace_error=abs(p.sum()-1)),p,history
rows=[];checks=[];events=[]
for pol,per in [('baseline',1),('periodic',2),('periodic',5),('periodic',10),('periodic',20),('always',1),('group_flag',1),('selective_flag',1)]:
 r,p,h=sim(pol,per);s,q,g=sim(pol,per,native=True);rows.append(r);events+=g;checks.append(dict(policy=pol,period=per,L1=float(abs(p-q).sum()),exposure_diff=abs(r['mean_p3_exposure']-s['mean_p3_exposure']),actions_diff=abs(r['extra_reset_per_cycle']-s['extra_reset_per_cycle'])))
pd.DataFrame(rows).to_csv(D/'leakage_policies.csv',index=False);pd.DataFrame(checks).to_csv(D/'matched.csv',index=False);pd.DataFrame(events).to_csv(D/'source_events.csv',index=False)
sweep=[]
for w in [.3,.6,1.1]:
 for t in [50,100,200]:
  for f in [.0001,.001,.00938,.03]:
   for s in [.5,.9,.99]:
    for e in [.5,.9,.984]:sweep.append(sim('selective_flag',sens=s,fpr=f,window=w,t10=t,n=500,eta=e)[0])
pd.DataFrame(sweep).to_csv(D/'sensitivity.csv',index=False)
# Error opportunity count for physical SWAP decomposition (not logical gate fidelity).
calc=[]
for name,p1,px,pi in [('mean',.00086,.00454,.01115),('median',.00067,.00380,.00816)]:
 pcz=px-2*p1
 for operation,n1,n2 in [('H',1,0),('CZ',0,1),('CNOT',2,1),('SWAP',6,3)]:
  cost=1-(1-p1)**n1*(1-pcz)**n2
  calc.append(dict(calibration=name,operation=operation,p1=p1,pCZ_approx=pcz,independent_fault_opportunity=cost,idle_equiv_cycles=np.log1p(-cost)/np.log1p(-pi)))
pd.DataFrame(calc).to_csv(D/'gate_cost.csv',index=False)
# independent binary logical-flip reference, not process fidelity. benchmark cycle rates not assumed portable.
bench=[]
for label,e in [('Willow_2025_d7',.00143),('Willow_2026_RL_d7',.000772),('Helios_2026_preprint',.000046)]:
 for n in [1,10,100,1000,10000]:bench.append(dict(benchmark=label,p_cycle=e,cycles=n,odd_flip_probability=-np.expm1(n*np.log1p(-2*e))/2,no_fault_probability=np.exp(n*np.log1p(-e))))
pd.DataFrame(bench).to_csv(D/'logical_reference.csv',index=False)
print(pd.DataFrame(rows)[['policy','period','initial_p3','end_p3','mean_p3_exposure','extra_reset_per_cycle','extra_fault_proxy']].to_string(index=False));print(pd.DataFrame(checks));print(pd.DataFrame(calc).to_string(index=False));print(pd.DataFrame(bench).query('cycles==1000').to_string(index=False))
