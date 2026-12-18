from run import solve
import csv,json,numpy as np
from pathlib import Path
P=Path(__file__).parent;rows=[]
for k in [1,10,100,1000]:
 for eps in [1e-5,3e-5,1e-4,3e-4,1e-3,5e-3]:
  N=max(40,int(.2*k*2));x,a,h=solve(0,k,eps,N,.01,True);y,b,_=solve(0,k,eps,N,0)
  r=dict(k=k,eps=eps,**a,uncut_difference=float(np.linalg.norm(x-y)),reactivation_observed=any(set(v['active'])-set(u['active']) for u,v in zip(h,h[1:])))
  rows.append(r);print(k,eps,r['mean_modes'],r['rank1_steps'],r['mode_switches'],r['uncut_difference'],r['reactivation_observed'])
with (P/'scan.csv').open('w') as f:w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
