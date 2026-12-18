from run import *
from scipy.special import roots_legendre
import glob
r=pd.concat([pd.read_csv(f) for f in sorted(glob.glob('results_*.csv'))]);e=pd.concat([pd.read_csv(f) for f in sorted(glob.glob('events_*.csv'))]);c=pd.concat([pd.read_csv(f) for f in sorted(glob.glob('matched_*.csv'))]);r.to_csv(D/'results.csv',index=False);e.to_csv(D/'events.csv',index=False);c.to_csv(D/'matched.csv',index=False)
# fixed selection determined on original seeds, new seeds are untouched by selection
best=r[r.strategy!='adaptive'].groupby(['profile','strategy']).Fe.mean().groupby(level=0).idxmax();rows=[]
for pr in best.index:
 for seed in [100,101,102,103]:
  for st in [best[pr][1],'adaptive']:
   rows.append(sim(pr,seed,st)[0])
pd.DataFrame(rows).to_csv(D/'heldout.csv',index=False)
rows=[]
for pr in ['mixed','alternating','uniform']:
 for err in [0,.0008,.004,.02]:
  for st in ['ONL','OONL-Q','adaptive']:rows.append(sim(pr,0,st,swerr=err)[0])
for pol in ['none','event','guard','continuous']:
 rows.append(sim('mixed',0,'adaptive',policy=pol)[0])
for dt in [.5,.25]:
 rows.append(sim('mixed',0,'adaptive',dt=dt)[0])
pd.DataFrame(rows).to_csv(D/'sensitivity.csv',index=False)
# No cutoff; replay nominal action sequence for hidden common rate. Quadrature error not rigorous bound.
rows=[]
for st in ['ONL','OONL-Q','adaptive']:
 _,_,ev=sim('mixed',0,st)
 for n in [8,16,32]:
  z,w=roots_legendre(n)
  for v,weight in zip((z+1)/2,w/2):
   rr,_,_=sim('mixed',0,st,latent=float(np.tan(np.pi*v/2)**2),replay=ev);rows.append(dict(n=n,weight=weight,**rr))
pd.DataFrame(rows).to_csv(D/'memory.csv',index=False)
print('holdout',pd.read_csv(D/'heldout.csv').groupby(['profile','strategy']).Fe.mean());print('sens',pd.read_csv(D/'sensitivity.csv').to_string(index=False));m=pd.read_csv(D/'memory.csv');m['wf']=m.weight*m.Fe;print('memory',m.groupby(['strategy','n']).wf.sum())
