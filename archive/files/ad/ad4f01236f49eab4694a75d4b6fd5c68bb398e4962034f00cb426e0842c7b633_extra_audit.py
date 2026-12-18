from run import *
rows=[]
for pr in ['mixed','uniform']:
 for seed in range(4):
  for st in ['ONL','OONL-Q','adaptive']:rows.append(sim(pr,seed,st,dt=.25)[0])
pd.DataFrame(rows).to_csv(D/'fine_step.csv',index=False)
rows=[]
for pr in ['uniform','grouped','focused','alternating','mixed','uncorrelated']:
 for seed in range(4):
  for st in ['ONL','OONL-Q']:rows.append(sim(pr,seed,st,initial_mode=st)[0])
pd.DataFrame(rows).to_csv(D/'warm_start.csv',index=False)
print('fine',pd.read_csv(D/'fine_step.csv').groupby(['profile','strategy']).Fe.mean());print('warm',pd.read_csv(D/'warm_start.csv').groupby('strategy').Fe.mean())
