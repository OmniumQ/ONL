from switch_control import *
from scipy.special import roots_legendre
rows=[]
for kind in ['none','OONL']:
 a,p,e=sim(kind=kind,pairrate=.003,keep=True)
 for n in [8,16]:
  nodes,ww=roots_legendre(n)
  for v,w in zip((nodes+1)/2,ww/2):
   rate=min(np.tan(np.pi*v/2)**2,100.);b,q,f=sim(kind=kind,pairrate=.003,latent=rate,replay=e);rows.append(dict(nodes=n,weight=w,**b))
  print(kind,n,sum(x['weight']*x['Fe'] for x in rows if x['nodes']==n and x['kind']==kind),flush=True)
pd.DataFrame(rows).to_csv(out/'memory.csv',index=False)
