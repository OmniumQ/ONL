from run import *
# split the integration at exact cap and integrate the tail as a discrete atom.
rows=[];vmax=2/np.pi*np.arctan(10)
for order in [24,48]:
 x,w=roots_legendre(order);v=(x+1)*vmax/2;w=w*vmax/2;rr=np.r_[np.tan(np.pi*v/2)**2,100.];ww=np.r_[w,1-vmax]
 for md in ['none','adaptive','stationary']:
  f=0
  for r,wgt in zip(rr,ww):f+=wgt*sim(mode=md,latent=r)[0]['Fe']
  rows.append(dict(quadrature=order,mode=md,Fe=f,tail_mass=1-vmax));print(rows[-1],flush=True)
pd.DataFrame(rows).to_csv(out/'memory_convergence.csv',index=False)
