import numpy as np, scipy.special as sp, csv, math, mpmath as mp
from pathlib import Path
P=Path(__file__).resolve().parent
rng=np.random.default_rng(20261206)
def save(name,rows):
 with (P/name).open('w',newline='') as f:
  w=csv.DictWriter(f,fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
D=[2,3,4,5,8,16,32,64,128,256,512]
rows=[]; spectra=[]; radial=[]; checks=[]
for d in D:
 n=20000
 # Independent uniform sphere vectors: normalized isotropic Gaussian. Rotational symmetry lets fix first axis for angle.
 u=rng.normal(size=(n,d)); u/=np.linalg.norm(u,axis=1)[:,None]
 c=u[:,0]; m=min(2,d); proj=np.sum(u[:,:m]**2,axis=1)
 exp=m/d; var=2*m*(d-m)/(d*d*(d+2)); se=math.sqrt(var/n)
 e2=1/d; se2=math.sqrt((3/(d*(d+2))-e2**2)/n)
 rows.append(dict(d=d,samples=n,mean_cos=float(c.mean()),mean_cos2=float(np.mean(c*c)),exact_cos2=e2,mean_2D_projection=float(proj.mean()),exact_2D_projection=exp,prob_angle_80_100=sp.betainc(.5,(d-1)/2,math.sin(math.pi/18)**2),mc_prob=float(np.mean(abs(c)<=math.sin(math.pi/18))),projection_z=(float(proj.mean())-exp)/se if se else 0))
 checks.append(dict(test='sphere projection mean 5SE',d=d,error=abs(float(proj.mean())-exp),tolerance=5*se+1e-12,passed=abs(float(proj.mean())-exp)<=5*se+1e-12))
 checks.append(dict(test='cos squared mean 5SE',d=d,error=abs(float(np.mean(c*c))-e2),tolerance=5*se2+1e-12,passed=abs(float(np.mean(c*c))-e2)<=5*se2+1e-12))
 for l in range(11):
  comb=lambda n,k: math.comb(n,k) if n>=k>=0 else 0
  mult=comb(l+d-1,d-1)-comb(l+d-3,d-1)
  spectra.append(dict(d=d,l=l,eigenvalue=l*(l+d-2),multiplicity=mult,parity=(-1)**l,rescaled=l*(l+d-2)/d))
 for eps in [1e-1,1e-3,1e-6,1e-12]:
  # squared singular radial harmonic profile integrated with r^(d-1) dr; angular factor omitted
  if d==2: val=.25-eps**2*(.5*math.log(eps)**2-.5*math.log(eps)+.25)
  elif d==4: val=-math.log(eps)
  else: val=-mp.expm1((4-d)*mp.log(eps))/(4-d)
  radial.append(dict(d=d,epsilon=eps,integral=val,radial_inverse_square_coefficient=(d-1)*(d-3)/4,point_extension_allowed=d<=3))
save('geometry.csv',rows);save('spectrum.csv',spectra);save('radial.csv',radial)
# Infinite dimensional l2 normalized geometric coordinates; tail certificate
infinite=[]
for r in [.5,.8,.95,.99]:
 for tol in [1e-6,1e-9,1e-12]:
  N=math.ceil(math.log(tol)/math.log(r)); infinite.append(dict(r=r,tol=tol,N=N,tail=r**N,previous_tail=r**(N-1)))
  checks.append(dict(test='minimum l2 tail cutoff',d=N,error=r**N,tolerance=tol,passed=r**N<=tol<r**(N-1)))
save('infinite.csv',infinite)
# Finite directional mode approximation (not full angular field). Rank-one time dependent Hermitian source,
# diagonal drift, cubic nonlinearity, common Brownian scalar with nonuniform diagonal phase.
# Same noise path across resolutions; reference 1024 steps, 32 paths. Norm preservation exact by subflows.
dyn=[]
for d in [2,3,4,5,16,64]:
 x=np.linspace(0,1,d); z0=np.exp(1j*2*x)*(.8**np.arange(d)); z0/=np.linalg.norm(z0)
 inc=rng.normal(scale=1/32,size=(32,1024))
 def evolve(n,lam,sigma):
  z=np.tile(z0,(32,1)); dt=1/n; dw=inc.reshape(32,n,1024//n).sum(2); maxnorm=0
  for j in range(n):
   t=(j+.5)*dt; v=np.exp(1j*x*(1+t))/np.sqrt(d); a=0.5+0.3*np.sin(2*t)
   fac=np.expm1(-1j*a*dt/2)
   def kick(z):return z+fac*(z@v.conj())[:,None]*v[None,:]
   z=kick(z); z*=np.exp(-1j*((x+lam*abs(z)**2)*dt+sigma*x*dw[:,j,None])); z=kick(z)
   maxnorm=max(maxnorm,float(np.max(abs(np.sum(abs(z)**2,axis=1)-1))))
  return z,maxnorm
 for lam,sigma in [(0,0),(.7,0),(.7,.4)]:
  ref,_=evolve(1024,lam,sigma)
  for n in [32,64,128,256]:
   z,norm=evolve(n,lam,sigma); rms=float(np.sqrt(np.mean(np.sum(abs(z-ref)**2,axis=1))))
   dyn.append(dict(d=d,nonlinearity=lam,noise=sigma,steps=n,paths=32,rms_vs_1024=rms,max_norm_error=norm))
   checks.append(dict(test='unit norm split flow',d=d,error=norm,tolerance=1e-12,passed=norm<1e-12))
save('dynamics.csv',dyn);save('checks.csv',checks)
print('checks',sum(x['passed'] for x in checks),len(checks)); print('rows',len(rows),len(spectra),len(radial),len(infinite),len(dyn));
for x in rows: print(x['d'],x['mean_2D_projection'],x['prob_angle_80_100'],x['mc_prob'],x['projection_z'])
for x in dyn:
 if x['steps']==256 and x['nonlinearity']==.7:print(x)
