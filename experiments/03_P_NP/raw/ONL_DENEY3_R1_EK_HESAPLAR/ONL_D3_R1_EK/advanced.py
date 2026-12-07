import numpy as np, csv, json, math
from pathlib import Path
from scipy.integrate import solve_ivp
from sympy import nextprime
D=Path(__file__).parent;rng=np.random.default_rng(7612026)
formulas=json.loads((D/'formulas.json').read_text())
def save(n,rows):
 with (D/n).open('w',newline='') as f:
  w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
def energy(X,F):
 return sum(np.all(np.column_stack([X[:,abs(l)-1]==(l<0) for l in c]),axis=1) for c in F)
rows=[];qrows=[];crtrows=[]
for ix,rec in enumerate(formulas):
 n,F=rec['n'],rec['F'];N=2**n;X=(np.arange(N)[:,None]>>np.arange(n))&1;E=energy(X,F);mask=E==0;M=int(mask.sum())
 # Standard amplitude amplification via direct complex-state iteration; marked phase flip = rotation by pi, and diffusion. No quantum hardware.
 th=math.asin(math.sqrt(M/N));k=round(math.pi/(4*th)-.5) if M else 8;k=max(0,k);psi=np.ones(N,complex)/np.sqrt(N)
 for _ in range(k):psi[mask]*=-1;psi=2*psi.mean()-psi
 observed=float(np.sum(abs(psi[mask])**2));expected=math.sin((2*k+1)*th)**2
 qrows.append(dict(case=ix,n=n,m=len(F),solutions=M,iterations=k,success=observed,theory=expected,error=abs(observed-expected),norm_error=abs(np.linalg.norm(psi)-1)))
 if n>10:continue
 # continuous classical SAT dynamics from Ercsey-Ravasz/Toroczkai; prime weights as explicit test choice, not prior ONL law
 m=len(F);idx=np.array([[abs(l)-1 for l in c] for c in F]);sgn=np.array([[1 if l>0 else -1 for l in c] for c in F]);pr=[];p=1
 for j in range(m):p=int(nextprime(p));pr.append(p)
 for rep in range(2):
  start=rng.uniform(-.8,.8,n)
  for method in ['unit','prime']:
   init=np.ones(m) if method=='unit' else np.log(pr)/np.mean(np.log(pr))
   def rhs(t,z):
    s=z[:n];a=np.exp(np.clip(z[n:],-100,100));t=(1-sgn*s[idx])/2;K=t.prod(axis=1);ds=np.zeros(n)
    for j in range(3):
     ki=np.prod(t[:,[k for k in range(3) if k!=j]],axis=1)/2
     np.add.at(ds,idx[:,j],2*a*sgn[:,j]*K*ki)
    return np.r_[ds,K]
   # sample trajectories to find first rounded assignment; validate original formula exactly
   tt=np.linspace(0,12,241);sol=solve_ivp(rhs,[0,12],np.r_[start,np.log(init)],t_eval=tt,rtol=1e-7,atol=1e-9,method='DOP853');es=energy((sol.y[:n].T>=0).astype(int),F);hits=np.flatnonzero(es==0)
   rows.append(dict(case=ix,n=n,m=m,solutions=M,rep=rep,method=method,found=bool(len(hits)),first_hit=float(sol.t[hits[0]]) if len(hits) else '',min_violations=int(es.min()),integrator_success=sol.success,log_weight_max=float(sol.y[n:].max())))
save('nonlinear_sat.csv',rows);save('quantum_amplification.csv',qrows)
print('NONLINEAR',len(rows),[(k,sum(r['found'] for r in rows if r['method']==k),sum(r['solutions']>0 for r in rows if r['method']==k),sum(r['found'] and r['solutions']==0 for r in rows if r['method']==k)) for k in ['unit','prime']]);print('INTEGRATOR',sum(r['integrator_success'] for r in rows));print('Q',len(qrows),max(r['error'] for r in qrows),max(r['norm_error'] for r in qrows))
