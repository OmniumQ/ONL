import numpy as np, csv, math, json
from pathlib import Path
from scipy.linalg import expm
from scipy.integrate import solve_ivp
from scipy.special import comb
P=Path(__file__).parent
checks=[]
def check(name,err,tol):
    checks.append((name,float(err),float(tol),bool(err<=tol)))
def save(name,head,rows):
    with (P/name).open('w',newline='') as f:
        w=csv.writer(f);w.writerow(head);w.writerows(rows)
# Finite geometric sectors: oscillator radial ground + spherical harmonics.
rows=[]
for d in [2,3,4,5,8,16,32]:
  for l in range(9):
    a=2*l+d;c=1+l*(l+d-2)/(d-1)
    mult=math.comb(l+d-1,d-1)-(math.comb(l+d-3,d-1) if l>=2 else 0)
    for g in [.1,.5,1.]:
      b=g/(l+1);gap=abs(a-c);shift=2*b*b/(np.hypot(gap,2*b)+gap)
      lo=min(a,c)-shift;hi=max(a,c)+shift
      H=np.array([[a,b],[b,c]]); ref=np.linalg.eigvalsh(H)
      err=np.max(abs(ref-[lo,hi]))/max(1,hi)
      check('spectrum',err,2e-14);check('positivity',max(0,-lo),1e-14)
      rows.append([d,l,mult,g,a,c,b,lo,hi,err])
save('spectrum.csv',['d','l','multiplicity','g','a','c','b','lambda_min','lambda_max','relative_scaled_error'],rows)
# Common center, 4 finite geometry representatives + infinite-mode surrogate.
# Each j is an invariant 6-state block. Infinite j count is analytical.
labels=np.array([2,3,4,5,6]); weights=np.array([1.,.8,.6,.4,.2]);weights/=np.linalg.norm(weights)
def blocks(n,t=0,g=.5):
    j=np.arange(n);h=np.zeros((n,6,6));h[:,0,0]=j+1
    for q,d in enumerate(labels,1):
        h[:,q,q]=2*j+d
        b=g*weights[q-1]/(j+1)*(1+.2*np.sin(t+q))
        h[:,0,q]=b;h[:,q,0]=b
    return h
n=64;H=blocks(n); ev,V=np.linalg.eigh(H);Q=np.eye(6)[None,:,:]
check('star_diagonalization',np.max(abs(H@V-V*ev[:,None,:])),3e-12)
check('star_orthogonality',np.max(abs(V.swapaxes(1,2)@V-Q)),3e-14)
check('star_lower_bound',max(0,.4-ev.min()),1e-14)
rows=[]
for j in [0,1,2,4,8,16,32,63]:
    for k in range(6):rows.append([j,k,ev[j,k],abs(V[j,0,k])**2])
save('star_spectrum.csv',['j','branch','eigenvalue','center_weight'],rows)
# Static infinite block dynamics: exact norm of omitted tail r**N.
rows=[]
for r in [.5,.8,.95,.99]:
  for tol in [1e-3,1e-6,1e-9,1e-12]:
    N=math.ceil(math.log(tol)/math.log(r));tail=r**N
    check('tail_bound',max(0,tail-tol),1e-15)
    check('tail_minimal',max(0,tol-r**(N-1)),1e-15)
    rows.append([r,tol,N,tail])
save('infinite_tail.csv',['r','tol','N','tail_norm'],rows)
# Nonlinear and stochastic norm-preserving split evolution; same Brownian paths.
# All sectors evolve simultaneously, nonlinear coefficient saturates, dynamic g.
rng=np.random.default_rng(20261206); paths=32; N=12; fine=512; T=1.; r=.8
z0=np.zeros((N,6),complex);z0[:,0]=np.sqrt(1-r*r)*r**np.arange(N)
# don't renormalize truncated input: preserve omitted mass for error budget.
dW=rng.normal(size=(paths,fine))*np.sqrt(T/fine)
noise=np.linspace(-.4,.4,6); lam=.7
np.savez_compressed(P/'stochastic_inputs.npz',dW=dW,z0=z0,noise=noise)
def evolve(steps,stoch):
    dt=T/steps;z=np.broadcast_to(z0,(paths if stoch else 1,N,6)).copy();norm0=np.sum(abs(z)**2,axis=(1,2));maxerr=0.
    inc=dW.reshape(paths,steps,fine//steps).sum(axis=2) if stoch else np.zeros((1,steps))
    for k in range(steps):
        t=(k+.5)*dt; w,v=np.linalg.eigh(blocks(N,t))
        U=(v*np.exp(-1j*w*dt)[:,None,:])@v.swapaxes(1,2)
        phase=lambda z: np.exp(-.5j*(lam*abs(z)**2/(1+abs(z)**2)*dt+inc[:,k,None,None]*noise[None,None,:]))
        z=z*phase(z);z=np.einsum('nij,pnj->pni',U,z);z=z*phase(z)
        maxerr=max(maxerr,np.max(abs(np.sum(abs(z)**2,axis=(1,2))-norm0)))
    return z,maxerr
# Independent DOP853 solution in deterministic case.
def rhs(t,v):
    z=v.reshape(N,6);return (-1j*(np.einsum('nij,nj->ni',blocks(N,t),z)+lam*abs(z)**2/(1+abs(z)**2)*z)).ravel()
ref=solve_ivp(rhs,(0,T),z0.ravel(),method='DOP853',rtol=2e-12,atol=2e-14).y[:,-1].reshape(1,N,6)
refS,errS=evolve(fine,True);check('stochastic_reference_norm',errS,5e-12)
rows=[]
for stochastic,refx in [(False,ref),(True,refS)]:
  errs=[]
  for steps in [16,32,64,128,256]:
    z,ne=evolve(steps,stochastic);error=np.sqrt(np.mean(np.sum(abs(z-refx)**2,axis=(1,2))))
    check('dynamic_norm',ne,5e-12);errs.append(error);rows.append([stochastic,steps,error,ne,np.mean(np.sum(abs(z[:,:,0])**2,axis=1))])
  check('refinement',max(0,max(np.diff(errs))),1e-13)
save('dynamics.csv',['stochastic','steps','rms_error','norm_error','center_probability_truncated'],rows)
save('checks.csv',['test','error','tolerance','pass'],checks)
summary={'checks':len(checks),'passed':sum(x[3] for x in checks),'star_min':float(ev.min()),'spectrum_rows':189,'dynamic_rows':len(rows),'max_dynamic_norm':max(x[3] for x in rows)}
(P/'summary.json').write_text(json.dumps(summary,indent=2));print(summary)
