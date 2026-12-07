"""Dense validation of moving-chart transport. Not a sparse performance benchmark."""
import numpy as np, pandas as pd, math
from pathlib import Path
from run import select
D=Path(__file__).parent

def rotate(x,theta):
    y=x.copy(); a=x[::2].copy(); b=x[1::2].copy(); c=np.cos(theta); s=np.sin(theta)
    y[::2]=c*a-s*b; y[1::2]=s*a+c*b; return y

def solve(n,speed,lam,seed):
    rng=np.random.default_rng(seed); steps=80; dt=.01; tol=.01; L=1+2*abs(lam)*dt
    delta=tol/math.fsum(L**j for j in range(steps))
    x=np.zeros(n,complex); x[0]=1; z=x.copy(); wrong=x.copy(); old={0}; theta=np.zeros(n//2); E=0; switches=0
    for k in range(steps):
        # physical map: fixed rotation with random phase; shared for exact and projected paths
        pulse=rng.uniform(-.3,.3,n//2); phase=np.exp(-1j*rng.normal(0,.08,n))
        def F(v):
            u=rotate(v,pulse); u=np.roll(rotate(np.roll(u,1),.025*np.sin(.3*k+np.arange(n//2))),-1); return u*phase*np.exp(-1j*lam*dt*abs(u)**2)
        # chart schedule depends on approximate state, so same selected frame used for both paths
        newtheta=np.remainder(speed*(k+1)*dt + .3*np.abs(z[::2])**2 + np.arange(n//2)*.17,2*np.pi)
        x=F(x); candidate=rotate(F(rotate(z,theta)),-newtheta)
        # incorrect treatment: omit chart transport entirely and assume fixed frame
        wrong=F(wrong)
        v={i:t for i,t in enumerate(candidate)}; new=select(v,old,delta,2,'onl'); cut=np.array([i not in new for i in range(n)]); loss=np.linalg.norm(candidate[cut]); candidate[cut]=0
        E=L*E+loss; switches+=len(old^new); z=candidate; old=new; theta=newtheta
    err=np.linalg.norm(x-rotate(z,theta)); errwrong=np.linalg.norm(x-rotate(wrong,theta))
    return dict(n=n,rate=speed,nonlinear=lam,seed=seed,error=err,bound=E,omitted_transport_error=errwrong,switches=switches,passed=err<=E+1e-10 and E<=tol+1e-10)
if __name__=='__main__':
    rows=[solve(n,r,l,23) for n in [2,4,16,64] for r in [1.,1e3,1e12] for l in [0.,.5]]
    d=pd.DataFrame(rows); d.to_csv(D/'moving.csv',index=False); print(d.groupby('rate')[['error','bound','omitted_transport_error']].max()); print(d.passed.sum(),len(d))
