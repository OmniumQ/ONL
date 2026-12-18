import sympy as s
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
import csv, pathlib
from fractions import Fraction
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
out=pathlib.Path(__file__).parent
r=s.symbols('r'); results=[]; configs={}
def poly(f): return s.Poly(f,r,domain=s.QQ)
def certify(F,E,bands):
    # F(r) radial polynomial; E(r) upper bound for |angular perturbation|
    # derivative envelope E' also bounds angular derivative for chosen examples
    checks=0
    for sign in (-1,1):
        p=poly(F+sign*E)
        if p.count_roots(0,s.oo)!=len(bands): return None
        checks+=1
        for a,b in bands:
            if p.eval(a)*p.eval(b)>=0 or p.count_roots(a,b)!=1: return None
            checks+=2
    signs=[]
    for a,b in bands:
        # signs of F±E agree at each boundary, opposite between endpoints
        sa=s.sign(F.subs(r,a)); sb=s.sign(F.subs(r,b))
        if sa*sb!=-1: return None
        for z in [a,b]:
            if abs(F.subs(r,z))<=E.subs(r,z): return None
            checks+=1
        sign=1 if sa<sb else -1
        p=poly(sign*s.diff(F,r)-s.diff(E,r))
        if p.eval(a)<=0 or p.eval(b)<=0 or p.count_roots(a,b)!=0: return None
        checks+=3; signs.append(sign)
    return checks,signs
for m in range(1,7):
    F=s.expand(-s.prod(r*r-i*i for i in range(1,m+1))/10**(m-1))
    bands=[(s.Rational(i)-s.Rational(1,10),s.Rational(i)+s.Rational(1,10)) for i in range(1,m+1)]
    for kind in [1,2]:
        for e0 in [s.Rational(1,1000),s.Rational(1,100),s.Rational(1,20)]:
            E=e0*(r if kind==1 else r+r*r)
            cert=certify(F,E,bands)
            results.append(dict(m=m,degree=2*m+1,kind=kind,epsilon=str(e0),certified=cert is not None,cycles=m if cert else '',stable=sum(a<0 for a in cert[1]) if cert else '',unstable=sum(a>0 for a in cert[1]) if cert else '',checks=cert[0] if cert else 0))
            if cert: configs[m,kind,e0]=(F,E,bands,cert)
with open(out/'certificates.csv','w') as f:
    w=csv.DictWriter(f,fieldnames=results[0]);w.writeheader();w.writerows(results)
print('certificates',len(results),sum(x['certified'] for x in results),'checks in successful certificates',sum(x['checks'] for x in results))
for x in results: print(x)
# Numerical orbit checks, three cycles for each of two distinct perturbations, using stable direction of integration.
rows=[]; fig,axs=plt.subplots(1,2,figsize=(10,5))
for kind,ax in zip([1,2],axs):
    e0=s.Rational(1,100 if kind==1 else 1000); F,E,bands,cert=configs[3,kind,e0]; f=s.lambdify(r,F,'numpy'); fp=s.lambdify(r,s.diff(F,r),'numpy'); eps=float(e0)
    def g(t,R): return eps*(R*np.cos(t)+(R*R*np.cos(2*t) if kind==2 else 0))
    def gp(t,R): return eps*(np.cos(t)+(2*R*np.cos(2*t) if kind==2 else 0))
    def ode(t,z):
        R=np.exp(z[0]); return [f(R)+g(t,R),R*(fp(R)+gp(t,R))]
    for i,((a,b),sgn) in enumerate(zip(bands,cert[1]),1):
        direction=-sgn; end=direction*2*np.pi
        def solve(z,tol):return solve_ivp(ode,(0,end),[z,0],rtol=tol,atol=tol*.1,dense_output=True,max_step=.1)
        a,b=np.log(float(a)),np.log(float(b))
        z=brentq(lambda z:solve(z,2e-11).y[0,-1]-z,a,b,xtol=1e-13)
        sol=solve(z,2e-12); ts=np.linspace(0,end,2001); rr=np.exp(sol.sol(ts)[0]); mu=np.exp(direction*sol.y[1,-1]); closure=abs(sol.y[0,-1]-z)
        rows.append(dict(kind=kind,cycle=i,section_radius=np.exp(z),r_min=rr.min(),r_max=rr.max(),floquet_multiplier=mu,log_radius_closure=closure))
        ax.plot(rr*np.cos(ts),rr*np.sin(ts),label=f'{i}: '+('stable' if sgn<0 else 'unstable'),linestyle='-' if sgn<0 else '--')
    ax.set_aspect('equal'); ax.set_xlabel('x'); ax.set_ylabel('y'); ax.set_title(f'Perturbation {kind}, degree 7');ax.legend();ax.grid(alpha=.2)
fig.tight_layout();fig.savefig(out/'cycles.png',dpi=160);plt.close(fig)
with open(out/'orbits.csv','w') as f:
    w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
for row in rows:print(row)
