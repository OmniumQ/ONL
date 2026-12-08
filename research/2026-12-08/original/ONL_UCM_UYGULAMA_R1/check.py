import csv,json,math,random
from pathlib import Path
from fractions import Fraction as F
from collections import Counter
import numpy as np
from scipy.linalg import expm, eigh, svd
from scipy.special import airy, ndtr
from scipy.integrate import quad
from sympy import primerange, isprime
from onl_ar import Source
P=Path(__file__).parent
R={}
def save(name,rows):
    with (P/(name+'.csv')).open('w') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
# Polynomial reduction using the archived arithmetic without modifying it.
rng=random.Random(20261208); rows=[]
for tau in [-6,-2,-1,0,1,2,6]:
    for j in range(120):
        co=[rng.randint(-9,9) for _ in range(2+j%24)]
        e=Source(0,1,tau); z=Source(0,0,tau)
        for a in co[::-1]: z=z*e+Source(a,0,tau)
        ref=(sum(a*tau**(k//2) for k,a in enumerate(co) if k%2==0),sum(a*tau**(k//2) for k,a in enumerate(co) if k%2))
        assert (z.a,z.b)==ref
        rows.append(dict(tau=tau,degree=len(co)-1,coefficients=str(co),scalar=str(z.a),source=str(z.b)))
save('polynomial',rows);R['polynomial_exact']=len(rows)
# Prime classification over F_p, not a new primality test.
primes=list(map(int,primerange(2,100001))); pset=set(primes); twins=[p for p in primes if p+2 in pset]
rows=[]; checks=0
for tau in [-2,-1,0,1,2,3,5,6]:
    def cls(p):
        if p==2 or tau%p==0:return 'repeated'
        return 'split' if pow(tau%p,(p-1)//2,p)==1 else 'irreducible'
    c=Counter(cls(p) for p in primes)
    for p in primes:
        if p>997:break
        roots=sum(x*x%p==tau%p for x in range(p))
        assert roots=={'repeated':1,'split':2,'irreducible':0}[cls(p)];checks+=1
    tc=Counter(tuple(sorted((cls(p),cls(p+2)))) for p in twins)
    rows.append(dict(tau=tau,**{k:c[k] for k in ['split','irreducible','repeated']},twin_both_split=tc['split','split'],twin_both_irreducible=tc['irreducible','irreducible'],twin_mixed=tc['irreducible','split'],twin_repeated=sum(v for k,v in tc.items() if 'repeated' in k)))
save('primes',rows);R.update(primes=len(primes),twin_pairs=len(twins),prime_condition_pairs=len(primes)*len(rows),direct_root_checks=checks)
# Gaussian prime norm examples canonical a>=b>0; independent rational prime list
rows=[]
for a in range(1,101):
    for b in range(1,a+1):
        n=a*a+b*b
        if n<=10000 and n in pset: rows.append(dict(a=a,b=b,norm=n))
assert len({r['norm'] for r in rows})==len(rows)
assert {r['norm'] for r in rows}=={p for p in primes if p<=10000 and (p==2 or p%4==1)}
save('gaussian',rows);R['gaussian_prime_norms']=len(rows)
# Composite modulus: recover factors only from already supplied nontrivial root of 1.
rows=[]
for p,q in [(7,11),(11,13),(17,19),(101,103)]:
    n=p*q;x=(1+p*((-2*pow(p,-1,q))%q))%n
    assert x*x%n==1 and x not in (1,n-1)
    g1,g2=math.gcd(x-1,n),math.gcd(x+1,n)
    assert {g1,g2}=={p,q}
    rows.append(dict(N=n,root=x,factor1=g1,factor2=g2))
save('composite',rows);R['composite_examples']=len(rows)
# Generalized trigonometric / exponential functions, real algebra companion matrix.
def cs(tau,t):
    if tau==0:return 1.,t
    s=math.sqrt(abs(tau))
    return (math.cosh(s*t),math.sinh(s*t)/s) if tau>0 else (math.cos(s*t),math.sin(s*t)/s)
rows=[]
for tau in [-6,-2,-1,0,1,2,6]:
    E=np.array([[0.,tau],[1.,0.]])
    for t in np.linspace(-1,1,21):
        c,s=cs(tau,t); A=c*np.eye(2)+s*E
        rows.append(dict(tau=tau,t=t,C=c,S=s,exp_error=np.max(abs(A-expm(t*E))),identity_error=abs(c*c-tau*s*s-1)))
save('trigonometry',rows);R['trig']={k:max(float(x[k]) for x in rows) for k in ['exp_error','identity_error']};R['trig']['cases']=len(rows)
# Time dependent condition: Airy system y''=t y. Product of frozen ONL exponentials midpoint.
y0=np.array([1.,0.]); ai,aip,bi,bip=airy(0.); coef=np.linalg.solve([[ai,bi],[aip,bip]],y0); ai,aip,bi,bip=airy(1.); ref=np.array([[ai,bi],[aip,bip]])@coef
rows=[]
for n in [10,20,40,80,160,320]:
    y=y0.copy();h=1/n
    for k in range(n):
        t=(k+.5)*h;c,s=cs(t,h);y=(c*np.eye(2)+s*np.array([[0.,1.],[t,0.]]))@y
    rows.append(dict(steps=n,y=y[0],dy=y[1],error=np.linalg.norm(y-ref)))
save('differential',rows);R['ode_ref']=ref.tolist();R['ode_midpoint']=rows
# Free scalar lattice, equal-time smeared sign observables. C=1/2 V^-1/2.
rows=[]
for n in [8,16,32,64]:
    for m in [.2,.5,1.,2.]:
        V=(m*m+2)*np.eye(n)-np.roll(np.eye(n),1,axis=0)-np.roll(np.eye(n),-1,axis=0)
        w,U=eigh(V);C=(U*(.5/np.sqrt(w)))@U.T
        cf=np.fft.ifft(.5/np.sqrt(m*m+4*np.sin(np.pi*np.arange(n)/n)**2)).real
        for r in [1,2,4]:
            cor=C[0,r]/C[0,0]; s=2/math.pi*math.asin(cor)
            prob=quad(lambda x:math.exp(-x*x/2)/math.sqrt(2*math.pi)*ndtr(cor*x/math.sqrt(1-cor*cor)),0,np.inf,epsabs=1e-12)[0]
            rows.append(dict(n=n,m=m,separation=r,variance=C[0,0],field_correlation=C[0,r],fourth_moment=3*C[0,0]**2,sign_division=s,quadrature_error=abs(s-(4*prob-1)),covariance_error=np.max(abs(C[0]-cf))))
save('qft',rows);R['qft']={'cases':len(rows),'max_covariance_error':max(r['covariance_error'] for r in rows),'max_quadrature_error':max(r['quadrature_error'] for r in rows)}
# Physical R2 operator E=X-i v Z; exact inverse encoded in larger unitary via SVD.
X=np.array([[0,1],[1,0]],complex); Z=np.diag([1.,-1.]); I=np.eye(2); rows=[]
for v in [0,.25,.5,.9,.99,.999,1,1.001,1.01,1.1,1.5,2]:
    E=X-1j*v*Z; tau=1-v*v
    if v==1:
        assert np.linalg.matrix_rank(E)==1;rows.append(dict(v=v,tau=tau,condition='infinite',min_success=0,max_success=0,unitary_error='',state_error=''));continue
    A=np.linalg.inv(E); u,s,vh=svd(A); K=A/s[0];d=np.sqrt(np.maximum(0,1-(s/s[0])**2)); V=vh.conj().T
    L=(u*d)@u.conj().T; M=(V*d)@V.conj().T
    U=np.block([[K,L],[M,-K.conj().T]])
    errs=[]; ps=[]
    for psi in [V[:,0],V[:,1],np.array([1.,0.]),np.array([1.,1j])/np.sqrt(2)]:
        out=U@np.r_[psi,[0,0]]; tgt=K@psi
        errs.append(np.linalg.norm(out[:2]-tgt));ps.append(float(np.linalg.norm(out[:2])**2))
    rows.append(dict(v=v,tau=tau,condition=s[0]/s[-1],min_success=min(ps),max_success=max(ps),unitary_error=np.max(abs(U.conj().T@U-np.eye(4))),state_error=max(errs)))
save('quantum',rows);R['quantum']={'invertible_cases':11,'singular_cases':1,'state_tests':44,'max_unitary_error':max(r['unitary_error'] for r in rows if r['unitary_error']!=''),'max_state_error':max(r['state_error'] for r in rows if r['state_error']!='')}
(P/'results.json').write_text(json.dumps(R,indent=2)); print(json.dumps(R,indent=2));print('PRIMES', (P/'primes.csv').read_text());print('QFT', [r for r in csv.DictReader((P/'qft.csv').open()) if r['n']=='64' and r['m']=='0.5']); print('QUANTUM', (P/'quantum.csv').read_text())
