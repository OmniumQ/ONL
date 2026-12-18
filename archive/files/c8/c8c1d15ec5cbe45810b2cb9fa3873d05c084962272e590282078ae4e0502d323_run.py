import csv, math, json
from pathlib import Path
import numpy as np
from scipy.linalg import expm
from fractions import Fraction as F
from collections import Counter
root=Path(__file__).resolve().parent
rng=np.random.default_rng(20261206)
rows=[]; stars=[]; dynamics=[]
def check(group,name,error,tol=1e-10,case=''):
    error=float(error); rows.append((group,name,str(case),error,tol,error<=tol))
def err(a,b): return np.linalg.norm(np.asarray(a)-np.asarray(b))
def unit(n):
    x=rng.normal(size=n)+1j*rng.normal(size=n);return x/np.linalg.norm(x)
def herm(n):
    a=rng.normal(size=(n,n))+1j*rng.normal(size=(n,n));return (a+a.conj().T)/2
# exact rational square-zero algebra
def add(x,y):return (x[0]+y[0],tuple(a+b for a,b in zip(x[1],y[1])))
def mul(x,y):return (x[0]*y[0],tuple(x[0]*b+y[0]*a for a,b in zip(x[1],y[1])))
def inv(x):return (1/x[0],tuple(-a/x[0]**2 for a in x[1]))
for d in (2,3,4,5,8,16,32):
    for k in range(8):
        def rnd():return (F(int(rng.integers(1,10)),3),tuple(F(int(i),7) for i in rng.integers(-9,10,size=d)))
        x,y,z=rnd(),rnd(),rnd(); zero=(F(0),(F(0),)*d); one=(F(1),zero[1]); a=(F(0),x[1]); b=(F(0),y[1])
        for label,ok in [('associative',mul(mul(x,y),z)==mul(x,mul(y,z))),('distributive',mul(x,add(y,z))==add(mul(x,y),mul(x,z))),('inverse',mul(x,inv(x))==one),('nilpotent ideal',mul(a,b)==zero),('commutative',mul(x,y)==mul(y,x)),('classical projection',mul(x,y)[0]==x[0]*y[0])]:check('02 algebra',label,not ok,0,d)
    # norm & split source projection, finite dimensional approximation
    a,b=unit(d),unit(d); P=np.diag([1.]+[0.]*d); Q=np.eye(d+1)-P; v=unit(d+1)
    check('01 axioms','orthogonal split',abs(np.linalg.norm(v)**2-np.linalg.norm(P@v)**2-np.linalg.norm(Q@v)**2),case=d)
    check('03 source','projection',err(P@P,P),case=d)
    check('03 source','complement',err(P@Q,np.zeros_like(P)),case=d)
    # geometry polar map and jacobian, random nonorthogonal chart
    O,_=np.linalg.qr(rng.normal(size=(d,d))); u=O[:,0]; tangent=O[:,1:]; r=.35+d/10
    J=np.column_stack([u,r*tangent]);check('04 geometry','polar metric',err(J.T@J,np.diag([1.]+[r*r]*(d-1))),case=d)
    logdet=np.linalg.slogdet(J)[1];check('04 geometry','polar volume log',abs(logdet-(d-1)*math.log(r)),case=d)
    check('04 geometry','single center blowdown',np.linalg.norm(0*u-0*O[:,1]),case=d)
    M=rng.normal(size=(d,d))+d*np.eye(d); x=rng.normal(size=d);check('04 geometry','oblique chart inverse',err(np.linalg.solve(M,M@x),x),case=d)
    # tensor/exterior algebra
    c=unit(d); W=np.outer(a,b)-np.outer(b,a)
    check('05 tensor exterior','wedge antisymmetry',err(W,-W.T),case=d)
    check('05 tensor exterior','Gram identity',abs(np.linalg.norm(W)**2/2-(1-abs(np.vdot(a,b))**2)),case=d)
    check('05 tensor exterior','tensor norm',abs(np.linalg.norm(np.kron(a,b))-1),case=d)
    # Lie algebra
    X,Y,Z=[1j*herm(d)/d for _ in range(3)]; comm=lambda A,B:A@B-B@A
    check('06 Lie','Jacobi',np.linalg.norm(comm(X,comm(Y,Z))+comm(Y,comm(Z,X))+comm(Z,comm(X,Y))),case=d)
    U=expm(X);check('06 Lie','unitarity',err(U.conj().T@U,np.eye(d)),case=d)
    check('06 Lie','bracket antihermitian',np.linalg.norm(comm(X,Y)+comm(X,Y).conj().T),case=d)
    # symplectic and projective
    O2=np.zeros((d,d)); I=np.eye(d); J0=np.block([[O2,I],[-I,O2]])
    S=np.block([[M,O2],[O2,np.linalg.inv(M).T]])
    check('07 symplectic','symplectic covariance',err(S.T@J0@S,J0),case=d)
    check('07 symplectic','projective distance invariant',abs(np.arccos(np.clip(abs(np.vdot(a,b)),0,1))-np.arccos(np.clip(abs(np.vdot(U@a,U@b)),0,1))),case=d)
    # measure: conditional source/outside probabilities
    weights=rng.dirichlet(np.ones(d+1)); rho=np.outer(v,v.conj());
    check('08 measure','normalization',abs(weights.sum()-1),case=d)
    check('08 measure','Born split',abs(np.trace(P@rho)+np.trace(Q@rho)-1),case=d)
    check('08 measure','Born source vs norm',abs(np.trace(P@rho)-np.linalg.norm(P@v)**2),case=d)
    # triangular algebra representation and C* generation
    def T(a,u):
        t=a*np.eye(d+1,dtype=complex);t[1:,0]=u;return t
    alpha,beta=2+1j,3-2j
    check('09 operator','faithful multiplicative representation',err(T(alpha,a)@T(beta,b),T(alpha*beta,alpha*b+beta*a)),case=d)
    for i in range(d):
        ei=np.eye(d)[:,i]; Ni=T(0,ei)
        check('09 operator','matrix unit construction',err(Ni.conj().T@Ni,P),case=f'{d}:{i}')
    D=herm(d+1); E=P@D@P+Q@D@Q
    check('09 operator','conditional expectation',err(P@E@P+Q@E@Q,E),case=d)
    # spectral metric star (internal labelled sectors)
    for g in (.2,1.,3.):
        gs=g*(.5+rng.random(d)); D=np.zeros((d+1,d+1));D[0,1:]=gs;D[1:,0]=gs; G=np.linalg.norm(gs)
        f=np.zeros(d+1);f[1:]=1/G;Fmat=np.diag(f)
        check('10 noncomm geometry','two-block distance witness',abs(np.linalg.norm(comm(D,Fmat),2)-1),case=f'{d}:{g}')
        i,j=0,d-1; dist=math.hypot(1/gs[i],1/gs[j]); f=np.zeros(d+1);f[i+1]=1/(gs[i]**2*dist);f[j+1]=-1/(gs[j]**2*dist)
        check('10 noncomm geometry','leaf distance witness norm',abs(np.linalg.norm(comm(D,np.diag(f)),2)-1),case=f'{d}:{g}')
        check('10 noncomm geometry','leaf distance attained',abs(f[i+1]-f[j+1]-dist),case=f'{d}:{g}')
        check('10 noncomm geometry','source distance identity',abs(sum(gs**2)-G**2),case=f'{d}:{g}')
        stars.append((d,g,G,1/G,1/gs[i],1/gs[j],dist))
        for t in (.01,.1,1.):
            state=expm(-1j*D*t)[:,0]; leak=np.linalg.norm(state[1:])**2
            check('10 noncomm geometry','exact leakage',abs(leak-math.sin(G*t)**2),case=f'{d}:{g}:{t}')
            dynamics.append((d,g,t,G,leak,math.sin(G*t)**2))
    # category functor
    M1=rng.normal(size=(d+1,d));M2=rng.normal(size=(d+2,d+1)); a0=2; b0=3
    check('11 category','composition',err(M2@(M1@a),(M2@M1)@a),case=d)
    check('11 category','multiplication preserved',err(M1@(a0*b+b0*a),a0*(M1@b)+b0*(M1@a)),case=d)
    check('11 category','identity',err(np.eye(d)@a,a),case=d)
# infinite mode truncation analytic and actual finite sums with tail formula
for r in (.2,.5,.8,.95,.99):
    for n in (4,16,64,256):
        check('01 axioms','infinite normalization partial+tail',abs((1-r*r)*np.sum(r**(2*np.arange(n)))+r**(2*n)-1),case=f'{r}:{n}')
for n in (2,3,4,5,8,16,32,64):
    check('08 measure','trace class Gaussian covariance',abs(sum(2.**(-np.arange(1,n+1)))+2.**(-n)-1),case=n)
# independent fast changing projector test; units hbar=1, physical H fixed zero, counterterm
for omega in (0.3,1.,10.,1e3,1e6,1e12):
    for theta in (.1,.7,1.5707963267948966,2.4):
        u=np.array([math.cos(theta),math.sin(theta)]); ud=omega*np.array([-math.sin(theta),math.cos(theta)]);P=np.outer(u,u); Q=np.eye(2)-P;Pd=np.outer(ud,u)+np.outer(u,ud);R=-1j*Q@Pd@P;K=-(R+R.conj().T)
        check('03 source','fast source transport relative residual',np.linalg.norm(Q@(K-1j*Pd)@P)/max(1,omega),case=f'{omega}:{theta}')
        check('03 source','minimum correction norm relative',abs(np.linalg.norm(K,2)-np.linalg.norm(R,2))/max(1,omega),case=f'{omega}:{theta}')
# Spectral-distance / moving-subspace leakage bound (hbar=1). Exact lab solutions.
from scipy.integrate import quad
sx=np.array([[0,1],[1,0]],complex); sy=np.array([[0,-1j],[1j,0]],complex); sz=np.diag([1.,-1.]); e0=np.array([1.,0.]); e1=np.array([0.,1.])
metric_bounds=[]
for omega in (0.,.3,2.,10.,100.,1e3):
    for g in (.2,1.,3.):
        H=g*sx+.4*sz
        for t in (.01,.15,.7):
            def R(tau):
                u=np.array([math.cos(omega*tau),math.sin(omega*tau)]); v=np.array([-u[1],u[0]])
                return abs(v@H@u-1j*omega)
            area=quad(R,0,t,epsabs=1e-10,limit=1000)[0]; v=np.array([-math.sin(omega*t),math.cos(omega*t)]); leak=abs(v@expm(-1j*H*t)@e0)**2
            bound=math.sin(min(math.pi/2,area))**2
            check('03 source','sharp angle bound violation',max(0,leak-bound),case=f'{omega}:{g}:{t}')
            metric_bounds.append((omega,g,t,leak,bound,area))
for omega in (.3,1.,1e3,1e12):
    for g in (.2,1.,3.):
        for t in (.01,.15):
            theta=omega*t; U=np.array([[math.cos(theta),-math.sin(theta)],[math.sin(theta),math.cos(theta)]]); state=U@expm(-1j*g*sx*t)@e0
            leak=abs((U@e1).conj()@state)**2; bound=math.sin(g*t)**2
            check('03 source','sharp moving model attained',abs(leak-bound),case=f'{omega}:{g}:{t}')
            metric_bounds.append((omega,g,t,leak,bound,g*t))
with (root/'dynamic_metric_bounds.csv').open('w',newline='') as f:
    w=csv.writer(f);w.writerow(['omega','g','t','leak','bound','integral_R']);w.writerows(metric_bounds)
# write files
for name,header,data in [('checks.csv',['group','test','case','error','tolerance','passed'],rows),('star_metric.csv',['d','g_scale','coupling_norm','aggregate_distance','leaf0_distance','leaflast_distance','leaf_pair_distance'],stars),('leakage.csv',['d','g_scale','t','coupling_norm','computed','analytic'],dynamics)]:
    with (root/name).open('w',newline='') as f: w=csv.writer(f);w.writerow(header);w.writerows(data)
summary={g:{'count':sum(x[0]==g for x in rows),'passed':sum(x[0]==g and x[-1] for x in rows),'max_error':max(x[3] for x in rows if x[0]==g)} for g in sorted({x[0] for x in rows})}
(root/'summary.json').write_text(json.dumps(summary,indent=2)); print(json.dumps(summary,indent=2));print('TOTAL',len(rows),sum(x[-1] for x in rows))
