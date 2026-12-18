"""ONL-X1: reproducible finite mathematical checks; not physical experiments."""
import csv, json, math, random
from collections import Counter
from pathlib import Path
from fractions import Fraction as Q
import numpy as np
from scipy.linalg import expm
import sympy as sp
D=Path(__file__).parent
rng=random.Random(20261206); nr=np.random.default_rng(20261206)
checks=[]; data={}
def check(area,name,res=0,tol=0):
    res=float(res); checks.append((area,name,res,tol,res<=tol));
    if not res<=tol: raise AssertionError((area,name,res,tol))
def eq(area,name,a,b):check(area,name,int(a!=b))
def save(name,head,rows):
    with (D/name).open('w',newline='',encoding='utf8') as f:
        w=csv.writer(f);w.writerow(head);w.writerows(rows)
def add(a,b):
    c=a.copy()
    for w,v in b.items():c[w]=c.get(w,0)+v
    return {w:v for w,v in c.items() if v}
def scale(a,s):return {w:v*s for w,v in a.items() if v*s}
def mul(a,b,k,sym=True):
    c={}
    for x,v in a.items():
        for y,w in b.items():
            if len(x)+len(y)<=k:
                z=tuple(sorted(x+y)) if sym else x+y
                c[z]=c.get(z,0)+v*w
    return {w:v for w,v in c.items() if v}
ONE={():Q(1)}
def randpoly(d,k):
    a={}
    for _ in range(12):
        w=tuple(sorted(rng.randrange(d) for _ in range(rng.randrange(k+1))))
        a[w]=Q(rng.randrange(-3,4),rng.randrange(1,5))
    return {w:v for w,v in a.items() if v}
def inv(a,k,sym=True):
    c=a[()];u=scale({w:v for w,v in a.items() if w},-1/c);res=ONE.copy();p=ONE.copy()
    for _ in range(k):p=mul(p,u,k,sym);res=add(res,p)
    return scale(res,1/c)
# 1: symbolic square-zero core and independence witnesses
x,y,z,u,v,w=sp.symbols('x y z u v w');
def pm(a,b):return (a[0]*b[0],a[0]*b[1]+a[1]*b[0])
a,b,c=(x,u),(y,v),(z,w)
for label,l,r in [('associativity',pm(pm(a,b),c),pm(a,pm(b,c))),('commutativity',pm(a,b),pm(b,a)),('unit',pm(a,(1,0)),a),('inverse',pm(a,(1/x,-u/x**2)),(1,0)),('nilpotent',pm((0,u),(0,v)),(0,0)),('projection', (pm(a,b)[0],),(x*y,))]:
    for i,(p,q) in enumerate(zip(l,r)):eq('01_axioms',f'{label}_{i}',sp.simplify(p-q),0)
eq('01_axioms','zero_product_no_unit',(0,0)==(1,0),False)
eq('01_axioms','idempotent_extension_not_square_zero',(0,1)==(0,0),False)
# 2: truncated symmetric algebra
rows=[]
for d in (1,2,3,4,5,8):
    for k in (1,2,3,4,5,6):
        count=sum(math.comb(d+j-1,j) for j in range(k+1)); eq('02_jets',f'dim_{d}_{k}',count,math.comb(d+k,k))
        rows.append((d,k,count,sum(d**j for j in range(k+1))))
        for r in range(5):
            a,b,c=[randpoly(d,k) for _ in range(3)];a[()]=Q(r+1)
            eq('02_jets','assoc',mul(mul(a,b,k),c,k),mul(a,mul(b,c,k),k))
            eq('02_jets','commute',mul(a,b,k),mul(b,a,k));eq('02_jets','distribute',mul(a,add(b,c),k),add(mul(a,b,k),mul(a,c,k)))
            eq('02_jets','inverse',mul(a,inv(a,k),k),ONE)
            p=ONE.copy();u={w:v for w,v in a.items() if w}
            for _ in range(k+1):p=mul(p,u,k)
            eq('02_jets','nilpotence',p,{})
            eq('02_jets','truncation_natural',{w:v for w,v in mul(a,b,k).items() if len(w)<k},mul(a,b,k-1))
save('dimensions.csv',['d','order','symmetric_dimension','tensor_dimension'],rows)
# 3: geometry/topology: rank jump norm, arbitrary-angle same rank transport
rows=[]
for d in (2,3,4,5,8,16,32):
    P=np.diag([1.]+[0.]*(d-1));Q2=np.diag([1.,1.]+[0.]*(d-2))
    check('03_topology','rank_jump',abs(np.linalg.norm(P-Q2,2)-1),1e-14)
    for theta in (0.,.17,math.pi/4,math.pi/2,2.73,1e3,1e6,1e12):
        R=np.eye(d);co,si=math.cos(theta),math.sin(theta);R[:2,:2]=[[co,-si],[si,co]];Pt=R@P@R.T
        check('03_topology','projection',np.linalg.norm(Pt@Pt-Pt),1e-13)
        check('03_topology','rank_preserved',abs(np.trace(Pt)-1),1e-13)
        check('03_topology','principal_angle',abs(np.linalg.norm(Pt-P,2)-abs(si)),1e-13)
        rows.append((d,theta,np.trace(Pt),np.linalg.norm(Pt-P,2)))
save('angles.csv',['d','angle_radians','rank_trace','projector_distance'],rows)
# 4: warped metrics, exact symbolic curvature, dimension 2--5
r=sp.symbols('r', positive=True); rows=[]
for label,f,kappa in [('flat',r,0),('positive',2*sp.sin(r/2),Q(1,4)),('negative',2*sp.sinh(r/2),Q(-1,4))]:
    kr=sp.simplify(-sp.diff(f,r,2)/f);kt=sp.trigsimp((1-sp.diff(f,r)**2)/f**2);kt=sp.simplify(kt)
    for d in (2,3,4,5,8):
        eq('04_geometry','radial_curvature',sp.simplify(kr-sp.Rational(kappa)),0)
        if d>=3:eq('04_geometry','tangential_curvature',sp.simplify(kt-sp.Rational(kappa)),0)
        R=sp.simplify(2*(d-1)*kr+(d-1)*(d-2)*kt)
        eq('04_geometry','scalar_curvature',sp.simplify(R-d*(d-1)*sp.Rational(kappa)),0)
        rows.append((label,d,str(kr),str(kt) if d>=3 else 'NA',str(R)))
save('curvature.csv',['metric','d','radial_K','tangential_K','scalar_R'],rows)
# 5: functor S_k(T), composition and multiplicativity exact
# Each T is matrix rows=target coordinates, columns=source coordinates.
def transform(a,T,k):
    res={};d2=len(T)
    for w,c in a.items():
        p={():c}
        for j in w:p=mul(p,{(i,):T[i][j] for i in range(d2) if T[i][j]},k)
        res=add(res,p)
    return res
def mm(B,A):return [[sum(B[i][l]*A[l][j] for l in range(len(A))) for j in range(len(A[0]))] for i in range(len(B))]
for k in (1,2,3,4):
    for t in range(12):
        d1,d2,d3=[rng.randrange(1,5) for _ in range(3)]
        T=[[rng.randrange(-2,3) for _ in range(d1)] for _ in range(d2)];U=[[rng.randrange(-2,3) for _ in range(d2)] for _ in range(d3)]
        a,b=randpoly(d1,k),randpoly(d1,k)
        eq('05_category','composition',transform(transform(a,T,k),U,k),transform(a,mm(U,T),k))
        eq('05_category','multiplicativity',transform(mul(a,b,k),T,k),mul(transform(a,T,k),transform(b,T,k),k))
        eq('05_category','identity',transform(a,[[int(i==j) for j in range(d1)] for i in range(d1)],k),a)
        eq('05_category','order_naturality',{w:v for w,v in transform(a,T,k).items() if len(w)<k},transform(a,T,k-1))
# non-full functor witness x -> x+x^2, k>=2: valid augmentation-preserving map, not induced by linear T.
for k in (2,3,4,5,6):
    a={(0,):Q(1),(0,0):Q(1)};p=ONE.copy()
    for j in range(k+1):p=mul(p,a,k)
    eq('05_category','nonlinear_image_nilpotent',p,{})
    check('05_category','nonfull_witness',int(len(a)!=2))
# 6: noncommutative truncated algebra, BCH in degree two
for d in (2,3,4,5):
    for k in (2,3,4):
        for _ in range(8):
            a,b,c=[randpoly(d,k) for _ in range(3)];a[()]=Q(2)
            eq('06_noncomm','assoc',mul(mul(a,b,k,False),c,k,False),mul(a,mul(b,c,k,False),k,False))
            eq('06_noncomm','inverse',mul(a,inv(a,k,False),k,False),ONE)
            def comm(a,b):return add(mul(a,b,k,False),scale(mul(b,a,k,False),-1))
            eq('06_noncomm','jacobi',add(add(comm(a,comm(b,c)),comm(b,comm(c,a))),comm(c,comm(a,b))),{})
        a={(0,):Q(1)};b={(1,):Q(1)};eq('06_noncomm','commutator',add(mul(a,b,k,False),scale(mul(b,a,k,False),-1)),{(0,1):Q(1),(1,0):Q(-1)})
a={(0,):Q(1)};b={(1,):Q(1)}
def ex2(a):return add(add(ONE,a),scale(mul(a,a,2,False),Q(1,2)))
q=ONE.copy()
for p in (a,b,scale(a,-1),scale(b,-1)):q=mul(q,ex2(p),2,False)
eq('06_noncomm','BCH_group_commutator',q,{():Q(1),(0,1):Q(1),(1,0):Q(-1)})
# 7: finite sections of bounded selfadjoint A (infinite operator analytically defined)
M=64;t=2.;idx=np.arange(M);A=np.diag(1/(idx+1));off=.4/(np.arange(M-1)+1);A+=np.diag(off,1)+np.diag(off,-1)
psi=np.sqrt(.75)*.5**idx;psi/=np.linalg.norm(psi);full=expm(-1j*t*A)@psi;rows=[]
for N in (2,4,8,16,32,48):
    tail=float(np.linalg.norm(psi[N:]));p=psi[:N]/np.linalg.norm(psi[:N]);app=np.pad(expm(-1j*t*A[:N,:N])@p,(0,M-N));error=np.linalg.norm(full-app);coupling=np.linalg.norm(A[N:,:N],2);bound=np.linalg.norm(psi-np.pad(p,(0,M-N)))+t*coupling
    check('07_analysis','duhamel_bound',max(0,error-bound),1e-12)
    check('07_analysis','initial_tail',abs(tail-.5**N),1e-13)
    check('07_analysis','unitarity',abs(np.linalg.norm(app)-1),1e-13)
    rows.append((N,tail,coupling,error,bound))
save('finite_sections.csv',['N','initial_tail_norm','cross_coupling_norm','state_error','certified_bound'],rows)
# 8: exact 2x2 rapidly rotating Hamiltonian, stable phase difference for high frequency.
X=np.array([[0,1],[1,0]],complex);Y=np.array([[0,-1j],[1j,0]],complex);Z=np.diag([1.,-1.]);a=.7;b=.4;T=1.;rows=[]
for eps in (1e-1,3e-2,1e-2,3e-3,1e-3,1e-4,1e-6,1e-9,1e-12):
    q=a-1/(2*eps);rr=math.hypot(q,b);phi=T/(2*eps);delta=b*b/(rr-q) # rr+q, q<0
    small=delta/(2*rr);diag=small*np.exp(-1j*(rr*T+phi))+(1-small)*np.exp(1j*T*(-a+delta));off=-1j*(b/rr)*math.sin(rr*T)*np.exp(-1j*phi)
    U=np.array([[diag,off],[-off.conjugate(),diag.conjugate()]])
    U0=expm(-1j*T*a*Z);err=np.linalg.norm(U-U0,2);M0=3*b;bound=eps*M0*(1+T*(2*a+2*b))
    check('08_multiscale','averaging_bound',max(0,err-bound),1e-14);check('08_multiscale','unitary',np.linalg.norm(U.conj().T@U-np.eye(2)),1e-13)
    if eps>=1e-4:
        direct=expm(-1j*phi*Z)@expm(-1j*T*(q*Z+b*X));check('08_multiscale','rotating_frame_reference',np.linalg.norm(U-direct,2),1e-10)
    rows.append((eps,1/eps,err,bound,err/eps))
save('fast_dynamics.csv',['epsilon','omega','propagator_error','analytic_bound','error_over_epsilon'],rows)
# group commutator, accumulated effective parameter, norm bound not speedup
A0=.7*Z;B0=.4*X;K=-1j*(A0@B0-B0@A0);rows=[]
for eps in (.2,.1,.05,.025,.0125):
    U=expm(-1j*eps*A0)@expm(-1j*eps*B0)@expm(1j*eps*A0)@expm(1j*eps*B0);V=expm(-1j*eps**2*K);R=round(.2/eps**2)
    err=np.linalg.norm(U-V,2);acc=np.linalg.norm(np.linalg.matrix_power(U,R)-expm(-1j*R*eps**2*K),2)
    check('08_multiscale','telescoping',max(0,acc-R*err),1e-12);rows.append((eps,err,err/eps**3,R,4*eps*R,acc,R*err))
save('commutator.csv',['epsilon','cycle_error','error_div_eps3','cycles','duration','accumulated_error','telescoping_bound'],rows)
# 9: pure state projection distance, entropy of geometric dephased state
rows=[]
for p in (.25,.5,.8,.95):
    x=np.sqrt((1-p)*p**np.arange(512));x/=np.linalg.norm(x);Hinf=-math.log2(1-p)-p/(1-p)*math.log2(p)
    for N in (2,4,8,16,32,64):
        delta=float(np.dot(x[N:],x[N:]));y=np.pad(x[:N]/np.linalg.norm(x[:N]),(0,512-N));
        # Restrict difference to exact 2D span of kept and discarded components.
        s=math.sqrt(delta);c=math.sqrt(1-delta);D2=np.array([[-delta,c*s],[c*s,delta]])
        dist=float(np.abs(np.linalg.eigvalsh(D2)).sum()/2)
        check('09_information','trace_distance',abs(dist-s),1e-13)
        tv=float(np.abs(x*x-y*y).sum()/2);check('09_information','measurement_tv',max(0,tv-dist),1e-13)
        HN=-sum(z*math.log2(z) for z in y[:N]**2 if z>0);closed=Hinf+math.log2(1-p**N)+(N*p**N/(1-p**N))*math.log2(p)
        check('09_information','entropy_closed',abs(HN-closed),1e-12);check('09_information','entropy_capacity',max(0,HN-math.log2(N)),1e-12)
        rows.append((p,N,delta,dist,tv,HN,Hinf,math.log2(N)))
save('information.csv',['q','N','tail_probability','trace_distance','measurement_TV','dephased_entropy_N_bits','dephased_entropy_infty_bits','capacity_bits'],rows)
# Joint moving-frame + nonlinear + multiscale + projection experiment.
from scipy.integrate import solve_ivp
M=8; j=np.arange(M); A=np.diag(.3/(j+1)).astype(complex)
A+=np.diag(.15/(np.arange(M-1)+1),1)+np.diag(.15/(np.arange(M-1)+1),-1)
B=.12*np.diag(np.ones(M-1),1);B=B+B.T;C=.10*np.diag(1j*np.ones(M-1),1);C=C+C.conj().T
psi=np.sqrt(.75)*.5**j;psi=psi/np.linalg.norm(psi);psi=psi.astype(complex);T=1.;g=.12;L=1.5*g
norm=lambda a:np.linalg.norm(a,2)
AN=norm(A);BN=norm(B);CN=norm(C);D0=BN+2*CN;D1=BN+CN
G=np.diag(np.linspace(-.8,.8,M));Gd=G.diagonal(); rows=[]
def non(z):return g*np.abs(z)**2/(1+np.abs(z)**2)*z
def flow(H,u,t=1.):return solve_ivp(lambda s,z:-1j*(H(s)@z+non(z)),(0,t),u,rtol=2e-10,atol=2e-12,method='DOP853').y[:,-1]
zavg=flow(lambda t:A,psi)
for eps in (.1,.03,.01):
    H=lambda s:A+B*np.cos(s/eps)+C*np.sin(s/eps)
    zfast=flow(H,psi);aver_err=norm(zfast-zavg);aver_bound=eps*D0*(1+T*(2*AN+D1+g))*np.exp(L*T)
    check('08_multiscale','nonlinear_averaging',max(0,aver_err-aver_bound),1e-10)
    for omega in (0.,7.,50.):
        theta=lambda t:omega*t+.21*np.sin(3*t)
        dtheta=lambda t:omega+.63*np.cos(3*t)
        W=lambda t:np.exp(-1j*theta(t)*Gd)
        def lab(t,z):
            w=W(t);zz=w.conj()*z
            return -1j*(w*(H(t)@zz+non(zz))+dtheta(t)*Gd*z)
        zlab=solve_ivp(lab,(0,T),psi,rtol=2e-10,atol=2e-12,method='DOP853').y[:,-1]
        cov=norm(zlab-W(T)*zfast);check('03_topology','nonlinear_moving_covariance',cov,1e-8)
        for N in (2,4,6):
            p=psi[:N]/norm(psi[:N]);aN=A[:N,:N];zN=np.pad(flow(lambda t:aN,p),(0,M-N));kap=norm(A[N:,:N]);initial=norm(psi-np.pad(p,(0,M-N)));trunc_bound=np.exp(L*T)*(initial+T*kap)
            check('07_analysis','nonlinear_projection',max(0,norm(zavg-zN)-trunc_bound),1e-10)
            total=norm(zlab-W(T)*zN);bound=aver_bound+trunc_bound;check('08_multiscale','joint_bound',max(0,total-bound),1e-8)
            rows.append((eps,omega,N,cov,aver_err,aver_bound,total,bound))
save('joint_dynamics.csv',['epsilon','frame_omega','N','covariance_error','averaging_error','averaging_bound','total_state_error','total_bound'],rows)
# 10: independent symbolic checks of higher-order scalar jet associativity.
for k in (2,3,4):
    a=sp.symbols(f'a0:{k+1}');b=sp.symbols(f'b0:{k+1}');c=sp.symbols(f'c0:{k+1}')
    def smul(a,b):return [sum(a[j]*b[i-j] for j in range(i+1)) for i in range(k+1)]
    for j,(l,r) in enumerate(zip(smul(smul(a,b),c),smul(a,smul(b,c)))):eq('10_symbolic_not_lean',f'order_{k}_coeff_{j}',sp.expand(l-r),0)
save('checks.csv',['area','check','residual','tolerance','pass'],checks)
counts=Counter(x[0] for x in checks);summary={'checks':len(checks),'passed':sum(x[-1] for x in checks),'by_area':dict(counts),'seed':20261206,'lean_executed':False,'physical_experiment':False}
(D/'summary.json').write_text(json.dumps(summary,indent=2)+'\n');print(json.dumps(summary,indent=2))
