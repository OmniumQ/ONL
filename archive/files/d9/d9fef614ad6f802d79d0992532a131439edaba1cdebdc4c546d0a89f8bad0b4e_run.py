"""R6: finite weighted automata for ONL word series. No SAT experiment.
Run OPENBLAS_NUM_THREADS=1 python run.py. Exact rational tests separate from complex numerical tests.
"""
from pathlib import Path
import csv, json, math, itertools, time
from fractions import Fraction as F
import numpy as np
from scipy.linalg import block_diag, solve_discrete_lyapunov, expm
from scipy.integrate import solve_ivp
import r2_model as r2
D=Path(__file__).parent; rng=np.random.default_rng(20261206)
N=3

def save(name,rows):
    with (D/name).open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)

class WA:
    def __init__(self,a,M,b):
        self.a=np.asarray(a,complex).reshape(-1);self.M=np.asarray(M,complex);self.b=np.asarray(b,complex).reshape(-1);self.d=len(self.a)
    def val(self,w):
        v=self.a
        for j in w:v=v@self.M[j]
        return v@self.b
    def scale(self,c):return WA(c*self.a,self.M,self.b)
    def add(self,other):return WA(np.r_[self.a,other.a],[block_diag(a,b) for a,b in zip(self.M,other.M)],np.r_[self.b,other.b])
    def deriv(self,w):
        a=self.a
        for j in w:a=a@self.M[j]
        return WA(a,self.M,self.b)
    def prefix(self,w):
        m=len(w)
        if not m:return self
        M=np.zeros((N,m+self.d,m+self.d),complex);M[:,m:,m:]=self.M
        for i,j in enumerate(w):
            if i+1<m:M[j,i,i+1]=1
            else:M[j,i,m:]=self.a
        return WA(np.r_[1,np.zeros(m+self.d-1)],M,np.r_[np.zeros(m),self.b])
    def T(self,u,v):return self.deriv(v).prefix(u)
    def energy(self):
        M=np.array([np.block([[A,(j+1)*A],[np.zeros_like(A),A]]) for j,A in enumerate(self.M)])
        return WA(np.r_[self.a,np.zeros(self.d)],M,np.r_[np.zeros(self.d),self.b])
    def had(self,other):return WA(np.kron(self.a,other.a),[np.kron(a,b) for a,b in zip(self.M,other.M)],np.kron(self.b,other.b))
    def conj(self):return WA(self.a.conj(),self.M.conj(),self.b.conj())
    def vector(self,words):return np.array([self.val(w) for w in words])
    def phase(self,t):return WA(self.a,[np.exp(-1j*(j+1)*t)*a for j,a in enumerate(self.M)],self.b)
    def first(self,U,t):
        # U is actual first-letter propagator; suffix evolves under h
        M=np.zeros((N,self.d+1,self.d+1),complex);M[:,1:,1:]=self.phase(t).M
        for i in range(N):M[i,0,1:]=self.a@sum(U[i,j]*self.M[j] for j in range(N))
        return WA(np.r_[1,np.zeros(self.d)],M,np.r_[self.val(()),self.b])

def inner_degree(f,g,k):
    # sum conj(f(w))*g(w), exactly length k, via rectangular environment
    X=np.outer(f.b.conj(),g.b)
    for _ in range(k):X=sum(A.conj()@X@B.T for A,B in zip(f.M,g.M))
    return f.a.conj()@X@g.a

def inner_sum(f,g,k):
    X=np.outer(f.b.conj(),g.b);s=X.copy()
    for _ in range(k):X=sum(A.conj()@X@B.T for A,B in zip(f.M,g.M));s+=X
    return f.a.conj()@s@g.a

def qbound(f):return sum(np.linalg.norm(A,2)**2 for A in f.M)
def norm_infty(f):
    # X = b b† + sum A X A†. Use dense transfer for small d, not for direct sums.
    d=f.d;K=sum(np.kron(A.conj(),A) for A in f.M); rhs=np.outer(f.b,f.b.conj()).reshape(-1,order='F')
    X=np.linalg.solve(np.eye(d*d)-K,rhs).reshape((d,d),order='F')
    return float((f.a@X@f.a.conj()).real),float(np.linalg.norm(X-np.outer(f.b,f.b.conj())-sum(A@X@A.conj().T for A in f.M)))

def stable(d):
    M=rng.normal(size=(N,d,d))+1j*rng.normal(size=(N,d,d));M*=math.sqrt(.42/sum(np.linalg.norm(A,2)**2 for A in M))
    a=rng.normal(size=d)+1j*rng.normal(size=d);b=rng.normal(size=d)+1j*rng.normal(size=d)
    f=WA(a,M,b);v,_=norm_infty(f);return f.scale(1/math.sqrt(v))

# Exact rational reachability zero test. Enumerate a basis, not words. No float.
def mm(v,A):return tuple(sum(x*y for x,y in zip(v,c)) for c in zip(*A))
def exact_zero(a,M,b):
    basis={};queue=[(tuple(a),())];count=0;maxbits=0
    while queue:
        v,w=queue.pop(0);count+=1
        if sum(x*y for x,y in zip(v,b))!=0:return False,w,len(basis),count,maxbits
        r=list(v)
        for j,u in sorted(basis.items()):
            t=r[j]
            if t:r=[x-t*y for x,y in zip(r,u)]
        nz=next((i for i,x in enumerate(r) if x),None)
        if nz is None:continue
        t=r[nz];r=tuple(x/t for x in r);basis[nz]=r
        maxbits=max(maxbits,max(max(abs(x.numerator).bit_length(),x.denominator.bit_length()) for x in r))
        # preserve actual word for witness, only independent original rows expanded
        queue.extend((mm(v,A),w+(j,)) for j,A in enumerate(M))
    return True,None,len(basis),count,maxbits

def diff(a,M,b,c,K,d):
    n=len(a);m=len(c);z=F(0)
    return tuple(a)+tuple(-x for x in c),[tuple(tuple(row)+(z,)*m for row in A)+tuple((z,)*n+tuple(row) for row in B) for A,B in zip(M,K)],tuple(b)+tuple(d)

def exact_val(a,M,b,w):
    for j in w:a=mm(a,M[j])
    return sum(x*y for x,y in zip(a,b))
rows=[]
for d in (2,3,4,5):
    for case in range(6):
        a=tuple(F(int(x)) for x in rng.integers(-2,3,d));b=tuple(F(int(x)) for x in rng.integers(-2,3,d));M=[tuple(tuple(F(int(x),3) for x in r) for r in A) for A in rng.integers(-2,3,(N,d,d))]
        # permute state labels; append one unreachable state
        p=list(rng.permutation(d));c=tuple(a[i] for i in p)+(F(0),);v=tuple(b[i] for i in p)+(F(1),);K=[tuple(tuple(A[i][j] for j in p)+(F(0),) for i in p)+(tuple(F(0) for _ in p)+(F(1,3),),) for A in M]
        eq,w,rank,visited,bits=exact_zero(*diff(a,M,b,c,K,v));assert eq
        rows.append(dict(case='equivalent',d=d,idx=case,zero=eq,witness_length='',reachable_basis=rank,rows_tested=visited,max_basis_bits=bits))
        # add a delayed delta word, all shorter words vanish
        word=tuple(int(i) for i in rng.integers(0,N,d));e=d+1
        C=[[[F(0) for _ in range(e)]for _ in range(e)]for _ in range(N)]
        for i,j in enumerate(word):C[j][i][i+1]=F(1)
        aa=(F(1),)+(F(0),)*d;bb=(F(0),)*d+(F(1),)
        eq,w,rank,visited,bits=exact_zero(aa,C,bb);assert not eq and w==word and exact_val(aa,C,bb,w)==1
        rows.append(dict(case='delayed_nonzero',d=e,idx=case,zero=eq,witness_length=len(w),reachable_basis=rank,rows_tested=visited,max_basis_bits=bits))
save('exact_equivalence.csv',rows)
# Complex stable automata; norm and tail via contractions, vs explicit words.
normrows=[];large=[];oprows=[];nonlin=[];dynamic=[]
for d in (1,2,3,4):
 for idx in range(3):
    f=stable(d);q=qbound(f);ni,rr=norm_infty(f)
    for k in (0,2,4,6):
        words=r2.basis('full',N,k);ex=np.linalg.norm(f.vector(words))**2;imp=inner_sum(f,f,k).real;tail=np.linalg.norm(f.a)**2*np.linalg.norm(f.b)**2*q**(k+1)/(1-q)
        assert abs(ex-imp)<1e-11 and ni-imp<=tail+1e-12
        normrows.append(dict(d=d,case=idx,k=k,explicit_dim=len(words),explicit_norm_sq=ex,implicit_norm_sq=imp,infinite_norm_sq=ni,tail_bound=tail,resolvent_residual=rr))
    for k in (20,100,200,500):
        v=inner_degree(f,f,k).real;tail=np.linalg.norm(f.a)**2*np.linalg.norm(f.b)**2*q**(k+1)/(1-q);assert v>=-1e-15
        large.append(dict(d=d,case=idx,k=k,explicit_dim=str(N**k),stored_coeff=N*d*d+2*d,degree_norm_sq=v,tail_after_k_bound=tail))
    # Original R2 coefficients, original energy and both noncommuting prefix couplings.
    k=4; words=r2.basis('full',N,k+3);I=r2.ids(words,N,k);small=[words[i] for i in I];vec=f.vector(words)
    en=np.array([sum(j+1 for j in w) for w in words]);eng=f.energy().vector(small);assert np.linalg.norm(eng-en[I]*vec[I])<1e-11
    def h_terms(c):return [(w,(),a) for w,a in c]+[((),w,np.conj(a)) for w,a in c]
    def op_eval(terms):return sum((a*f.T(u,v).vector(small) for u,v,a in terms),np.zeros(len(small),complex))
    a=.20;b=.17; comm=[((0,1),(),a*b),((1,0),(),-a*b),((0,),(1,),a*b),((1,),(0,),-a*b),((),(1,0),a*b),((),(0,1),-a*b)]
    mat=r2.ops('full',words);tm=.23;omega=320
    full=mat[0]+np.cos(r2.omega*tm)*mat[1]+np.sin(r2.omega*tm)*mat[2]+np.cos(omega*tm)*mat[3]+np.sin(omega*tm)*mat[4]
    terms=h_terms(r2.a0)+[(u,v,c*1j*r2.gamma) for u,v,c in comm]
    for c,s in [(r2.ac,np.cos(r2.omega*tm)),(r2.as_,np.sin(r2.omega*tm)),(r2.bf,np.cos(omega*tm)),(r2.cf,np.sin(omega*tm))]:terms.extend((u,v,a*s) for u,v,a in h_terms(c))
    impl=op_eval(terms);ref=(full@vec)[I];err=float(np.linalg.norm(impl-ref));assert err<1e-11
    oprows.append(dict(d=d,case=idx,output_words=len(I),dense_reference_words=len(words),terms=len(terms),operator_error=err,energy_error=float(np.linalg.norm(eng-en[I]*vec[I]))))
    # nonlinear polynomial series: coefficientwise f(w) P_m(|f(w)|²), using Horner evaluation on finite reference only
    z=vec;u=abs(z)**2; exact=r2.g*u/(1+u)*z
    for m in (0,1,2,4,8):
        poly=1-(2/3)*sum((-(u-.5)/1.5)**j for j in range(m+1));err=float(np.linalg.norm(exact-r2.g*z*poly));bound=r2.g*3.**(-m-1)
        assert err<=bound+1e-12
        nonlin.append(dict(d=d,case=idx,m=m,finite_words=len(words),error=err,infinite_analytic_bound=bound,uncompressed_hadamard_dim_bound=sum(d**(2*j+1) for j in range(m+1))))
    # noncommuting dynamic first-symbol Hamiltonian, suffix free. Infinite degree superposition.
    h=np.diag([1.,2.,3.]);A=np.array([[0,.2,0],[.2,0,0],[0,0,0]],complex);B=np.array([[0,0,0],[0,0,.17j],[0,-.17j,0]],complex)
    for omega in (0,20,320):
        T=.4
        def fun(t,x):
            H=h+A+(B if omega==0 else np.cos(omega*t)*B+np.sin(omega*t)*1j*(A@B-B@A))
            return (-1j*H@x.reshape(N,N)).ravel()
        sol=solve_ivp(fun,(0,T),np.eye(N,dtype=complex).ravel(),rtol=2e-12,atol=2e-14,method='DOP853',max_step=min(.025,.5/max(omega,1)));assert sol.success
        U=sol.y[:,-1].reshape(N,N);g=f.first(U,T);unerr=np.linalg.norm(U.conj().T@U-np.eye(N));errs=[]
        for p in (1,2,4,6):
            w=list(itertools.product(range(N),repeat=p));v=f.vector(w).reshape(N,-1);phase=np.array([np.exp(-1j*T*sum(j+1 for j in tail)) for tail in itertools.product(range(N),repeat=p-1)])
            ref=(U@v*phase).ravel();errs.append(np.linalg.norm(ref-g.vector(w)))
        normdiff=abs(inner_sum(g,g,50).real-inner_sum(f,f,50).real);assert max(errs)<1e-11 and normdiff<1e-10
        dynamic.append(dict(d=d,case=idx,omega=omega,T=T,implicit_states=g.d,explicit_max_test_degree=6,max_reference_error=max(errs),norm_difference_trunc50=normdiff,unitarity_error=unerr,nfev=sol.nfev,degree500_norm_sq=inner_degree(g,g,500).real))
for name,rr in [('norms.csv',normrows),('large_sectors.csv',large),('r2_operator_checks.csv',oprows),('nonlinear.csv',nonlin),('first_symbol_dynamics.csv',dynamic)]:save(name,rr)
# separate actual Hadamard representation checks (d=2, polynomial degree<=2, no giant transfer)
had=[]
for idx in range(4):
 f=stable(2);h=f.had(f.conj());pow=f;words=r2.basis('full',N,5)
 for m in (1,2):
    pow=pow.had(h);vv=pow.vector(words);ref=f.vector(words)*abs(f.vector(words))**(2*m);err=float(np.linalg.norm(vv-ref));assert err<1e-11
    had.append(dict(case=idx,power=m,states=pow.d,error=err))
save('hadamard_checks.csv',had)
summary=dict(exact=len(rows),norm=len(normrows),large=len(large),r2=len(oprows),nonlinear=len(nonlin),dynamic=len(dynamic),hadamard=len(had),max_r2_error=max(x['operator_error'] for x in oprows),max_norm_error=max(abs(x['explicit_norm_sq']-x['implicit_norm_sq']) for x in normrows),max_dynamic_error=max(x['max_reference_error'] for x in dynamic),max_norm_drift=max(x['norm_difference_trunc50'] for x in dynamic),max_hadamard_error=max(x['error'] for x in had),max_resolvent_residual=max(x['resolvent_residual'] for x in normrows))
(D/'summary.json').write_text(json.dumps(summary,indent=2));print(json.dumps(summary,indent=2))

# Infinite cross inner product: solve rectangular transfer equation directly.
# All uses below have stable base automata, triangular prefix/energy extensions,
# or Hadamard products with stable transitions. No explicit word expansion.
def cross_inf(f,g):
    n,m=f.d,g.d
    K=sum(np.kron(B,A.conj()) for A,B in zip(f.M,g.M))
    rhs=np.outer(f.b.conj(),g.b).reshape(-1,order='F')
    X=np.linalg.solve(np.eye(n*m)-K,rhs).reshape((n,m),order='F')
    return f.a.conj()@X@g.a

def sum_norm(terms):
    # terms already scaled by coefficients; accumulate Hermitian Gram form
    val=0.
    for i,f in enumerate(terms):
        val+=cross_inf(f,f).real
        for g in terms[:i]:val+=2*cross_inf(g,f).real
    assert val>=-1e-12
    return math.sqrt(max(0,val))

def all_terms(t,omega):
    hterms=lambda c:[(w,(),a) for w,a in c]+[((),w,np.conj(a)) for w,a in c]
    a=.20;b=.17;comm=[((0,1),(),a*b),((1,0),(),-a*b),((0,),(1,),a*b),((1,),(0,),-a*b),((),(1,0),a*b),((),(0,1),-a*b)]
    terms=hterms(r2.a0)+[(u,v,c*1j*r2.gamma) for u,v,c in comm]
    for c,s in [(r2.ac,np.cos(r2.omega*t)),(r2.as_,np.sin(r2.omega*t)),(r2.bf,np.cos(omega*t) if omega else 0.),(r2.cf,np.sin(omega*t) if omega else 0.)]:terms.extend((u,v,a*s) for u,v,a in hterms(c) if s!=0)
    return terms

# Candidate retains the exact degree-preserving commutator in R2; all omitted
# degree-changing and nonlinear terms counted in residual, not discarded silently.
rr=[];cert=[];h=np.diag([1.,2.,3.]);J=np.zeros((3,3),complex);J[0,1]=1j*r2.gamma*.2*.17;J[1,0]=-J[0,1];T=.4
for idx in range(2):
 f=stable(1);e0=math.sqrt(cross_inf(f.energy(),f.energy()).real);jn=np.linalg.norm(J,2);speed=e0+2*np.linalg.norm(h,2)+jn
 for om in (0,20,320):
    M=8;dt=T/M;total=0.;maxgap=0.;maxstates=0
    # residual approx = (J-C(t)) y - g(1/9 y + 4/9 |y|² y)
    for j in range(M):
        t=(j+.5)*dt;y=f.first(expm(-1j*t*(h+J)),t)
        terms=[y.T((0,),(1,)).scale(J[0,1]),y.T((1,),(0,)).scale(J[1,0])]
        terms.extend(y.T(u,v).scale(-a) for u,v,a in all_terms(t,om))
        terms.extend([y.scale(-r2.g/9),y.had(y.conj()).had(y).scale(-4*r2.g/9)])
        inf=sum_norm(terms);total+=dt*inf;maxstates=max(maxstates,max(z.d for z in terms));words=r2.basis('full',3,5);v=y.vector(words)
        polynomial=sum((z.vector(words) for z in terms),np.zeros(len(words),complex));fin=np.linalg.norm(polynomial);assert fin<=inf+1e-12
        # finite exact residual replaces polynomial nonlinearity by the true rational one
        exact=polynomial+r2.g*(1/9+4/9*abs(v)**2)*v-r2.g*abs(v)**2/(1+abs(v)**2)*v
        ferr=np.linalg.norm(exact);assert ferr<=inf+r2.g/9+1e-12
        maxgap=max(maxgap,inf-fin)
        rr.append(dict(case=idx,frequency=om,step=j,t=t,infinite_polynomial_residual=inf,finite_poly_residual=fin,finite_true_residual=ferr,pointwise_bound=inf+r2.g/9,max_term_states=max(z.d for z in terms),term_count=len(terms)))
    cmax=r2.C0+(r2.M1 if om else 0)+jn
    deriv=r2.omega*(r2.cb(r2.ac)+r2.cb(r2.as_))+om*r2.M1
    K=deriv+(cmax+13*r2.g/9)*speed
    bound=math.exp(r2.L*T)*(total+T*r2.g/9+K*T*dt/4)
    # independent full nonlinear finite reference; initial f projected, not the vacuum.
    guard=r2.basis('full',3,8);I=r2.ids(guard,3,6);words=[guard[i] for i in I];mat=[r2.sub(a,I) for a in r2.ops('full',guard)];z,nfev=r2.integrate(words,mat,f.vector(words),0,T,om if om else None)
    y=f.first(expm(-1j*T*(h+J)),T);referr=np.linalg.norm(y.vector(words)-z);assert referr<=bound+1e-10
    cert.append(dict(case=idx,frequency=om,T=T,midpoints=M,integrated_poly_residual_midpoint=total,nonlinear_tail=T*r2.g/9,quadrature_bound=K*T*dt/4,global_analytic_formula_numerical_bound=bound,finite_reference_error=referr,reference_dimension=len(words),max_term_states=maxstates,max_infinite_minus_finite_poly=maxgap,nfev=nfev))
save('global_residual.csv',rr);save('residual_certificate.csv',cert)
summary.update(global_residual=len(rr),certificates=len(cert),max_finite_reference_ratio=max(x['finite_reference_error']/x['global_analytic_formula_numerical_bound'] for x in cert));(D/'summary.json').write_text(json.dumps(summary,indent=2));print(json.dumps(summary,indent=2))

# Reproducible independent scaled transfer tests, avoid underflow in degree 500.
def log_degree(f,k):
    X=np.outer(f.b.conj(),f.b);acc=0.
    for _ in range(k):
        X=sum(A.conj()@X@A.T for A in f.M)
        sc=float(np.linalg.norm(X))
        if sc==0:return -math.inf
        X/=sc;acc+=math.log10(sc)
    v=(f.a.conj()@X@f.a).real
    assert v>0
    return acc+math.log10(v)
scaled=[]
for d in (1,2,3,4):
 for idx in range(3):
    f=stable(d)
    for k in (20,100,200,500):
        l=log_degree(f,k);v=inner_degree(f,f,k).real
        if v>1e-300:assert abs(l-math.log10(v))<1e-10
        if d==1:
            expected=math.log10(abs(f.val(()))**2)+k*math.log10(sum(abs(A[0,0])**2 for A in f.M));assert abs(l-expected)<1e-10
        scaled.append(dict(d=d,case=idx,k=k,explicit_dim=str(3**k),log10_norm_sq=l,ordinary_norm_sq=v,ordinary_underflow=(v==0.)))
save('scaled_degree.csv',scaled);summary.update(scaled_degree=len(scaled),underflow_count=int(sum(x['ordinary_underflow'] for x in scaled)),min_log10_degree_norm_sq=min(x['log10_norm_sq'] for x in scaled));(D/'summary.json').write_text(json.dumps(summary,indent=2));print(json.dumps(summary,indent=2))
# Exact rational infinite norms including cancellation in nonminimal representations.
import sympy as sy
rat=[]
for d in (1,2,3):
 for idx in range(4):
    matrices=[sy.Matrix(rng.integers(-2,3,(d,d)).tolist())/(10*d) for _ in range(3)]
    a=sy.Matrix(1,d,[int(x) for x in rng.integers(1,4,d)]);b=sy.Matrix(d,1,[int(x) for x in rng.integers(1,4,d)])
    if idx%2==1: # f-f, not a zero transition matrix or boundary vector
        matrices=[sy.diag(A,A) for A in matrices];a=a.row_join(-a);b=b.col_join(b)
    n=a.cols;K=sum((sy.kronecker_product(A,A) for A in matrices),sy.zeros(n*n));rhs=sy.kronecker_product(b,b);v=(sy.kronecker_product(a,a)*(sy.eye(n*n)-K).inv()*rhs)[0]
    q=sum(sum(x*x for x in A) for A in matrices);assert q<1 and v>=0
    eq,w,*_=exact_zero(tuple(F(x) for x in a),[tuple(tuple(F(x) for x in A.row(i)) for i in range(n)) for A in matrices],tuple(F(x) for x in b));assert eq==(v==0)
    # zero or positive and exact tail bound after degree 3
    T=sy.eye(n*n);s=T.copy()
    for _ in range(3):T=T*K;s+=T
    partial=(sy.kronecker_product(a,a)*s*rhs)[0];tail=(a*a.T)[0]*(b.T*b)[0]*q**4/(1-q);assert 0<=v-partial<=tail
    rat.append(dict(case=idx,base_dim=d,states=n,q_frobenius_bound=str(q),exact_infinite_norm_sq=str(v),exact_partial_norm_sq=str(partial),exact_tail_bound=str(tail),zero=eq))
save('rational_norm.csv',rat);summary.update(rational_norm=len(rat));summary.update(total_records=sum(summary[k] for k in ('exact','norm','large','r2','nonlinear','dynamic','hadamard','global_residual','certificates','scaled_degree','rational_norm')));(D/'summary.json').write_text(json.dumps(summary,indent=2));print(json.dumps(summary,indent=2))
