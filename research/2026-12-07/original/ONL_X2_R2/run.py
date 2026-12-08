"""ONL-X2 R2: bounded tensor prefix interactions, unbounded diagonal free generator.
Finite numerical sections, independent section refinement, analytic infinite-target bound.
No physical experiment. Dimensionless units. Run OPENBLAS_NUM_THREADS=1 python run.py.
"""
import itertools, math, csv, json
from pathlib import Path
import numpy as np
from scipy import sparse as sp
from scipy.integrate import solve_ivp
from scipy.linalg import svdvals
D=Path(__file__).parent
T=.4; gamma=.4; g=.25; L=1.5*g; sigma=.5
freqs=[20,80,320]; omega=7.
# (word, coefficient); degrees 1..3. A0, Ac, As, fast B,C. 
a0=[((0,),.19),((1,),.08j),((2,),.04),((0,1),.075),((1,0),-.04j)]
ac=[((1,2),.055),((0,0),.035j)]
as_=[((0,1,2),.035),((2,0,0),-.02j)]
bf=[((0,),.075),((1,0),.025j)]
cf=[((1,),.065j),((2,),.025)]
xcoef=[((0,),.20)]; ycoef=[((1,),.17)]
energy=np.array([1.,2.,3.])

def basis(kind,N,k):
    it=itertools.product if kind=='full' else itertools.combinations_with_replacement
    return [w for p in range(k+1) for w in (it(range(N),repeat=p) if kind=='full' else it(range(N),p))]
def multinom(w):
    return math.factorial(len(w))//math.prod(math.factorial(w.count(i)) for i in set(w))
def creator(kind,words,coef):
    idx={w:j for j,w in enumerate(words)}; rows=[];cols=[];vals=[]
    for p,c in coef:
        for j,w in enumerate(words):
            u=p+w; u=tuple(sorted(u)) if kind=='sym' else u
            i=idx.get(u)
            if i is not None:
                rows.append(i);cols.append(j);vals.append(c*(math.sqrt(multinom(w)/multinom(u)) if kind=='sym' else 1))
    return sp.csr_matrix((vals,(rows,cols)),shape=(len(words),len(words)),dtype=complex)
def h(kind,words,c):
    a=creator(kind,words,c);return a+a.conj().T
def filtered(c,N,k):return [(p,v) for p,v in c if len(p)<=k and all(j<N for j in p)]
def cb(c):
    # triangle over degrees; bound uses orthonormal ordered word tensors
    return 2*sum(math.sqrt(sum(abs(v)**2 for w,v in c if len(w)==p)) for p in set(len(w) for w,v in c))
def commb(c):return cb([(w, sum(energy[j] for j in w)*v) for w,v in c])
def removed(c,N,k):return [(w,v) for w,v in c if not (len(w)<=k and all(j<N for j in w))]
C0=cb(a0)+cb(ac)+cb(as_)+2*gamma*cb(xcoef)*cb(ycoef)
M1=cb(bf)+cb(cf); M0=cb(bf)+2*cb(cf); Mcomm=commb(bf)+2*commb(cf)

def ops(kind,words,N=3,k=99):
    c=lambda a: h(kind,words,filtered(a,N,k))
    A,B=c(xcoef),c(ycoef)
    return [c(a0)+1j*gamma*(A@B-B@A),c(ac),c(as_),c(bf),c(cf)]
def ids(words,N,k):return np.array([j for j,w in enumerate(words) if len(w)<=k and all(i<N for i in w)],int)
def sub(a,I):return a[I][:,I]
def bnorm(a):return float(svdvals(a.toarray())[0]) if min(a.shape)>0 and a.nnz else 0.
def coeff_error(N,k):
    return sum(cb(removed(a,N,k)) for a in (a0,ac,as_))+2*gamma*(cb(removed(xcoef,N,k))*cb(ycoef)+cb(filtered(xcoef,N,k))*cb(removed(ycoef,N,k)))
def integrate(words,mat,init,ta,tb,freq):
    en=np.array([sum(energy[j] for j in w) for w in words]); A,Ac,As,B,C=mat
    def fun(t,z):
        v=en*z+A@z+np.cos(omega*t)*(Ac@z)+np.sin(omega*t)*(As@z)+g*np.abs(z)**2/(1+np.abs(z)**2)*z
        if freq:v+=np.cos(freq*t)*(B@z)+np.sin(freq*t)*(C@z)
        return -1j*v
    sol=solve_ivp(fun,(ta,tb),init,rtol=2e-10,atol=2e-12,method='DOP853',max_step=min(.025,.7/freq) if freq else .025)
    assert sol.success
    return sol.y[:,-1],sol.nfev

def ref(kind,k,f):
    guard=basis(kind,3,k+2); I=ids(guard,3,k); w=[guard[j] for j in I]; mats=[sub(a,I) for a in ops(kind,guard)]
    ini=np.zeros(len(w),complex);ini[0]=1
    z,evals=integrate(w,mats,ini,0,T,f)
    return dict(zip(w,z)),evals

def approximate(kind,schedule):
    # Guard k_max+3 contains all outputs on active inputs, incl commutator intermediate.
    guard=basis(kind,3,max(k for _,_,_,k in schedule)+3); allidx=np.arange(len(guard));z=np.zeros(len(guard),complex);z[0]=1
    res=0.; jump=0.; measured_jump=0.; nfev=0; residual_records=[]; prev=None; peak=0
    for ta,tb,N,k in schedule:
        I=ids(guard,N,k); J=np.setdiff1d(allidx,I); old=z.copy(); z[J]=0
        actual=np.linalg.norm(old-z);measured_jump+=actual
        if prev is not None:
            pa,pb,pN,pk,pI,pmats,pstart=prev
            # Tail at beginning of previous interval plus rate of transfer to removed modes.
            outside=np.setdiff1d(pI,I);inside=np.intersect1d(pI,I)
            jump_rate=sum(bnorm(a[outside][:,inside]) for a in pmats[:3])
            jump_bound=min(1.,np.linalg.norm(pstart[outside])+(pb-pa)*jump_rate) if len(outside) else 0.
            # The implemented schedule contains the previous interval's initial support in the new set.
            # For a rigorous bound in this example pstart[outside] is identically zero (not numerical tolerance).
            if len(outside) and np.linalg.norm(pstart[outside])!=0: raise ValueError('nonzero beginning tail: needs independent bound')
            jump+=jump_bound
        pmats=ops(kind,guard,N,k)
        leak=sum(bnorm(a[J][:,I]) for a in pmats[:3]);cerr=coeff_error(N,k)
        res+=(tb-ta)*(leak+cerr)
        residual_records.append(dict(kind=kind,ta=ta,tb=tb,N=N,k=k,dim=len(I),leak=leak,coefficient_error=cerr,measured_jump=float(actual),jump_bound=0. if prev is None else jump_bound))
        start=z.copy(); sol,n=integrate([guard[j] for j in I],[sub(a,I) for a in pmats],z[I],ta,tb,None);z[I]=sol;nfev+=n;peak=max(peak,len(I));prev=(ta,tb,N,k,I,pmats,start)
    return dict(zip(guard,z)),res,jump,measured_jump,nfev,peak,residual_records

def dist(a,b):return float(np.sqrt(sum(abs(a.get(w,0)-b.get(w,0))**2 for w in a.keys()|b.keys())))
def norm(a):return float(np.sqrt(sum(abs(v)**2 for v in a.values())))
rows=[]; rr=[]
schedules={'N2_k2':[(0,T,2,2)],'N3_k3':[(0,T,3,3)],'N3_k4':[(0,T,3,4)],'adaptive':[(0,.1,2,1),(.1,.3,3,3),(.3,T,2,2)]}
for kind in ('full','sym'):
    refs={f:ref(kind,6,f) for f in freqs};coarse={f:ref(kind,5,f) for f in freqs}
    for name,sc in schedules.items():
        z,res,jump,actualj,neval,peak,recs=approximate(kind,sc)
        for r in recs:r['schedule']=name;rr.append(r)
        for f in freqs:
            x,refeval=refs[f];xc,_=coarse[f];kfast=(M0+T*Mcomm)/f
            avgbound=math.exp(L*T)*kfast*(1+T*(2*C0+M1+g))
            truncbound=math.exp(L*T)*(res+jump)
            error=dist(x,z);bound=avgbound+truncbound
            # i sigma phase noise (Ito drift -sigma^2/2): same noise multiplies both.
            # This is an identity check, NOT independent stochastic simulations.
            phase=np.exp(1j*sigma*np.random.default_rng(20261206).normal(scale=math.sqrt(T)))
            phase_error=abs(dist({w:phase*v for w,v in x.items()},{w:phase*v for w,v in z.items()})-error)
            rows.append(dict(kind=kind,schedule=name,frequency=f,peak_dimension=peak,reference_dim=len(x),rms=error,analytic_bound=bound,averaging_bound=avgbound,truncation_bound=truncbound,integrated_residual=res,jump_bound=jump,observed_jump=actualj,reference_refinement=dist(x,xc),norm_error=max(abs(norm(x)-1),abs(norm(z)-math.sqrt(max(0,1-actualj**2)))),phase_identity_error=phase_error,approx_nfev=neval,reference_nfev=refeval,passed=error<=bound+1e-9))
        print(kind,name,peak, 'errors', [round(r['rms'],8) for r in rows[-3:]], 'bounds',[round(r['analytic_bound'],6) for r in rows[-3:]],flush=True)
for file,records in [('results.csv',rows),('residuals.csv',rr)]:
    with (D/file).open('w',newline='') as o:
        w=csv.DictWriter(o,fieldnames=list(records[0]));w.writeheader();w.writerows(records)
commrows=[]
for kind in ('full','sym'):
    guard=basis(kind,3,5); A=h(kind,guard,xcoef);B=h(kind,guard,ycoef)
    for N,k in [(2,1),(2,2),(3,3),(3,4)]:
        I=ids(guard,N,k); Q=np.setdiff1d(np.arange(len(guard)),I)
        a,b=sub(A,I),sub(B,I)
        exact=sub(A@B-B@A,I); naive=a@b-b@a
        boundary=A[I][:,Q]@B[Q][:,I]-B[I][:,Q]@A[Q][:,I]
        diff=bnorm(exact-naive); identity=bnorm(exact-naive-boundary)
        bound=2*bnorm(A[Q][:,I])*bnorm(B[Q][:,I])
        commrows.append(dict(kind=kind,N=N,k=k,dimension=len(I),naive_error=diff,identity_error=identity,upper_bound=bound,passed=bool(identity<1e-12 and diff<=bound+1e-12)))
with (D/'commutators.csv').open('w',newline='') as o:
    w=csv.DictWriter(o,fieldnames=list(commrows[0]));w.writeheader();w.writerows(commrows)
sumry=dict(cases=len(rows),passed=sum(r['passed'] for r in rows),max_ratio=max(r['rms']/r['analytic_bound'] for r in rows),max_reference_refinement=max(r['reference_refinement'] for r in rows),max_phase_error=max(r['phase_identity_error'] for r in rows),max_norm_error=max(r['norm_error'] for r in rows),C0=C0,M0=M0,M1=M1,Mcomm=Mcomm,commutator_cases=len(commrows),commutator_pass=sum(r["passed"] for r in commrows),max_commutator_identity_error=max(r["identity_error"] for r in commrows))
(D/'summary.json').write_text(json.dumps(sumry,indent=2,default=lambda x:x.item()));print(sumry)
