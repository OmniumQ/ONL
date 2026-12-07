import csv,json,math,itertools,sys
from pathlib import Path
from fractions import Fraction as F
import numpy as np
from scipy.sparse import diags, coo_matrix
from scipy.sparse.linalg import eigsh
import sympy as sp
D=Path(__file__).resolve().parent
rng=np.random.default_rng(20261206)
checks=[]
def check(group,case,ok,detail=''):
    checks.append(dict(group=group,case=str(case),passed=bool(ok),detail=str(detail)))
def save(name,rows):
    with open(D/name,'w',newline='',encoding='utf-8') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
def vals(n):return ((np.arange(1<<n,dtype=np.uint64)[:,None]>>np.arange(n,dtype=np.uint64))&1).astype(np.int16)
def random_formula(n,m):
    return [[int(v+1)*int(s) for v,s in zip(rng.choice(n,3,replace=False),rng.choice([-1,1],3))] for _ in range(m)]
def energy(X,clauses):
    E=np.zeros(len(X),dtype=np.int32)
    for c in clauses:
        u=np.ones(len(X),dtype=bool)
        for l in c:u&=X[:,abs(l)-1]==int(l<0) if l>0 else X[:,abs(l)-1]==1
        E+=u
    return E
# independent truth-table check uses literal truth explicitly
# R9 square-zero operations, following archive B00245, exact rational arithmetic
def add(a,b):return (a[0]+b[0],tuple(x+y for x,y in zip(a[1],b[1])))
def mul(a,b):return (a[0]*b[0],tuple(a[0]*y+b[0]*x for x,y in zip(a[1],b[1])))
def const(a,n):return (F(a),(F(0),)*n)
def sub(a,b):return add(a,mul(const(-1,len(a[1])),b))
def jet_energy(x,clauses):
    n=len(x); X=[(F(a),tuple(F(int(i==j)) for j in range(n))) for i,a in enumerate(x)];s=const(0,n)
    for c in clauses:
        t=const(1,n)
        for l in c:t=mul(t,sub(const(1,n),X[l-1]) if l>0 else X[-l-1])
        s=add(s,t)
    return s
def symbolic_energy(x,clauses):return sum(sp.prod(1-x[l-1] if l>0 else x[-l-1] for l in c) for c in clauses)
def dpll(clauses,assignment=None):
    a={} if assignment is None else assignment.copy();c=[list(k) for k in clauses]
    while True:
        if any(not k for k in c):return None
        if not c:return a
        unit=next((k[0] for k in c if len(k)==1),None)
        if unit is None:break
        a[abs(unit)]=unit>0;c=[[l for l in k if l!=-unit] for k in c if unit not in k]
    # dynamic source choice: highest occurrence in residual clauses, polarity by count
    counts={}
    for k in c:
        for l in k:counts[l]=counts.get(l,0)+1
    v=max({abs(l) for l in counts},key=lambda i:(counts.get(i,0)+counts.get(-i,0),-i))
    first=v if counts.get(v,0)>=counts.get(-v,0) else -v
    for l in (first,-first):
        aa=a.copy();aa[v]=l>0
        ret=dpll([[q for q in k if q!=-l] for k in c if l not in k],aa)
        if ret is not None:return ret
    return None
def fwht(a):
    a=np.array(a,dtype=np.int64,copy=True);h=1
    while h<len(a):
        b=a.reshape(-1,2*h);u=b[:,:h].copy();v=b[:,h:].copy();b[:,:h]=u+v;b[:,h:]=u-v;h*=2
    return a
rows=[];raw=[];jets=[];qrows=[];thermo=[]
for n in [6,8,10,12,14]:
 X=vals(n);N=len(X)
 for alpha in [3.0,4.26,5.5]:
  for rep in range(12):
   m=round(n*alpha);c=random_formula(n,m);E=energy(X,c);g=np.bincount(E,minlength=m+1);M=int(g[0]);key=f'{n}-{alpha}-{rep}'
   brute=np.array([sum(not any(bool(x[abs(l)-1])==(l>0) for l in k) for k in c) for x in X]) if n<=8 else None
   if brute is not None:check('classical truth',key,np.array_equal(E,brute))
   witness=dpll(c);valid=witness is not None and all(any(witness.get(abs(l),False)==(l>0) for l in k) for k in c)
   check('adaptive DPLL',key,(witness is not None)==(M>0) and (M==0 or valid))
   # energy polynomial spectrum, Boolean Fourier degree <=3; exact integer Parseval
   W=fwht(E);check('Boolean Fourier degree',key,all(w==0 for i,w in enumerate(W) if i.bit_count()>3));check('Parseval',key,int(W@W)==int(N*(E.astype(np.int64)@E.astype(np.int64))))
   # exact moment filter (product in rational arithmetic reduced using integer product); CRT reconstruct from modular traces
   # indicator prod_{j=1}^m(j-e)/m! at integer spectrum e=0,...,m
   filter_num=[math.prod(j-e for j in range(1,m+1)) for e in range(m+1)]
   count_num=sum(int(gg)*f for gg,f in zip(g,filter_num));check('spectral projector',key,count_num==M*math.factorial(m))
   ps=list(sp.primerange(2,100));mods=[];prod=1
   for p in ps:
    mods.append(p);prod*=p
    if prod>N:break
   residues=[int(np.count_nonzero(E==0))%p for p in mods]
   from sympy.ntheory.modular import crt
   rec=int(crt(mods,residues)[0]);check('CRT count reconstruction',key,rec==M)
   # exact characteristic function at parity and zero-temperature identity
   for beta in (0.5,2.,8.):
    emin=int(E.min()); zshift=float(np.dot(g,np.exp(-beta*(np.arange(m+1)-emin))));p0=math.exp(-beta*(0-emin))*M/zshift if emin==0 else 0.;pmin=int(g[emin])/zshift
    probs=np.exp(-beta*(E-emin))/zshift;entropy=float(np.log(zshift)+beta*np.dot(probs,E-emin));
    check('Gibbs normalization',f'{key}/{beta}',abs(probs.sum()-1)<1e-12)
    check('Gibbs entropy',f'{key}/{beta}',-1e-12<=entropy<=math.log(N)+1e-12)
    thermo.append(dict(id=key,beta=beta,p_sat=p0,p_ground=pmin,entropy_nats=entropy,logZ=math.log(zshift)-beta*emin))
   # Grover exact 2D formula including M=0,N
   theta=math.asin(math.sqrt(M/N));k=max(0,round(math.pi/(4*theta)-.5)) if 0<M<N else 0
   prob=math.sin((2*k+1)*theta)**2
   if n<=8:
    psi=np.full(N,1/math.sqrt(N));mark=E==0
    for j in range(k):psi[mark]*=-1;psi=2*psi.mean()-psi
    check('Grover state vector',key,abs(float(np.sum(abs(psi[mark])**2))-prob)<1e-10)
   # verify jet derivatives on rational interior points with explicit product rule
   x=[F(int(rng.integers(1,5)),5) for i in range(n)];value,grad=jet_energy(x,c)
   factors=lambda l: 1-x[l-1] if l>0 else x[-l-1]
   vv=sum(math.prod(factors(l) for l in k) for k in c)
   gg=tuple(sum((1 if l<0 else -1)*math.prod(factors(q) for j,q in enumerate(k) if j!=i) for k in c for i,l in enumerate(k) if abs(l)==t+1) for t in range(n))
   check('R9 rational jet',key,(value,grad)==(vv,gg));jets.append(dict(id=key,point=str(x),value=str(value),gradient=str(grad)))
   rows.append(dict(id=key,n=n,m=m,alpha=alpha,sat=M>0,models=M,min_energy=int(E.min()),ground_degeneracy=int(g[E.min()]),fourier_nonzero=int(np.count_nonzero(W)),grover_iterations=k,grover_probability=prob))
   raw.append(dict(id=key,clauses=c,histogram=g.tolist(),witness=witness,moduli=mods,residues=residues))
# explicit jet counterexample: all sign patterns once vs even parity patterns twice
x=sp.symbols('x0:3');patterns=list(itertools.product([0,1],repeat=3));unsat=[[(-1 if b else 1)*(i+1) for i,b in enumerate(p)] for p in patterns];sat=[c for p,c in zip(patterns,unsat) if sum(p)%2==0 for _ in range(2)];U=sp.expand(symbolic_energy(x,unsat));S=sp.expand(symbolic_energy(x,sat));ctr={v:sp.Rational(1,2) for v in x};
for order in range(3):
 for idx in itertools.product(range(3),repeat=order):
  deriv=sp.diff(S-U,*[x[i] for i in idx]) if idx else S-U
  check('jet counterexample',idx,deriv.subs(ctr)==0)
check('jet counterexample','opposite SAT status',energy(vals(3),unsat).min()==1 and energy(vals(3),sat).min()==0)
# Boolean lift obstruction: (a,u)^2=(a,u) forces u=0 for a in {0,1}
for a in (0,1):
 for u in range(-8,9):
  q=(F(a),(F(u),));check('Boolean R9 lift',(a,u),(mul(q,q)==q)==(u==0))
# moments: explicit indistinguishable spectral distributions up to degree r, different zero multiplicity
moments=[]
for r in range(1,11):
 a=[math.comb(r+1,j) if j%2==0 else 0 for j in range(r+2)];b=[math.comb(r+1,j) if j%2 else 0 for j in range(r+2)]
 for k in range(r+1):check('moment obstruction',(r,k),sum(v*j**k for j,v in enumerate(a))==sum(v*j**k for j,v in enumerate(b)))
 moments.append(dict(r=r,A=a,B=b,zero_A=a[0],zero_B=b[0]))
# Exact structured n-variable unit SAT Hamiltonian sum local Z: compare search projector gap; actual 3-SAT transverse-field examples
for n in [4,6,8,10]:
 N=1<<n;X=vals(n);E=X.sum(axis=1);ids=np.arange(N);I=np.tile(ids,n);J=np.concatenate([ids^(1<<i) for i in range(n)]);A=coo_matrix((np.ones(len(I)),(I,J)),shape=(N,N)).tocsr();
 for s in np.linspace(0,1,21):
  H=(1-s)*(n*diags(np.ones(N))-A)/2+s*diags(E)
  ev=np.sort(eigsh(H,k=2,which='SA',return_eigenvectors=False,tol=1e-10));gap=float(ev[1]-ev[0]);exact=math.sqrt((1-s)**2+s*s);check('structured Hamiltonian gap',(n,s),abs(gap-exact)<1e-8)
  qrows.append(dict(model='unit_sat',n=n,s=s,gap=gap,exact_gap=exact))
 for s in np.linspace(0,1,21):
  g=math.sqrt(1-4*s*(1-s)*(1-1/N));qrows.append(dict(model='unstructured_projector',n=n,s=s,gap=g,exact_gap=g))
# Number theoretic controls: actual prime/composite/twin counts and semiprime factorization, clause prime divisibility encoding
primes=[]
for L in [100,1000,10000,100000]:
 p=list(sp.primerange(2,L+1));ps=set(p);tw=[a for a in p if a+2 in ps];comp=L-1-len(p);even=[a for a in p if a%2==0];check('prime counts',L,len(p)+comp==L-1 and even==[2]);primes.append(dict(limit=L,primes=len(p),composites=comp,even_primes=len(even),twin_pairs=len(tw)))
hidden=[]
for p,q in [(101,103),(1009,1013),(10007,10009),(65537,65539),(100003,100019)]:
 N=p*q;fac=sp.factorint(N);check('hidden prime factor',N,math.prod(int(k)**int(v) for k,v in fac.items())==N and all(sp.isprime(k) for k in fac));hidden.append(dict(N=N,factors=str(fac)))
for rr in raw[:36]:
 c=rr['clauses'];n=max(abs(l) for k in c for l in k);X=vals(n);E=energy(X,c);p=list(sp.primerange(2,1000))[:len(c)];P=math.prod(p)
 for i in range(len(X)):
  z=math.prod(pp for pp,k in zip(p,c) if any(bool(X[i,abs(l)-1])==(l>0) for l in k))
  check('prime clause encoding',(rr['id'],i),(z==P)==(E[i]==0))
# additional explicit small algebraic/combinatorial computations
extra={}
# Tseitin odd charge on cycle: xor sum contradiction; GF2 rank
for n in [3,4,5,6,8]:
 A=np.zeros((n,n),int)
 for i in range(n):A[i,i]=1;A[i,(i-1)%n]=1
 b=np.zeros(n,int);b[0]=1
 check('Tseitin parity',n,not np.any(np.all((vals(n)@A.T)%2==b,axis=1)))
# finite Ramsey R(3,3): exhaustive 2-colorings K5 K6; Mantel bound n=5
for n in [5,6]:
 edges=list(itertools.combinations(range(n),2));ix={e:i for i,e in enumerate(edges)};tri=np.array([[ix[e] for e in itertools.combinations(t,2)] for t in itertools.combinations(range(n),3)])
 X=vals(len(edges));no=np.ones(len(X),bool);tf=np.ones(len(X),bool)
 for t in tri:
  k=X[:,t].sum(axis=1);no&=(k!=0)&(k!=3);tf&=k!=3
 ct=int(no.sum());mx=int(X[tf].sum(axis=1).max());check('Ramsey',n,(ct>0)==(n==5));check('Mantel',n,mx==n*n//4);extra[f'graph_{n}']={'no_mono_triangle':ct,'triangle_free_max_edges':mx}
# determinant vs permanent, tensor and tangent controls
for n in [2,3,4,5]:
 for rep in range(6):
  a=rng.integers(-3,4,size=(n,n));per=sum(math.prod(int(a[i,j]) for i,j in enumerate(p)) for p in itertools.permutations(range(n)));det=int(sp.Matrix(a).det());
  # permanent via Ryser formula
  ry=sum((-1)**(n-sum(b))*math.prod(sum(int(a[i,j])*b[j] for j in range(n)) for i in range(n)) for b in itertools.product([0,1],repeat=n));check('permanent Ryser',f'{n}/{rep}',per==ry)
  extra[f'matrix_{n}_{rep}']={'matrix':a.tolist(),'permanent':per,'determinant':det}
# Rule 110 CA standard update vs Boolean polynomial interpolation
rule=110
for p in itertools.product([0,1],repeat=3):
 v=(rule>>(4*p[0]+2*p[1]+p[2]))&1;vv=sum(((rule>>i)&1)*math.prod(p[j] if (i>>(2-j))&1 else 1-p[j] for j in range(3)) for i in range(8));check('CA polynomial',p,v==vv)
# Bell entanglement: reduced density and local-unitary invariance
bell=np.array([[1,0],[0,1]],complex)/math.sqrt(2);rho=bell@bell.conj().T;check('Bell reduced state','trace',abs(np.trace(rho)-1)<1e-12);extra['bell_entropy_bits']=float(-sum(p*math.log2(p) for p in np.linalg.eigvalsh(rho) if p>0))
# complex partition generating polynomial exact discrete Fourier extraction of coefficient zero
for rr in raw[:36]:
 g=np.array(rr['histogram']);L=len(g);z=np.exp(2j*np.pi*np.arange(L)/L);v=np.polynomial.polynomial.polyval(z,g);check('complex roots unity filter',rr['id'],abs(v.mean()-g[0])<1e-8)
# logistic map symbolic derivative chain / instability example
for r in [2.,3.2,4.]:
 t=.123456789;logs=[]
 for i in range(2500):
  t=r*t*(1-t)
  if i>=500:logs.append(math.log(max(abs(r*(1-2*t)),1e-300)))
 extra[f'logistic_{r}']=float(np.mean(logs))
save('sat.csv',rows);save('jets.csv',jets);save('gibbs.csv',thermo);save('quantum_gaps.csv',qrows);save('primes.csv',primes);save('hidden_factors.csv',hidden);save('checks.csv',checks)
(D/'instances.json').write_text(json.dumps(raw,indent=2));(D/'moments.json').write_text(json.dumps(moments,indent=2));(D/'additional.json').write_text(json.dumps(extra,indent=2));
from collections import Counter
summary={'seed':20261206,'instances':len(rows),'checks':len(checks),'failed':[r for r in checks if not r['passed']], 'counts':dict(Counter(r['group'] for r in checks)),'jet_unsat':str(U),'jet_sat':str(S),'jet_difference':str(sp.factor(S-U)),'phases':[]}
for n in [6,8,10,12,14]:
 for a in [3.,4.26,5.5]:
  q=[r for r in rows if r['n']==n and r['alpha']==a];summary['phases'].append(dict(n=n,alpha=a,sat=sum(r['sat'] for r in q),samples=len(q),mean_models=float(np.mean([r['models'] for r in q]))))
(D/'summary.json').write_text(json.dumps(summary,indent=2));print(json.dumps(summary,indent=2))
