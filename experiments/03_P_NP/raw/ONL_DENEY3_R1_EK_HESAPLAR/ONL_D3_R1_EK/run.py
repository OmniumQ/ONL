import numpy as np, csv, json, math
from pathlib import Path
from scipy.integrate import solve_ivp
from scipy.linalg import eigh
from sympy import primerange, factorint, nextprime
from itertools import product
D=Path(__file__).parent; rng=np.random.default_rng(20261206)
def save(name,rows):
 with (D/name).open('w',newline='') as f:
  w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
def states(n):return ((np.arange(2**n)[:,None]>>np.arange(n))&1)
def energy(X,F):
 e=np.zeros(len(X),dtype=int)
 for c in F:
  e+=np.all(np.column_stack([X[:,abs(l)-1]==(l<0) for l in c]),axis=1)
 return e
def factor(c):
 v=tuple(sorted({abs(l)-1 for l in c}));a=np.ones((2,)*len(v),dtype=object)
 for x in product((0,1),repeat=len(v)):
  a[x]=int(any(x[v.index(abs(l)-1)]==(l>0) for l in c))
 return v,a
def count(n,F,p=None):
 fs=[factor(c) for c in F]; rem=set(range(n));width=0
 while rem:
  def scope(i):return set().union(*(set(v) for v,a in fs if i in v))
  i=min(rem,key=lambda j:(len(scope(j)),j));rem.remove(i);sel=[(v,a) for v,a in fs if i in v];fs=[(v,a) for v,a in fs if i not in v]
  if not sel:fs.append(((),np.array(2,dtype=object)));continue
  v=tuple(sorted(scope_from(sel)));width=max(width,len(v)-1);a=np.ones((2,)*len(v),dtype=object)
  for u,b in sel:a=a*b.reshape(tuple(2 if j in u else 1 for j in v));a=a if p is None else a%p
  a=np.sum(a,axis=v.index(i));a=a if p is None else a%p;fs.append((tuple(j for j in v if j!=i),a))
 ans=math.prod(int(a) for v,a in fs);return (ans if p is None else ans%p),width
def scope_from(sel):return set().union(*(set(v) for v,a in sel))
def random_formula(n,m):return [tuple(int(j)*int(s) for j,s in zip(rng.choice(np.arange(1,n+1),3,replace=False),rng.choice([-1,1],3))) for _ in range(m)]
def chain(n):return [(i,i+1,i+2) for i in range(1,n-1)]
rows=[]; formulas=[]
for n in [6,8,10,12,14]:
 for alpha in [3,4.26,5.5]:
  for rep in range(4):
   F=random_formula(n,round(alpha*n));exact=int(np.sum(energy(states(n),F)==0));val,w=count(n,F);res=[count(n,F,p)[0] for p in [2,3,5,7,11]];rows.append(dict(family='random',n=n,m=len(F),rep=rep,count=val,brute=exact,width=w,mod2=res[0],mod3=res[1],mod5=res[2],mod7=res[3],mod11=res[4],pass_exact=val==exact,pass_mod=all(a==exact%p for a,p in zip(res,[2,3,5,7,11]))));formulas.append(dict(n=n,F=F,rep=rep))
for n in [10,20,40,60,100]:
 F=chain(n);val,w=count(n,F);# independent 4-state recurrence
 dp={(a,b):1 for a,b in product((0,1),repeat=2)}
 for _ in range(n-2):
  nd={(a,b):0 for a,b in dp}
  for (a,b),v in dp.items():
   for c in [0,1]:
    if a or b or c:nd[b,c]+=v
  dp=nd
 exact=sum(dp.values());res=[count(n,F,p)[0] for p in [2,3,5,7,11]];rows.append(dict(family='chain',n=n,m=len(F),rep=0,count=val,brute=exact,width=w,mod2=res[0],mod3=res[1],mod5=res[2],mod7=res[3],mod11=res[4],pass_exact=val==exact,pass_mod=all(a==exact%p for a,p in zip(res,[2,3,5,7,11]))))
save('counts.csv',rows);(D/'formulas.json').write_text(json.dumps(formulas))
# ONL R5-inspired finite channel embedding: actual d=2,3,4,5 labels; each has d complex modes. fifth = ell2 truncation. B uses deterministic prime-index phases and decaying infinite tail.
pr=list(primerange(2,1000));blocks=[];dynamics=[];rng2=np.random.default_rng(20261206)
for n in [3,4,5,6]:
 Fs=[[(1,2,3)], [tuple(s*(i+1) for i,s in enumerate(ss)) for ss in product([-1,1],repeat=3)],random_formula(n,round(4.26*n))]
 for case,F in enumerate(Fs):
  E=energy(states(n),F);N=len(E);A=np.diag(E.astype(float));M=int(sum(E==0));x=np.arange(N)
  for cut in [4,8,16,32]:
   dims=[2,3,4,5,cut];c=np.array([1+j for d in dims for j in range(d)],float);b=[];idx=0
   for d in dims:
    for j in range(d):
     p=pr[idx];amp=(.5**j if d==cut and idx>=14 else 1/(j+1));b.append(.2*amp*np.exp(2j*np.pi*(x%p)/p)/np.sqrt(N));idx+=1
   B=np.column_stack(b);C=np.diag(c);BC=B/c;H=np.block([[A+BC@B.conj().T,B],[B.conj().T,C]]);Hbad=np.block([[A,B],[B.conj().T,C]])
   ev=eigh(H,eigvals_only=True);bad=eigh(Hbad,eigvals_only=True);S=H[:N,:N]-BC@B.conj().T;Z=np.vstack([np.eye(N)[:,E==0],-BC.conj().T[:,E==0]]);err=np.linalg.norm(H@Z) if M else 0
   blocks.append(dict(n=n,case=case,cut=cut,solutions=M,zero_modes=int(sum(abs(ev)<1e-9)),min_eigenvalue=ev[0],uncorrected_min=bad[0],schur_error=np.linalg.norm(S-A),kernel_residual=err,pass_kernel=int(sum(abs(ev)<1e-9))==M and ev[0]>-1e-9))
   if n==3 and cut==4:
    # norm-preserving nonlinear saturating phase, in rotating frame; compare correct connection and missing term
    dim=len(H);v=rng2.normal(size=dim)+1j*rng2.normal(size=dim);v/=np.linalg.norm(v);lam=.7;T=.3
    def Nl(z):return lam*abs(z)**2*z/(1+abs(z)**2)
    def rot(t,omega):
     th=omega*t;U=np.eye(dim,dtype=complex);U[:2,:2]=[[np.cos(th),-np.sin(th)],[np.sin(th),np.cos(th)]];J=np.zeros((dim,dim),complex);J[:2,:2]=[[0,-omega],[omega,0]];return U,J
    ref=solve_ivp(lambda t,z:-1j*(H@z+Nl(z)),[0,T],v,rtol=1e-10,atol=1e-12).y[:,-1]
    for omega in [0,np.pi/(2*T),20,100,300]:
     U,J=rot(T,omega);target=U@ref
     for corrected in [False,True]:
      def rhs(t,z):
       U,J=rot(t,omega);q=U.conj().T@z;return -1j*U@(H@q+Nl(q))+(J@z if corrected else 0)
      a=solve_ivp(rhs,[0,T],v,rtol=1e-9,atol=1e-11).y[:,-1];dynamics.append(dict(case=case,omega=omega,angle_deg=omega*T*180/np.pi,connection=corrected,error=np.linalg.norm(a-target),norm_error=abs(np.linalg.norm(a)-1)))
save('coupling.csv',blocks);save('rotation.csv',dynamics)
# prime arithmetic with exact counts / modular characters
pmax=100000;ps=list(primerange(2,pmax+1));P=set(ps);prime_rows=[]
for X in [100,1000,10000,100000]:
 pp=[p for p in ps if p<=X];twin=sum(p+2<=X and p+2 in P for p in pp);psi=sum((1 if pow(p,k,4)==1 else -1 if pow(p,k,4)==3 else 0)*math.log(p) for p in pp for k in range(1,int(math.log(X,p))+2) if p**k<=X);prime_rows.append(dict(X=X,primes=len(pp),composites=X-1-len(pp),even_primes=int(2<=X),twins=twin,psi_chi4=psi))
save('primes.csv',prime_rows)
# clause divisibility coding and exact modular additive-character filter: roots of unity evaluated numerically in distinct prime moduli, compare zero predicate
cr=[]
for rec in formulas[:12]:
 n,F=rec['n'],rec['F'];X=states(n);E=energy(X,F);p=int(nextprime(len(F)));phase=np.exp(2j*np.pi*np.outer(np.arange(p),E)/p).mean(axis=0);m=int(sum(E==0));cr.append(dict(n=n,m=len(F),p=p,solutions=m,character_count=phase.sum().real,imag=phase.sum().imag,max_error=np.max(abs(phase-(E==0)))))
save('characters.csv',cr)
# hidden factor sample
save('factors.csv',[dict(number=p*q,p=p,q=q,factors=str(factorint(p*q)),pass_factor=factorint(p*q)==({p:2} if p==q else {p:1,q:1})) for p,q in [(101,103),(1009,1013),(10007,10009),(65537,65539),(100003,100019)]])
print('COUNT',len(rows),sum(r['pass_exact'] and r['pass_mod'] for r in rows));print('RANDOM width',[(n, min(r['width'] for r in rows if r['family']=='random' and r['n']==n),max(r['width'] for r in rows if r['family']=='random' and r['n']==n)) for n in [6,8,10,12,14]]);print('CHAIN',[(r['n'],r['count'],r['width']) for r in rows if r['family']=='chain']);print('BLOCK',len(blocks),sum(r['pass_kernel'] for r in blocks),max(r['schur_error'] for r in blocks),max(r['kernel_residual'] for r in blocks));print('ROT',len(dynamics),max(r['error'] for r in dynamics if r['connection']),[(w,max(r['error'] for r in dynamics if not r['connection'] and r['omega']==w)) for w in [0,np.pi/(2*T),20,100,300]]);print('CHAR',max(r['max_error'] for r in cr));print('PRIME',prime_rows)
