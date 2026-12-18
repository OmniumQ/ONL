import numpy as np, csv, math, json
from pathlib import Path
from fractions import Fraction
from scipy.linalg import expm
from sympy import Matrix
from sympy.polys.matrices import DomainMatrix
from sympy import ZZ
D=Path(__file__).resolve().parent
rng=np.random.default_rng(20261206)
def energies(n,F):
    x=(np.arange(2**n,dtype=np.int64)[:,None]>>np.arange(n))&1
    e=np.zeros(len(x),dtype=np.int64)
    for C in F:
        bad=np.ones(len(x),dtype=bool)
        for i,s in C: bad &= (x[:,i]!=s)
        e+=bad
    return e

def rand(n,m): return [[(int(i),int(s)) for i,s in zip(rng.choice(n,3,replace=False),rng.integers(0,2,3))] for _ in range(m)]
def ring(r,odd):
    # forbids unequal values for even XOR edge, equal for odd edge; pad with free variable to width 3
    F=[]
    for i in range(r):
        j=(i+1)%r; b=int(odd and i==r-1)
        for v in (0,1):
            w=v^(1-b)
            for z in (0,1): F.append([(i,1-v),(j,1-w),(r,z)])
    return F

def rank(A): return DomainMatrix.from_list(A,ZZ).rank()
rows=[]; moments=[]; cases=[]
for n in (6,8,10,12):
    for alpha in (3,4.26,5.5):
        for j in range(8): cases.append((f'random-{n}-{alpha}-{j}',n,rand(n,round(alpha*n))))
for r in (3,4,6,8,10,12):
    for odd in (0,1): cases.append((f'xor-{r}-{odd}',r+1,ring(r,odd)))
# exact integer moment ranks, only need d = max energy +1 for full support
for name,n,F in cases:
    e=energies(n,F); m=len(F); g=np.bincount(e,minlength=m+1); M=int(g[0]); q=2**(n+2)*m
    den=sum(int(v)*q**(m-j) for j,v in enumerate(g)); num=sum(j*int(v)*q**(m-j) for j,v in enumerate(g)); I=Fraction(num,den)
    k=n+2; s0=sum(Fraction(int(v),(1+j)**k) for j,v in enumerate(g) if v); s1=sum(Fraction(j*int(v),(1+j)**k) for j,v in enumerate(g) if v)
    J=s1/s0 # not necessarily <=1/4 if m large; use k=n+ceil(log2(4m))
    k=n+(4*m-1).bit_length(); s0=sum(Fraction(int(v),(1+j)**k) for j,v in enumerate(g) if v); s1=sum(Fraction(j*int(v),(1+j)**k) for j,v in enumerate(g) if v); J=s1/s0
    assert (I<=Fraction(1,4) if M else I>=1) and (J<=Fraction(1,4) if M else J>=1)
    d=int(e.max())+1
    mu=[sum(int(v)*j**l for j,v in enumerate(g) if v) for l in range(2*d)]
    G=[[mu[i+j] for j in range(d)] for i in range(d)]; H=[[mu[i+j+1] for j in range(d)] for i in range(d)]
    rg,rh=rank(G),rank(H); assert rg-rh==int(M>0)
    rows.append([name,n,m,M,float(I),k,float(J),rg,rh,rg-rh])
    if name.startswith('xor'): moments.append([name,mu])
with open(D/'invariants.csv','w') as f:
    w=csv.writer(f); w.writerow(['case','n','m','solutions','gibbs_invariant','inverse_power','resolvent_invariant','moment_rank','shifted_rank','rank_difference']);w.writerows(rows)
with open(D/'xor_moments.json','w') as f: json.dump(moments,f)
# physical noncommuting micro-pulse: A=SAT energy / m, B=prime weighted X normalized norm<=1
n=5; F=rand(n,18); e=energies(n,F); A=np.diag(e/len(F)); N=2**n; primes=np.array([2,3,5,7,11]); weights=np.log(primes); weights/=weights.sum(); B=np.zeros((N,N))
for j,w in enumerate(weights): B[np.arange(N),np.arange(N)^(1<<j)]+=w
K=-1j*(A@B-B@A); u=np.ones(N,dtype=complex)/np.sqrt(N); mask=e==0
pulse=[]
for eps in (.2,.1,.05,.025,.0125):
    U=expm(-1j*eps*A)@expm(-1j*eps*B)@expm(1j*eps*A)@expm(1j*eps*B)
    V=expm(-1j*eps**2*K); err=np.linalg.norm(U-V,2); z=U@u
    # simulate fixed accumulated second-order parameter: 0.4
    R=round(.4/eps**2); psi=np.linalg.matrix_power(U,R)@u; exact=expm(-1j*R*eps**2*K)@u
    pulse.append([eps,err,err/eps**3,np.linalg.norm(U-np.eye(N),2),R,4*eps*R,np.linalg.norm(psi-exact),float(np.sum(abs(psi[mask])**2)),float(np.sum(abs(u[mask])**2))])
with open(D/'micromotion.csv','w') as f:
    w=csv.writer(f);w.writerow(['epsilon','one_cycle_error','error_over_epsilon_cubed','effect_norm','cycles','elapsed_dimensionless_time','repeated_state_error','solution_probability','initial_solution_probability']);w.writerows(pulse)
print('cases',len(rows),'sat',sum(r[3]>0 for r in rows),'unsat',sum(r[3]==0 for r in rows));print('max sat I,J',max(r[4] for r in rows if r[3]),max(r[6] for r in rows if r[3]));print('min unsat I,J',min(r[4] for r in rows if not r[3]),min(r[6] for r in rows if not r[3]));print('xor',[(r[0],r[3],r[7],r[8]) for r in rows if r[0].startswith('xor')]);print('pulse',pulse)
with open(D/'instances.json','w') as f: json.dump({'cases':cases,'micro_pulse_case':{'n':n,'clauses':F,'primes':primes.tolist()}},f)
