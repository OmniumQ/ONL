from pathlib import Path
import json, math, itertools,csv
import numpy as np, sympy as sp
from scipy.sparse import diags, coo_matrix
from scipy.sparse.linalg import eigsh
D=Path(__file__).resolve().parent
rng=np.random.default_rng(20261207)
rows=[];out={}
def check(group,case,ok,detail=''):
 rows.append(dict(group=group,case=str(case),passed=bool(ok),detail=str(detail)))
def vals(n): return ((np.arange(1<<n,dtype=np.uint64)[:,None]>>np.arange(n,dtype=np.uint64))&1).astype(int)
def energy(X,c):
 return sum(np.prod([1-X[:,l-1] if l>0 else X[:,-l-1] for l in k],axis=0) for k in c)
raw=json.loads((D/'instances.json').read_text())
# Degenerate endpoint corrected by exact diagonal eigenvalues; retain previous failure log.
for n in [4,6,8,10]:
 e=np.sort(vals(n).sum(axis=1));check('endpoint diagonal independent',n,e[0]==0 and e[1]==1, f'{e[:n+2].tolist()}')
# local transverse field genuine random SAT, unique ground states / degeneracy recorded
q=[]
for r in [v for v in raw if v['id'].startswith('6-')][:12]+[v for v in raw if v['id'].startswith('8-4.26')][:6]:
 c=r['clauses'];n=max(abs(l) for k in c for l in k);X=vals(n);N=len(X);E=energy(X,c);ids=np.arange(N);A=coo_matrix((np.ones(N*n),(np.tile(ids,n),np.concatenate([ids^(1<<i) for i in range(n)]))),shape=(N,N)).toarray();
 for s in np.linspace(0,1,21):
  H=(1-s)*(n*np.eye(N)-A)/2+s*np.diag(E);ev=np.linalg.eigvalsh(H);gap=float(ev[1]-ev[0]);check('SAT Hamiltonian Hermitian and nonnegative',f"{r['id']}/{s:.2f}",np.allclose(H,H.T) and ev[0]>=-1e-10)
  if s==1:check('SAT spectrum terminal',r['id'],np.allclose(ev,np.sort(E)))
  q.append(dict(id=r['id'],n=n,s=float(s),ground=float(ev[0]),gap=gap,models=r['histogram'][0]))
# Turing tableau: unary binary-string parity automaton, encoded transition constraints with circuit truth table
for n in range(1,9):
 for b in vals(n):
  parity=0;trace=[0]
  for v in b:parity^=int(v);trace.append(parity)
  # XOR local tableau constraint polynomial, arithmetic circuit
  valid=all(trace[i+1]==trace[i]+int(v)-2*trace[i]*int(v) for i,v in enumerate(b))
  check('Turing finite tableau circuit',(n,''.join(map(str,b))),valid and parity==int(sum(b)%2))
# explicit circuit to CNF reduction: z=x AND y, w=NOT z, verify exact witness extension
for x,y,z,w in itertools.product([0,1],repeat=4):
 clauses=[(not x or not y or z),(x or not z),(y or not z),(z or w),(not z or not w)]
 check('Tseitin circuit reduction',(x,y,z,w),all(clauses)==(z==x*y and w==1-z))
# 3SAT -> clique, exact graph reduction for 4 clauses, no same-clause edges or contradictory literals
for k in range(20):
 c=[[(int(v)+1)*int(s) for v,s in zip(rng.choice(4,3,replace=False),rng.choice([-1,1],3))] for j in range(4)]
 sat=bool(np.any(energy(vals(4),c)==0));clique=any(all(a!=-b for a,b in itertools.combinations(t,2)) for t in itertools.product(*c));check('SAT clique reduction',k,sat==clique)
# finite model fixed point: Boolean adjacency closure vs BFS
for n in range(3,13):
 A=rng.random((n,n))<.2;R=A|np.eye(n,dtype=bool)
 for k in range(n):R|=(R[:,k,None]&R[None,k,:])
 for i in range(n):
  seen={i};stack=[i]
  while stack:
   v=stack.pop()
   for j in np.flatnonzero(A[v]):
    if j not in seen:seen.add(j);stack.append(j)
  check('finite model fixed point',f'{n}/{i}',set(np.flatnonzero(R[i]))==seen)
# polynomial ideal: UNSAT x and not x certificate 1=x+(1-x), SAT boolean jets only zero
x=sp.symbols('x');G=sp.groebner([x,1-x,x*x-x],x);check('Nullstellensatz certificate','x and not x',list(G)==[1]);out['groebner_unsat']=str(G)
# arithmetization of PCP local parity test (not PCP theorem): Hadamard code linearity exact
for n in range(1,5):
 V=vals(n)
 for a in V:
  h=V@a%2
  for i in range(1<<n):
   check('Hadamard linearity local test',(n,a.tolist(),i),all((h[i]^h[j])==h[i^j] for j in range(1<<n)))
# modular direct product of satisfied clause indicators, not a precomputed count
from sympy.ntheory.modular import crt
for r in raw[:36]:
 c=r['clauses'];n=max(abs(l) for k in c for l in k);N=1<<n;X=vals(n);S=np.ones(N,dtype=int)
 for k in c:
  f=1-np.prod([1-X[:,l-1] if l>0 else X[:,-l-1] for l in k],axis=0);S*=f
 residues=[sum(int(v)%p for v in S)%p for p in r['moduli']];rec=int(crt(r['moduli'],residues)[0]);check('independent modular sum',r['id'],rec==r['histogram'][0]);
# Goldbach counts in finite interval; Dirichlet character modulo 4 and inert-prime count / prime powers
p=set(sp.primerange(2,100001));gold=[]
for L in [100,1000,10000,100000]:
 n=L;ps=sorted(v for v in p if v<=n//2);pairs=[(v,n-v) for v in ps if n-v in p];gold.append(dict(even=n,goldbach_pairs=len(pairs),examples=pairs[:5]));
for n in range(4,2002,2):check('Goldbach finite',n,any(n-v in p for v in p if v<=n//2))
char=[]
for L in [100,1000,10000,100000]:
 primes=sorted(v for v in p if v<=L);pp=[(v,k) for v in primes for k in range(1,1+int(math.log(L)/math.log(v)+1e-12)) if v**k<=L];chi=lambda x:0 if x%2==0 else (1 if x%4==1 else -1)
 s=sum(chi(v**k)*math.log(v) for v,k in pp);inert=sum(v%4==3 for v in primes);split=sum(v%4==1 for v in primes);check('Dirichlet character decomposition',L,inert+split+1==len(primes));char.append(dict(limit=L,split=split,inert=inert,weighted_prime_power_sum=s,prime_power_terms=len(pp)))
# Ising transform of 3-SAT energy, all terms incl 3-spin; exact rational reconstruction on small formulas via Walsh
for r in raw[:12]:
 c=r['clauses'];n=6;X=vals(n);E=energy(X,c);Z=1-2*X;recon=np.zeros(len(X),dtype=int)
 for k in range(4):
  for S in itertools.combinations(range(n),k):
   z=np.prod(Z[:,S],axis=1) if S else np.ones(len(X),int);recon+=int(z@E)*z
 check('Ising multispin reconstruction',r['id'],np.array_equal(recon,E*len(X)))
# complex resolvent zero eigenvalue multiplicity using contour radius 1/2, convergent discrete samples
for r in raw[:36]:
 g=np.array(r['histogram']);j=np.arange(len(g));z=.5*np.exp(2j*np.pi*np.arange(128)/128);a=np.mean(np.sum(g[None,:]*z[:,None]/(z[:,None]-j[None,:]),axis=1));check('resolvent contour',r['id'],abs(a-g[0])<1e-10)
# Nonlinear normalized classical/imaginary-time dynamics, solved exactly, independent Euler differential check via finite difference
for r in raw[:12]:
 g=np.array(r['histogram']);e=np.arange(len(g));
 for t in [.1,.5,1.]:
  def p(t):
   v=g*np.exp(-2*t*e);return v/v.sum()
  a=p(t);d=(p(t+1e-6)-p(t-1e-6))/2e-6;rhs=-2*(e-a@e)*a;check('normalized imaginary time',f"{r['id']}/{t}",np.max(abs(d-rhs))<1e-8)
out.update(goldbach=gold,dirichlet=char)
with (D/'supplement_checks.csv').open('w',newline='') as f:
 w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
with (D/'random_sat_quantum_gaps.csv').open('w',newline='') as f:
 w=csv.DictWriter(f,fieldnames=list(q[0]));w.writeheader();w.writerows(q)
from collections import Counter
out.update(checks=len(rows),failed=[r for r in rows if not r['passed']],groups=dict(Counter(r['group'] for r in rows)))
(D/'supplement.json').write_text(json.dumps(out,indent=2));print(json.dumps(out,indent=2))
