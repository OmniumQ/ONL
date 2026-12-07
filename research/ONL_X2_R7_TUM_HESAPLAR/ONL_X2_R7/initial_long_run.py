from pathlib import Path
import numpy as np, sympy as sy, math, csv, json, time, itertools
from scipy.linalg import block_diag
from collections import defaultdict
import r2_model as r2
from wfa import WA, norm_infty, stable, inner_sum, exact_zero, diff
D=Path(__file__).parent; rng=np.random.default_rng(20261207); N=3

def save(name,rows):
 with (D/name).open('w',newline='') as f:
  w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)

def reach(a,Ms):
 rows=[];words=[]; q=[(a,())]
 while q:
  v,w=q.pop(0)
  if sy.Matrix.vstack(*(rows+[v])).rank()>len(rows):
   rows.append(v);words.append(w);q.extend((v@M,w+(i,)) for i,M in enumerate(Ms))
 return sy.Matrix.vstack(*rows) if rows else sy.zeros(0,a.cols),words

def exact_min(a,M,b):
 R,U=reach(a,M); O,V=reach(b.T,[A.T for A in M]); O=O.T
 H=R*O; _,J=H.rref(); _,I=H.T.rref(); r=len(J)
 if not r: return sy.zeros(1,0),[sy.zeros(0,0) for _ in M],sy.zeros(0,1),R.rows,O.cols,0
 X=R[list(I),:];Y=O[:,list(J)];K=X*Y;Ki=K.inv()
 return a*Y,[Ki*X*A*Y for A in M],Ki*X*b,R.rows,O.cols,r
rows=[]
for d in [2,3,4,5]:
 for case in range(3):
  Ms=[sy.Matrix(rng.integers(-2,3,(d,d)).tolist())/10 for _ in range(3)];a=sy.Matrix([rng.integers(-2,3,d).tolist()]);b=sy.Matrix(rng.integers(-2,3,d).tolist())
  # duplicate series, one reachable but unobservable block, one observable but unreachable
  A=[sy.diag(M,M,sy.Rational(1,5),sy.Rational(1,7)) for M in Ms]; aa=a.row_join(a).row_join(sy.Matrix([[1,0]]));bb=(b/2).col_join(b/2).col_join(sy.Matrix([0,1]));
  ar,Mr,br,nr,no,k=exact_min(aa,A,bb)
  # exact equivalence via closure (difference with reduced representation)
  F=aa.row_join(-ar);G=[sy.diag(x,y) for x,y in zip(A,Mr)];B=bb.col_join(br); R,_=reach(F,G);assert R*B==sy.zeros(R.rows,1)
  rows.append(dict(input=aa.cols,reach=nr,observable=no,hankel_rank=k,case=case,equivalent=True))
save('exact_min.csv',rows)
# Gramian balanced truncation with independently evaluated behavioural norm.
def gr(f,obs=False):
 M=f.M;d=f.d
 if obs: M=M.conj().transpose(0,2,1);b=f.a.conj()
 else:b=f.b
 K=sum(np.kron(A.conj(),A) for A in M);Z=np.linalg.solve(np.eye(d*d)-K,np.outer(b,b.conj()).reshape(-1,order='F')).reshape(d,d,order='F');return (Z+Z.conj().T)/2

def root(A):
 l,V=np.linalg.eigh(A);return (V*np.sqrt(np.maximum(l,0)))@V.conj().T

def balanced(f):
 X=root(gr(f));Y=root(gr(f,True)); U,s,Vh=np.linalg.svd(Y@X); S=X@Vh.conj().T@np.diag(1/np.sqrt(s)); Si=np.diag(1/np.sqrt(s))@U.conj().T@Y
 return WA(f.a@S,[Si@A@S for A in f.M],Si@f.b),s

def rho(f):return float(max(abs(np.linalg.eigvals(sum(np.kron(A.conj(),A) for A in f.M)))))
rows=[]; selected=[]
for d in [3,4,5,6]:
 for case in range(3):
  f=stable(d); fb,s=balanced(f)
  assert abs(norm_infty(fb)[0]-1)<1e-9
  cs=[]
  for k in range(1,d+1):
   g=WA(fb.a[:k],fb.M[:,:k,:k],fb.b[:k]); R=f.add(g.scale(-1)); rad=rho(R)
   assert rad<1
   e2,lin=norm_infty(R);err=math.sqrt(max(0,e2));ef=math.sqrt(max(0,inner_sum(R,R,12).real));
   # Hankel spectral tail lower bound is NOT behavioural norm lower bound. use fixed length cut instead.
   words=[w for w in itertools.product(range(N),repeat=2)]; M=np.array([[f.val(u+v) for v in words] for u in words]);sv=np.linalg.svd(M,compute_uv=False); lower=np.linalg.norm(sv[k:]);assert ef+2e-7>=lower and err+2e-7>=ef, (d,case,k,err,ef,lower)
   rows.append(dict(d=d,case=case,k=k,rho=rad,error=err,finite12=ef,lower_degree4=lower,hankel_sigma_next=s[k] if k<d else 0,solve_residual=lin)); cs.append((k,err))
  for eta in [.1,.03,.01]:
   k=next(k for k,e in cs if e<=eta); selected.append(dict(d=d,case=case,tol=eta,selected=k,error=cs[k-1][1]))
save('approx_min.csv',rows);save('selected.csv',selected)
# Dynamic R2 target on sparse words. All four methods: same full nonlinear target, RK2 step,
# same projection loss budget; classic uses fixed sector, L uses linear predictor, NL uses full predictor,
# B exact one-step cardinality+switch penalty over actual predictor. No complete word vector in sparse solver.
def add(*pairs):
 o=defaultdict(complex)
 for c,x in pairs:
  for w,z in x.items():o[w]+=c*z
 return {w:z for w,z in o.items() if z!=0}
def norm(x):return math.sqrt(sum(abs(z)**2 for z in x.values()))
def T(x,u,v):return {u+w[len(v):]:z for w,z in x.items() if w[:len(v)]==v}
def h(x,c):return add(*[(a,T(x,w,())) for w,a in c],*[(np.conj(a),T(x,(),w)) for w,a in c])
def H(t,x,f):
 A=h(x,r2.xcoef);B=h(x,r2.ycoef); com=add((1,h(B,r2.xcoef)),(-1,h(A,r2.ycoef)))
 terms=[(1,{w:sum(i+1 for i in w)*z for w,z in x.items()}),(1,h(x,r2.a0)),(1j*r2.gamma,com),(math.cos(7*t),h(x,r2.ac)),(math.sin(7*t),h(x,r2.as_))]
 if f:terms += [(math.cos(f*t),h(x,r2.bf)),(math.sin(f*t),h(x,r2.cf))]
 return add(*terms)
def nl(x):return {w:r2.g*abs(z)**2/(1+abs(z)**2)*z for w,z in x.items()}
def rhs(t,x,f,nonlinear=True):return add((-1j,H(t,x,f)),(-1j,nl(x) if nonlinear else {}))
def step(t,x,f,hstep,nonlinear=True):
 v=rhs(t,x,f,nonlinear);m=add((1,x),(hstep/2,v));return add((1,x),(hstep,rhs(t+hstep/2,m,f,nonlinear)))
def choose(z,old,score,budget,mode):
 # exact sorted search for B over old/new group counts. mandatory vacuum retained (ONL convention).
 keys=set(z)|set(old)|{()}; scores={w:abs(z.get(w,0))**2 for w in keys}; total=sum(scores.values());
 if mode!='B':
  order=sorted(keys,key=lambda w:(-abs(score.get(w,0)),w));S=set();mass=0.
  for w in order:
   if total-mass<=budget**2:break
   S.add(w);mass+=scores[w]
  return S,len(order)
 old=set(old); base={()};groups=[sorted((keys&old)-base,key=lambda w:(-scores[w],w)),sorted(keys-old-base,key=lambda w:(-scores[w],w))]; p=[np.r_[0,np.cumsum([scores[w] for w in g])] for g in groups];target=max(0,total-scores[()]-budget**2);best=None;checks=0
 for a,v in enumerate(p[0]):
  b=int(np.searchsorted(p[1],target-v-1e-16,side='left'));checks+=1
  if b>=len(p[1]):continue
  S=base|set(groups[0][:a])|set(groups[1][:b]);cost=len(S)+.25*len(S^old)
  key=(cost,len(S),a,b)
  if best is None or key<best[0]:best=(key,S)
 return (best[1] if best else keys),checks

def certificate(t,x,z,f,hstep):
 v=add((1/hstep,z),(-1/hstep,x));m=add((.5,x),(.5,z));tm=t+hstep/2; R=add((1j,v),(-1,H(tm,m,f)),(-1,nl(m)))
 Mp=7*(r2.cb(r2.ac)+r2.cb(r2.as_))+f*(r2.cb(r2.bf)+r2.cb(r2.cf));K=norm(H(tm,v,f))+r2.L*norm(v)+Mp*(norm(m)+hstep/2*norm(v));return hstep*norm(R)+hstep*hstep*K/4

def hankel_info(x):
 # finite word series: full Hankel has nonzero rows/cols only at support prefixes/suffixes.
 U=sorted({w[:i] for w in x for i in range(len(w)+1)});V=sorted({w[i:] for w in x for i in range(len(w)+1)});idx={w:i for i,w in enumerate(U)};jdx={w:i for i,w in enumerate(V)};A=np.zeros((len(U),len(V)),complex)
 for w,z in x.items():
  for i in range(len(w)+1):A[idx[w[:i]],jdx[w[i:]]]=z
 s=np.linalg.svd(A,compute_uv=False);return len(U),len(V),int(np.sum(s>1e-12*(s[0] if len(s) else 1)))
rows=[];trace=[]
for f in [0,20,80]:
 ref,_=r2.ref('full',7,f)
 for budget in [5e-5,2e-4]:
  for mode in ['classic','L','NL','B']:
   t0=time.perf_counter();x={():1.+0j};S={()};acc=jump=0.;peak=0;work=0;changes=0;trials=0;maxsupport=0;hstep=.005
   for j in range(80):
    t=j*hstep;z=step(t,x,f,hstep);maxsupport=max(maxsupport,len(z));acc+=certificate(t,x,z,f,hstep)
    if mode=='classic': P={w for w in r2.basis('full',3,3 if budget==5e-5 else 2)};ncheck=1
    else:P,ncheck=choose(z,S,step(t,x,f,hstep,False) if mode=='L' else z,budget,mode)
    loss=norm({w:a for w,a in z.items() if w not in P});jump+=loss;new={w:a for w,a in z.items() if w in P};
    if mode!='classic':assert loss<=budget+1e-9
    changes+=len(P^S);work+=len(P);peak=max(peak,len(P));trials+=ncheck;x=new;S=P
    if j in [19,39,59,79]:
     nr,nc,rank=hankel_info(x);trace.append(dict(freq=f,budget=budget,mode=mode,step=j+1,active=len(P),trie=nr,suffix=nc,hankel_numerical_rank=rank,cumulative_jump=jump))
   bound=math.exp(r2.L*.4)*(acc+jump);err=r2.dist(x,ref);assert err<=bound+1e-9
   rows.append(dict(freq=f,budget=budget,mode=mode,error=err,bound=bound,residual=acc,jump=jump,active_peak=peak,active_steps=work,switches=changes,search_checks=trials,predictor_peak=maxsupport,seconds=time.perf_counter()-t0,final_hankel_rank=rank,final_trie=nr))
save('dynamic.csv',rows);save('dynamic_trace.csv',trace)
# ONL angular chart: unitary per-word phase (arbitrary angles), transforms operators covariantly.
checks=[]
for theta in [0.,math.pi/2,math.pi,0.731,37.,300.]:
 x={w:complex(*rng.normal(size=2)) for w in r2.basis('full',3,2)};x={w:z/norm(x) for w,z in x.items()}; U=lambda z,th:{w:np.exp(-1j*th*sum(i+1 for i in w))*a for w,a in z.items()};y=U(x,theta); back=U(y,-theta); checks.append(dict(theta=theta,norm_difference=abs(norm(x)-norm(y)),roundtrip=norm(add((1,x),(-1,back))),nonlinear_covariance=norm(add((1,nl(y)),(-1,U(nl(x),theta))))))
 assert max(checks[-1][k] for k in ['norm_difference','roundtrip','nonlinear_covariance'])<1e-12
save('angular.csv',checks)
print(json.dumps(dict(exact=12,approx=len(list(csv.DictReader(open(D/'approx_min.csv')))),selected=len(selected),dynamic=len(rows),angular=len(checks)),indent=2))
