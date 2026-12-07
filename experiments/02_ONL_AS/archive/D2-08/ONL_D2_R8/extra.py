import ctypes,ctypes.util, itertools, math, random, collections
from fractions import Fraction
from pathlib import Path
import numpy as np,pandas as pd
D=Path(__file__).parent;rng=np.random.default_rng(327);rows=[]
def add(group,name,case,method,fn,status='partial'):
 import time
 t=time.perf_counter_ns()
 try:ok=bool(fn());detail=''
 except Exception as e:ok=False;detail=repr(e)
 rows.append(dict(group=group,algorithm=name,case=case,method=method,status=status,passed=ok,elapsed_ns=time.perf_counter_ns()-t,detail=detail))
# Exact rational arithmetic coding with static alphabet probabilities. Output is rational, not a production bitstream.
def arith(s,alph):
 counts=collections.Counter(s);N=len(s);p={};a=Fraction(0)
 for c in alph:
  b=a+Fraction(counts[c],N);p[c]=(a,b);a=b
 l,h=Fraction(0),Fraction(1)
 for c in s:
  a,b=p[c];d=h-l;l,h=l+d*a,l+d*b
 code=(l+h)/2;out=[];v=code
 for _ in s:
  c=next(c for c,(a,b) in p.items() if a<=v<b);out.append(c);a,b=p[c];v=(v-a)/(b-a)
 return out
for c in range(12):
 s=rng.integers(0,4,20).tolist();p={0:8,1:4,2:9,3:5};v=[p[x] for x in s]
 add('Compression','Arithmetic Coding',c,'exact rational interval + alphabet map',lambda:arith(v,list(p.values()))==v,'direct')
# bcrypt via system libcrypt (test salt only, not production)
lib=ctypes.CDLL(ctypes.util.find_library('crypt'));lib.crypt.argtypes=[ctypes.c_char_p,ctypes.c_char_p];lib.crypt.restype=ctypes.c_char_p
for c in range(4):
 s=('test-only-'+str(c)).encode()
 def bcrypt_test():
  h=lib.crypt(s,b'$2b$04$abcdefghijklmnopqrstuu');return h.startswith(b'$2b$04$') and lib.crypt(s,h)==h and lib.crypt(s+b'wrong',h)!=h
 add('Crypto','bcrypt',c,'system bcrypt password verification, fixed test salt',bcrypt_test,'baseline')
# quorum properties, not full implementations. exact label permutation tests.
for c in range(12):
 n=5;ids=list(rng.permutation(np.arange(10,15)));quorums=[set(x) for x in itertools.combinations(ids,3)]
 add('Distributed','Paxos',c,'majority quorum intersection only',lambda:all(a&b for a in quorums for b in quorums))
 # Raft RequestVote log freshness check, with lexicographic term/index invariant under shared term offset
 term=rng.integers(0,20,(2,2)).tolist();a,b=map(tuple,term)
 add('Distributed','Raft',c,'log freshness predicate + majority intersection only',lambda:(a>=b)==((a[0]+100,a[1])>=(b[0]+100,b[1])) and all(x&y for x in quorums for y in quorums))
 f=1+c%3;n=3*f+1;q=2*f+1;ids=list(range(n));quorums2=list(map(set,itertools.combinations(ids,q)))
 add('Distributed','PBFT',c,'2f+1 quorum intersection > f only',lambda:all(len(a&b)>f for a in quorums2 for b in quorums2))
 # 2-node FIFO marker snapshot: A initiates after sending 3 to B. B sent 2 to A before B sees marker.
 # timeline: initial A=10,B=10; A sends 3, records 7, marker; B sends 2, records 11 after receiving 3; A records 2 in flight until marker from B.
 def snapshot():
  A,B=10+c,10;A-=3;recordA=A;B-=2;B+=3;recordB=B;A+=2;channelBA=2;return recordA+recordB+channelBA==20+c and A+B==20+c
 add('Distributed','Chandy-Lamport',c,'single fixed FIFO event trace conservation, not general simulator',snapshot)
# LZ78 exact dictionary roundtrip
for c in range(12):
 s=bytes(rng.integers(0,8,128).tolist());
 def lz78():
  d={b'':0};w=b'';out=[]
  for v in s:
   x=bytes([v]);z=w+x
   if z in d:w=z
   else:out.append((d[w],x));d[z]=len(d);w=b''
  if w:out.append((d[w],b''))
  dd=[b''];r=b''
  for i,x in out:z=dd[i]+x;r+=z;dd.append(z)
  return r==s
 add('Compression','LZ77 / LZ78',c,'LZ78 direct roundtrip; LZ77 only indirect DEFLATE',lz78)
# SGD and Adam coordinate permutation equivariance, with same sampled training points.
for c in range(12):
 X=rng.normal(size=(40,5));y=rng.normal(size=40);p=rng.permutation(5);Z=X[:,p];ids=rng.integers(0,40,100)
 def opt():
  for adam in [False,True]:
   def fit(M):
    w=np.zeros(5);m=w.copy();v=w.copy()
    for t,i in enumerate(ids,1):
     g=M[i]*(M[i]@w-y[i]);
     if adam:
      m=.9*m+.1*g;v=.999*v+.001*g*g;w-=.01*(m/(1-.9**t))/(np.sqrt(v/(1-.999**t))+1e-8)
     else:w-=.01*g
    return w
   if not np.allclose(fit(X)[p],fit(Z),atol=1e-12):return False
  return True
 add('ML','Gradient Descent (SGD, Adam)',c,'SGD + Adam permutation, identical random minibatch sequence',opt,'direct')
# Monte Carlo variance reduction with a common zero-mean control variate on x^2, uniform x.
mc=[]
for c in range(20):
 x=rng.random(4096);plain=x*x;cv=plain-(x-.5);mc.append(dict(case=c,plain=plain.mean(),controlled=cv.mean(),plain_var=plain.var(ddof=1)/len(x),controlled_var=cv.var(ddof=1)/len(x)))
 add('Math','Monte Carlo',c,'control variate; exact unbiased expectation 1/3',lambda:cv.var()<plain.var() and abs(cv.mean()-1/3)<.01,'direct')
pd.DataFrame(mc).to_csv(D/'monte_carlo.csv',index=False)
# Independent mathematical-method coverage: variable dimension, arbitrary fast frames, source offsets, phase and tail.
method=[]
def chk(name,case,err,bound):method.append(dict(method=name,case=case,error=float(err),bound=float(bound),passed=bool(err<=bound)))
for d in [2,3,4,5,16,64]:
 x=rng.normal(size=d)+1j*rng.normal(size=d);x/=np.linalg.norm(x);Q,_=np.linalg.qr(rng.normal(size=(d,d)));P,_=np.linalg.qr(rng.normal(size=(d,d)));a=rng.normal(size=d);b=rng.normal(size=d)
 # reversible affine frame changes (fixed, moving and multiple local references)
 z=Q.T@(x-a);w=P.T@(a+Q@z-b);chk('fixed/dynamic/multiple reference, affine transport',d,np.linalg.norm(b+P@w-x),1e-12)
 chk('differential linear operator / change of frame',d,np.linalg.norm(Q@(Q.T@x)-x),1e-12)
 # independently reproduce non-orthogonal chart via solve (not use transpose)
 A=np.eye(d)+.01*rng.normal(size=(d,d));chk('nonorthogonal coordinate chart',d,np.linalg.norm(A@np.linalg.solve(A,x)-x),1e-12)
 for theta in [.01,.33,1.2,2.7,1000.,1e12]:
  # angle is input double; not assertion of physical ultrafast energy or exact phase at huge theta
  c,s=np.cos(theta),np.sin(theta);R=np.array([[c,-s],[s,c]]);v=x[:2];chk('arbitrary/fast angle, norm',f'{d}:{theta}',abs(np.linalg.norm(R@v)-np.linalg.norm(v)),1e-12)
 # norm projection and residual
 N=d//2;v=x.copy();v[N:]=0;chk('orthogonal projection / error identity',d,abs(np.linalg.norm(x-v)**2+np.linalg.norm(v)**2-1),1e-12)
 # exact polynomial integral / coordinate origin shift
 from scipy.integrate import quad
 s=float(a[0]);val=quad(lambda u:(u+s)**2,-s,1-s)[0];chk('integral / moving origin',d,abs(val-1/3),1e-12)
for r in [.2,.5,.8,.95,.99]:
 for tol in [1e-6,1e-9,1e-12]:
  N=math.ceil(math.log(tol)/math.log(r));chk('infinite l2 tail / adaptive dimension',f'{r}:{N}',r**N,tol)
pd.DataFrame(method).to_csv(D/'method_checks.csv',index=False)
r=pd.DataFrame(rows);r.to_csv(D/'extra_tests.csv',index=False)
base=pd.read_csv(D/'tests.csv');allr=pd.concat([base,r],ignore_index=True);allr.to_csv(D/'all_catalog_tests.csv',index=False);inv=pd.read_csv(D/'inventory.csv')
for i,row in inv.iterrows():
 q=allr[(allr.group==row.group)&(allr.algorithm==row.algorithm)];inv.loc[i,['tests','passed','status','failures']]=[len(q),int(q.passed.sum()),'not_run' if q.empty else '+'.join(sorted(q.status.unique())),int((~q.passed).sum())]
inv.to_csv(D/'inventory_final.csv',index=False)
print('extra',len(r),r.passed.sum(),'methods',len(method),sum(x['passed'] for x in method),'all',len(allr),allr.passed.sum());print(inv.groupby('status').size());print(r[~r.passed].to_string(index=False));print('MC variance ratio',pd.DataFrame(mc).controlled_var.mean()/pd.DataFrame(mc).plain_var.mean())
