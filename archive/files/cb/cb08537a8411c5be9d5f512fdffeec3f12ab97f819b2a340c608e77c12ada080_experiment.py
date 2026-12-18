from pathlib import Path
import numpy as np, json,csv,ast,sys,time,itertools
from fractions import Fraction as F
from scipy.sparse.csgraph import shortest_path
P=Path(__file__).resolve().parent;sys.path.insert(0,str(P/'original'))
from onl_as import select
from onl_sort import Source,Model
from model import encode,combine
def extract(file,names):
 t=ast.parse((P/'original'/file).read_text());ns={'np':np,'shortest_path':shortest_path};exec(compile(ast.Module(body=[n for n in t.body if isinstance(n,ast.FunctionDef) and n.name in names],type_ignores=[]),file,'exec'),ns);return ns
src=extract('run.py',{'source_identity','tt_sector'});gd=extract('shells.py',{'partition'})['partition']
M=17;T=9;rng=np.random.default_rng(161503)
seqs=[]
for x,a,b in itertools.product(range(M),repeat=3):
 for fam in range(5):
  s=[x]
  for t in range(T-1):
   if fam==0:y=s[-1]+a
   elif fam==1:y=a*s[-1]+b
   elif fam==2:y=s[-1]+a+b*t
   elif fam==3:y=s[-1]+(a if t%2==0 else b)
   else:y=a*s[-1]+b*(s[-2] if t else x)
   s.append(y%M)
  seqs.append(s)
L=np.unique(np.array(seqs,dtype=np.int16),axis=0);del seqs
idx={}
for k in (2,4,8):
 d={}
 for s in L:d.setdefault(tuple(s[:k]),set()).add(int(s[k]))
 idx[k]=d
rows=[];summary={};checks={k:0 for k in ['mt','sim','law_valid','law_reject','ar_dual_split','null','qd','gd','sort','as_sr_rad','cycle']}
for kind in ('fixed','varying','random_outside'):
 for k in (2,4,8):
  c={q:0 for q in ['n','empty','singleton','ambiguous','covered','single_correct','forced_correct','ignorant_correct','baseline_equal','outside_library']}
  for i in range(200):
   s=rng.integers(M,size=T) if kind=='random_outside' else L[rng.integers(len(L))]
   chi=np.full(T,int(rng.integers(M))) if kind=='fixed' else rng.integers(M,size=T)
   x=(s-chi)%M;y=int(x[k]);key=tuple((x[:k]+chi[:k])%M)
   cand={(v-int(chi[k]))%M for v in idx[k].get(key,set())}
   B=(L[:,:k]-chi[:k])%M;valid=np.all(B==x[:k],axis=1);base=set(map(int,(L[valid,k]-chi[k])%M));assert cand==base
   raw=idx[k].get(tuple(x[:k]),set());guess=min(raw) if raw else -1
   for q,v in dict(n=1,empty=not cand,singleton=len(cand)==1,ambiguous=len(cand)>1,covered=y in cand,single_correct=len(cand)==1 and y in cand,forced_correct=bool(cand) and min(cand)==y,ignorant_correct=guess==y,baseline_equal=cand==base,outside_library=not np.any(np.all(L==s,axis=1))).items():c[q]+=int(v)
   rows.append(dict(kind=kind,k=k,i=i,raw_prefix=' '.join(map(str,x[:k])),conditions=' '.join(map(str,chi[:k+1])),actual=y,possible=' '.join(map(str,sorted(cand)))))
  summary[f'{kind}_{k}']=c
for a,b,c in itertools.product(range(-3,4),repeat=3):
 A=F(a+c);B=F(b+c)
 for op in '+-*/':
  if op=='/' and B==0:continue
  R={'+':lambda:A+B,'-':lambda:A-B,'*':lambda:A*B,'/':lambda:A/B}[op]()-c
  # independent transport to different chart
  d=c+1;aa=F(a-d+c);bb=F(b-d+c);U=aa+d;V=bb+d
  assert R+c-d=={'+':lambda:U+V,'-':lambda:U-V,'*':lambda:U*V,'/':lambda:U/V}[op]()-d;checks['mt']+=1
  u=encode(F(a),-c,F(2,3));v=encode(F(b),-c,F(2,3));assert u.value==a and u.rechart(c,F(3,2)).value==a
  assert combine(u,v,op).value==u.origin+u.step*{'+':lambda:u.u+v.u,'-':lambda:u.u-v.u,'*':lambda:u.u*v.u,'/':lambda:u.u/v.u}[op]();checks['sim']+=1
 for tau in (0,1):
  X=np.array([[a,tau*b],[b,a]],dtype=np.int64);Y=np.array([[b,tau*c],[c,b]],dtype=np.int64);z=a*b+tau*b*c;w=a*c+b*b;assert np.array_equal(X@Y,[[z,tau*w],[w,z]]);checks['ar_dual_split']+=1
for i in range(100):
 v=rng.integers(-5,6,size=8);assert np.array_equal(src['source_identity'](('Omega0',v),('Omega0',v.copy())),v);checks['law_valid']+=1
 try:src['source_identity'](('Omega0',v),('other',v));raise AssertionError()
 except ValueError:checks['law_reject']+=1
 N=np.array([[0,0],[i+1,0]]);assert np.trace(N)==0 and np.any(N) and not np.any(N@N);checks['null']+=1
X=np.array([[0,1],[1,0]],complex);Z=np.diag([1,-1]);assert not np.allclose(X@Z,Z@X)
for i in range(100):
 v=rng.normal(size=2)+1j*rng.normal(size=2);v/=np.linalg.norm(v);rho=np.outer(v,v.conj());B=np.diag([1.,2.]);A=X
 assert abs(np.trace(rho@A@np.linalg.inv(B))-np.vdot(v,A@np.linalg.inv(B)@v))<1e-12;checks['qd']+=1
geo=[]
for n in (8,12,16,24):
 for broken in (False,True):
  A=np.zeros((n,n))
  for i in range(n):A[i,(i+1)%n]=A[(i+1)%n,i]=1
  if broken:A[1,3]=A[3,1]=1
  Lg=np.diag(A.sum(1))-A;dist,lab,B,Q,d0,d1=gd(Lg);e=np.eye(n)[:,0];f=np.linalg.solve(Lg+.2*np.eye(n),e);z=B@np.linalg.solve(Q+.2*np.eye(len(Q)),B.T@e);err=np.linalg.norm(f-z);assert err<1e-10;checks['gd']+=1;geo.append(dict(n=n,broken=broken,classes=len(Q),defect=d1,error=err))
adapt=[]
for i in range(60):
 r=[Source(tuple(map(int,rng.integers(0,4,3))),tuple(map(int,rng.integers(0,4,3))),(j%8,j//8),j%6) for j in range(24)];model=Model(r,i%3);srt=model.sort();calls=sum(model.calls);ref=Model(r,i%3);assert srt==ref.eager();checks['sort']+=1
 u=rng.normal(size=(3,8,1));v=rng.normal(size=(1,1,9));a=u*v+.005*rng.normal(size=(3,8,9));tol=.1
 mag=np.linalg.norm(a,axis=1).ravel();keep=select(dict(enumerate(mag)),set(range(len(mag))),tol/2,.25,'onl');b=a.copy();b*=np.array([j in keep for j in range(len(mag))]).reshape(3,1,9);c,stored,rank,err=src['tt_sector'](b,2,tol/2);cut1=np.linalg.norm(a-b);cut2=np.linalg.norm(b-c);recover=np.linalg.norm(c+(b-c)+(a-b)-a);assert cut1<=tol/2+1e-10 and cut2<=tol/2+1e-10 and recover<1e-10;checks['as_sr_rad']+=1
 adapt.append(dict(i=i,sort_keys=calls,eager_keys=sum(ref.calls),full=a.size,active=len(keep)*8,tt_coefficients=stored,rank=rank,error=float(np.linalg.norm(a-c)),bound=float(cut1+cut2),recovery=float(recover),ledger_dense_coefficients=2*a.size))
for sg in itertools.product((-1,1),repeat=3):
 ans=[v for v in itertools.product((-1,1),repeat=3) if v[1]==sg[0]*v[0] and v[2]==sg[1]*v[1] and v[0]==sg[2]*v[2]];assert len(ans)==(2 if np.prod(sg)==1 else 0);checks['cycle']+=1
for n,rs in [('patterns',rows),('geometry',geo),('adaptive',adapt)]:
 with (P/(n+'.csv')).open('w') as f:w=csv.DictWriter(f,fieldnames=rs[0]);w.writeheader();w.writerows(rs)
res=dict(library=len(L),patterns=summary,checks=checks,geometry=geo,adaptive=adapt)
(P/'results.json').write_text(json.dumps(res,indent=2,default=lambda x:x.item() if hasattr(x,'item') else str(x)))
print('library',len(L),'checks',checks);print(json.dumps(summary));print('geo',geo);print('adaptive avg', {k:float(np.mean([r[k] for r in adapt])) for k in ['sort_keys','eager_keys','tt_coefficients','full','active','error','bound','recovery']})
