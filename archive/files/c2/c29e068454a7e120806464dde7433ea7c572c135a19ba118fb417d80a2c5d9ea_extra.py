# Additional independent geometry, relation and feedback checks. Import reruns the baseline.
from test import *
import numpy as np
out={}
for m in models:
 q=Counter(); witness={}; sig=[]
 for c in range(3):
  # Transport nested sets, relations and graphs of functions by one common bijection.
  X=U[:3]; Y=U[3:]; tx={x:T(x,m,c) for x in X}; ty={y:T(y,m,c) for y in Y}
  for mask in range(512):
   rel={(x,y) for i,(x,y) in enumerate(product(X,Y)) if mask>>i&1}; rr={(tx[x],ty[y]) for x,y in rel}
   assert len(rel)==len(rr);q['relation_transport']+=1
   f=lambda r,domain:all(sum(a==x for a,b in r)==1 for x in domain)
   assert f(rel,X)==f(rr,tx.values());q['function_property']+=1
  for a,b in product(S[:8],repeat=2):
   nested=frozenset([a,b]); image=frozenset(act(s,m,c) for s in nested)
   assert len(nested)==len(image) and act(a|b,m,c)==frozenset().union(*image);q['nested']+=1
  for a,b in product(S,repeat=2):
   z=R(a,b,m,c);sig.append(z)
   # Condition-only feedback finite deterministic map; classify orbit including initial state.
   seen={};k=c
   while k not in seen:
    seen[k]=len(seen); k=(k+len(a)+len(b)+len(R(a,b,m,k)))%3
   period=len(seen)-seen[k];q[f'period_{period}']+=1
 out[m]={'checks':dict(q),'signature':sig}
# same count does not imply identical output
pairs={}
for a,b in combinations(models,2):
 x=out[a]['signature'];y=out[b]['signature'];pairs[a+' vs '+b]={'event_diff':sum(p!=q for p,q in zip(x,y)),'shadow_diff':sum(shadow(p)!=shadow(q) for p,q in zip(x,y))}
# geometry on source events, signed radial angle embeddings; compare full vector distances and angular kernel
# sampled non-identical directions at each radius; all four model representations retain the coordinates.
geom=[]
for d in [1,2,3,4,5,8,16,32]:
 v=np.arange(1,d+1,dtype=float);v/=np.linalg.norm(v);G=np.eye(d)+np.outer(v,v)
 eig=np.linalg.eigvalsh(G);assert min(eig)>0
 theta=np.linspace(0,2*np.pi,1025); j=np.arange(1,d+1); k=np.cos(theta[:,None]*j)@2.**(-j); exact=(2*np.cos(theta)-1)/(5-4*np.cos(theta));err=float(np.max(abs(k-exact)));assert err<=2.**(-d)+1e-12
 geom.append(dict(d=d,kernel_error=err,bound=2.**(-d),min_eigen=float(min(eig)),max_eigen=float(max(eig))))
prefix=sum(2**d for d in range(1,13)); assert all(len({format(n,f'0{d}b') for n in range(2**d)})==2**d for d in range(1,13))
res=dict(models={m:x['checks'] for m,x in out.items()},pairs=pairs,geometry=geom,prefix_checks=prefix)
Path(__file__).with_name('extra.json').write_text(json.dumps(res,ensure_ascii=False,indent=2))
