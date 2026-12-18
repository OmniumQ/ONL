import numpy as np, json, math, itertools
from pathlib import Path
P=Path(__file__).parent
M=('ONL','OMNL','OONL','ONNL+')
# Ω₀ is shared reference; labels are not periodically shifted. Zero fibers share base coordinate.
labels=('−2','−1','−0','Ω₀','+0','+1','+2')
base=np.array([-2,-1,0,0,0,1,2],float)
# All models retain all fields. 8 events, 6 visible selectable, 2 latent.
# label, upper direction, local sign, radius, angle
E=[(0,-1,-1,.5,0),(2,-1,1,1,.3),(2,1,-1,2,1.2),(4,-1,1,.5,2),(4,1,-1,1,3),(6,1,1,2,4),(2,1,1,.5,.6),(4,-1,-1,2,2.6)]
L=np.array([e[0] for e in E]); U=np.array([e[1] for e in E]); S=np.array([e[2] for e in E]); R=np.array([e[3] for e in E]); T=np.array([e[4] for e in E]);
N=64; masks=np.arange(N); bits=(masks[:,None]>>np.arange(6))&1; A=np.pad(bits,((0,0),(0,2))).astype(bool); B=A.copy(); classic=A[:,None,:]&B[None,:,:]
shadow=lambda x: np.stack([np.any(x[...,L==i],axis=-1) for i in range(7)],axis=-1)
# Feature map is rooted, injective on tested events, all fields retained in all models.
# Each model changes the metric by an explicit positive weight, not by removing ontology.
weights={'ONL':(1,1,1,1),'OMNL':(2,1,1,1),'OONL':(1,1,2,1),'ONNL+':(1,1,2,2)}
def dist(m,c,d=32):
 w=weights[m]; th=T+c*(.2*U+.1*S); rad=R*(1+.1*c*S)
 j=np.arange(1,d+1); ang=th[:,None]*j; h=np.concatenate((np.cos(ang),np.sin(ang)),axis=1)*np.tile(2.**(-j/2),2)
 # signed zero fiber labels are internal, not distinct spatial centers
 z=np.where(L==2,-1,np.where(L==4,1,0))
 x=np.column_stack((base[L],.25*z,.3*w[0]*U,.3*w[1]*S,.4*w[3]*rad,.5*w[2]*rad[:,None]*h))
 return np.linalg.norm(x[:,None,:]-x[None,:,:],axis=-1)
def calc(m,c,d=32,geom=True,latent=True):
 D=dist(m,c,d); adj=D<=1.05 if geom else np.eye(8,dtype=bool)
 # reciprocal endpoint realization; latent events present only under explicit condition
 X=A.copy(); Y=B.copy()
 if latent and c==2: X[:,6:]=True;Y[:,6:]=True
 Z=(X[:,None,:]&np.any(adj[None,None,:,:]&Y[None,:,None,:],axis=-1))|(Y[None,:,:]&np.any(adj[None,None,:,:]&X[:,None,None,:],axis=-1))
 return Z,D
out={}; allZ={}; examples={}
for m in M:
 q={k:0 for k in ['cases','classic_equal','geometry_effect','empty_cases','empty_generated','empty_generated_without_latent','commutative','fixed_monotonic_checks','feedback_changed','same_shadow_hidden_change','metric_triangle','certified_edges','edges','finite_infinite_agreement','fixed_boolean_checks']}; zz=[]
 for c in range(3):
  Z,D=calc(m,c); zz.append(Z); Z0,_=calc(m,c,geom=False); Zn,_=calc(m,c,latent=False); Z16,D16=calc(m,c,16); Z64,D64=calc(m,c,64)
  sh=shadow(Z); q['cases']+=N*N;q['classic_equal']+=int(np.sum(np.all(sh==shadow(classic),axis=-1)));q['geometry_effect']+=int(np.sum(np.any(Z!=Z0,axis=-1)))
  empty=~np.any(classic,axis=-1);q['empty_cases']+=int(empty.sum());q['empty_generated']+=int(np.sum(empty&Z.any(axis=-1)));q['empty_generated_without_latent']+=int(np.sum(empty&Zn.any(axis=-1)))
  assert np.array_equal(Z,Z.transpose(1,0,2));q['commutative']+=N*N
  for i in range(6):
   a=masks[(masks&(1<<i))==0];assert np.all(~Z[a]|Z[a|(1<<i)]);q['fixed_monotonic_checks']+=len(a)*N
  assert np.all(D[:,:,None]<=D[:,None,:]+D[None,:,:]+1e-12);q['metric_triangle']+=8**3
  # uniform Hilbert tail bound for pair distance, by triangle inequality
  bound=.5*weights[m][2]*2*max(R*(1+.1*c*S))*2**(-16/2)
  cert=abs(D16-1.05)>bound; assert np.all((D16<=1.05)[cert]==(D64<=1.05)[cert]);q['certified_edges']+=int(cert.sum());q['edges']+=64;q['finite_infinite_agreement']+=int(np.sum(np.all(Z16==Z64,axis=-1)))
  # fixed event representation: independent Boolean reference, no cyclic labels
  for a,b in itertools.product(range(N),repeat=2):
   assert np.array_equal(A[a|b],A[a]|A[b]) and np.array_equal(A[a&b],A[a]&A[b]);q['fixed_boolean_checks']+=2
  if c==0:
   ids=np.argwhere(empty&Z.any(axis=-1));a,b=ids[0] if len(ids) else (0,0);examples[m]={'A':[E[i] for i in np.flatnonzero(A[a])],'B':[E[i] for i in np.flatnonzero(A[b])],'result':[E[i] for i in np.flatnonzero(Z[a,b])]}
 allZ[m]=np.array(zz); Q=allZ[m];
 # state feedback: common context updated by BOTH inputs and output, no label wrap
 for c in range(3):
  nc=(c+bits.sum(1)[:,None]+bits.sum(1)[None,:]+Q[c].sum(-1))%3
  nextZ=Q[nc,np.arange(N)[:,None],np.arange(N)[None,:]]
  q['feedback_changed']+=int(np.sum(np.any(Q[c]!=nextZ,axis=-1)));q['same_shadow_hidden_change']+=int(np.sum(np.any(Q[c]!=nextZ,axis=-1)&np.all(shadow(Q[c])==shadow(nextZ),axis=-1)))
 q['dynamic_nonmonotonic']=0
 for c in range(3):
  nc=(c+bits.sum(1)[:,None]+bits.sum(1)[None,:]+Q[c].sum(-1))%3; Z=Q[nc,np.arange(N)[:,None],np.arange(N)[None,:]]
  for i in range(6):
   a=masks[(masks&(1<<i))==0];q['dynamic_nonmonotonic']+=int(np.sum(np.any(Z[a]&~Z[a|(1<<i)],axis=-1)))
 out[m]=q
# Continuous infinite-dimensional coupled dynamics: bounded linear mixing + tanh, contraction 0.7 in product Hilbert norm.
# x,y in l2; drive constructed from both input source fields. independent of discrete threshold feedback.
conv={}
for d in (8,16,32,64):
 j=np.arange(1,d+1); f=2.**(-j/2)*np.cos(j*.7);g=2.**(-j/2)*np.sin(j*1.2); x=np.zeros(d);y=np.zeros(d)
 for k in range(100):
  xx=np.tanh(.45*x+.25*y+.2*f); yy=np.tanh(.25*x+.45*y+.2*g); x,y=xx,yy
 residual=np.linalg.norm(np.r_[np.tanh(.45*x+.25*y+.2*f)-x,np.tanh(.25*x+.45*y+.2*g)-y]);conv[d]={'residual':float(residual),'norm':float(np.linalg.norm(np.r_[x,y])),'tail_bound':float(.2*math.sqrt(2)*2**(-d/2)/.3)}
pairs={a+' / '+b:{'events':int(np.sum(np.any(allZ[a]!=allZ[b],axis=-1))),'visible':int(np.sum(np.any(shadow(allZ[a])!=shadow(allZ[b]),axis=-1)))} for a,b in itertools.combinations(M,2)}
result={'models':out,'examples':examples,'pairwise':pairs,'contraction':conv,'weights':weights,'threshold':1.05,'events':E,'scope':'finite rooted candidate; no absolute consistency proof'}
(P/'results.json').write_text(json.dumps(result,ensure_ascii=False,indent=2));print(json.dumps(result,ensure_ascii=False,indent=2))
