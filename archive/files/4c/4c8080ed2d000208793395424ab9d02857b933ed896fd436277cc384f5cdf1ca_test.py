import numpy as np, itertools as it, json, math, sqlite3, hashlib
from pathlib import Path
P=Path(__file__).parent
labels=['-2','-1','-0','Omega','+0','+1','+2']; pos=np.array([-2,-1,0,0,0,1,2]); sign=np.array([-1,-1,-1,0,1,1,1]); U=127
masks=np.arange(128); A,B=np.meshgrid(masks,masks,indexing='ij'); A=A.ravel(); B=B.ravel(); ops={'union':A|B,'intersection':A&B,'difference':A&~B,'xor':A^B,'complement':U^masks}
# All models share radius, signed directions, upper state and distinct zero labels.
# Retain signed channel states through evolution. Readout differs by explicit candidate weights only.
def field(d,c,neutral=False):
 j=np.arange(1,d+1); v=2.**(-j/2); w=np.cos(j*(c+1))*v
 # angular Fourier coefficients in two orthogonal channels; all radii and signs retained
 r=np.array([.5,1,2]); s=np.array([-1,1]); th=np.arange(16)*2*np.pi/16
 x=(np.cos(th[:,None]*j)*v); y=np.sin(th[:,None]*j)*v
 f=(x@v+y@w)[None,None,:,None]*r[:,None,None,None]*s[None,:,None,None]
 f=f+sign[None,None,None,:]*.2
 if neutral:f=np.zeros_like(f)
 return f

def tables(model,d,c,neutral=False):
 f=field(d,c,neutral); r=np.array([.5,1,2]); u=np.array([-1,1]);
 # independent upper states (not inferred from scalar signs), simultaneous feedback
 h=np.broadcast_to(u[:,None,None,None,None],(2,)+f.shape).copy().astype(float)
 z=np.broadcast_to(f,h.shape).copy()
 for _ in range(4):
  z,h=np.tanh(.55*z+.22*h+.15*f),np.tanh(.55*h+.22*z+.15*np.roll(h,1,axis=-1))
 if neutral: z*=0;h*=0
 # preserve pointwise differences; no signed averaging before threshold
 radial=r[None,:,None,None,None]; sg=sign[None,None,None,None,:]
 score={'ONL':z+.1*h,'OMNL':z+.6*h,'OONL':z+.25*h+.3*z*z,'ONNL+':z+.25*h+.3*z*z+.22*radial*z}[model]
 # common geometry on source labels, symmetric pair channel alignment
 pairs=np.zeros((7,7),dtype=int)
 for a,b in it.product(range(7),repeat=2):
  for k in range(min(a,b),max(a,b)+1):
   dist=abs(pos[a]-pos[k])+abs(pos[b]-pos[k])
   q=(score[...,a]+score[...,b]+score[...,k])/3
   # same threshold across all models; signed channels are retained until existential projection
   if np.any(q-.13*dist > [.48,.42,.36][c]):pairs[a,b]|=1<<k
 # source-conditioned emission separate from empty visible input
 return pairs, score

def transform(p):
 L=np.zeros((128,7),int)
 for a in range(7):
  for b in range(7):L[:,b]|=np.where(masks&(1<<a),p[a,b],0)
 G=np.zeros((128,128),int)
 for b in range(7):G|=L[:,b,None]*((masks[None,:]&(1<<b))!=0)
 return G
pop=np.array([i.bit_count() for i in masks]); out={}
for m in ['ONL','OMNL','OONL','ONNL+']:
 rows=[]; signatures=[]
 for d in [1,2,3,4,5,8,16,32]:
  ts=[tables(m,d,c) for c in range(3)]; gs=[transform(p) for p,s in ts]; ns=[transform(tables(m,d,c,True)[0]) for c in range(3)]
  count=dict(total=0,different=0,direction=0,empty=0,empty_generated=0,feedback=0,nonmonotone=0,commutative=0,upper_distinct=0,zero_distinct=0)
  for c in range(3):
   G,N=gs[c],ns[c]; score=ts[c][1];count['upper_distinct']+=int(np.count_nonzero(abs(score[0]-score[1])>1e-10));count['zero_distinct']+=int(np.count_nonzero(abs(score[...,2]-score[...,4])>1e-10))
   for op,base in ops.items():
    a,b=(A,B) if op!='complement' else (masks,np.zeros(128,int)); x,y=(a,b) if op=='intersection' else (base,base)
    e=np.where((pop[a]+pop[b]+c)%3==0,1<<((pop[a]+pop[b]+c)%7),0)
    R=base|G[x,y]|e; Z=base|N[x,y]|e
    assert np.all((R&base)==base)
    count['total']+=len(R);count['different']+=int(np.sum(R!=base));count['direction']+=int(np.sum(R!=Z));signatures.append(R.astype('uint8').tobytes())
    if op=='intersection':
     count['empty']+=int(np.sum(base==0));count['empty_generated']+=int(np.sum((base==0)&(R!=0)));count['commutative']+=int(np.sum(R==R.reshape(128,128).T.ravel()))
     nc=(c+pop[R])%3; E=np.where((pop[a]+pop[b]+nc)%3==0,1<<((pop[a]+pop[b]+nc)%7),0); RR=base|np.stack(gs)[nc,a,b]|E;count['feedback']+=int(np.sum(RR!=R))
     for k in range(7):
      aa=a|1<<k; ee=np.where((pop[aa]+pop[b]+c)%3==0,1<<((pop[aa]+pop[b]+c)%7),0);rr=(aa&b)|G[aa,b]|ee;count['nonmonotone']+=int(np.sum((a!=aa)&((R&rr)!=R)))
  rows.append({'d':d,**count})
 out[m]={'rows':rows,'signature':hashlib.sha256(b''.join(signatures)).hexdigest()}
 print(m, sum(x['different'] for x in rows),sum(x['direction'] for x in rows),flush=True)
# independent bit-mask/classical checks for every pair and operation
sets=[{i for i in range(7) if a>>i&1} for a in masks]
for a,b in it.product(range(128),repeat=2):
 for o,v in zip(['union','intersection','difference','xor'],[sets[a]|sets[b],sets[a]&sets[b],sets[a]-sets[b],sets[a]^sets[b]]):assert ops[o][a*128+b]==sum(1<<i for i in v)
for a in masks:assert ops['complement'][a]==sum(1<<i for i in set(range(7))-sets[a])
assert sqlite3.connect(':memory:').execute('select NULL=0,NULL=NULL,NULL IS NULL,0 IS NULL').fetchone()==(None,None,1,0)
# Continuous angle series tail: each summand <= 2*2^-j, uniform bound 2^(1-d).
convergence=[]
for d in [1,2,3,4,5,8,16,32]:
 th=np.linspace(0,2*np.pi,4097); j=np.arange(1,65); terms=(np.cos(th[:,None]*j)+np.sin(th[:,None]*j)*np.cos(j))*2.**(-j); err=float(np.max(np.abs(terms[:,d:].sum(axis=1))));bound=2.**(1-d);assert err<=bound+1e-14;convergence.append(dict(d=d,error=err,bound=bound))
(P/'results.json').write_text(json.dumps(dict(models=out,convergence=convergence,classical_checks=4*128**2+128,limitations='Candidate weights; finite radii and angle samples; analytical series bound does not prove convergence of thresholded sets; zero labels are internal not distinct scalar zeros.'),indent=2))
