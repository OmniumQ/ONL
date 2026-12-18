"""R8: paired, graded acyclic weighted automata, U1 dynamics. Solver and residual never enumerate words. Dense sparse reference is separate. Complex128, not interval-certified. Run OPENBLAS_NUM_THREADS=1 python run.py."""
import numpy as np, math, time, csv, json, itertools
from pathlib import Path
from scipy.linalg import svd
from core import Model, MU, ETA, LAM, G, L, FB, TH, terms, m, nn, sat
from scipy.integrate import solve_ivp
D=Path(__file__).parent; N=3; T=.2
# WFA: A[p] maps the two source directions to states of suffix degree p;
# M[p][i] maps degree p -> p-1. Empty word output 1. Acyclic, shared across degrees.
class W:
 def __init__(self,A,M):self.A=A;self.M=M;self.k=len(A)-1
 def norm(self):return math.sqrt(sum(nn(a)**2 for a in self.A)) # right orthonormal
 def energy_norm(self):return canonical(*combine([(1,energy(self))])).norm()
 def q(self):return (abs(self.A[0][1,0])**2-abs(self.A[0][0,0])**2)/max(1.,self.norm()**2)
 def dim(self):return sum(a.shape[1] for a in self.A)
 def stored(self):return sum(a.size for a in self.A)+sum(b.size for b in self.M[1:])
 def value(self,w):
  p=len(w)
  if p>self.k:return np.zeros(2,complex)
  a=self.A[p]
  for i in w:a=a@self.M[p][i];p-=1
  return a[:,0]
 def dense(self,words):return np.array([self.value(w) for w in words]).T

def initial(k,c):
 v=np.array([np.sqrt(.8),1j*np.sqrt(.2)] if c==0 else [np.sqrt(.35),np.sqrt(.65)])[:,None]
 return W([v]+[np.zeros((2,0),complex) for _ in range(k)], [None]+[np.zeros((N,0,1 if p==1 else 0),complex) for p in range(1,k+1)])

def combine(items,k=None):
 # direct sum of graded realizations; common empty-word terminal. No word vectors.
 k=max(w.k for _,w in items) if k is None else k
 dims=[[w.A[p].shape[1] if p<=w.k else 0 for _,w in items] for p in range(k+1)];dims[0]=[1]*len(items)
 A=[sum(c*w.A[0] for c,w in items)];M=[None]
 for p in range(1,k+1):
  r=sum(dims[p]);s=1 if p==1 else sum(dims[p-1]);a=np.zeros((2,r),complex);b=np.zeros((N,r,s),complex);i=j=0
  for idx,(c,w) in enumerate(items):
   d=dims[p][idx];e=dims[p-1][idx]
   if d:a[:,i:i+d]=c*w.A[p]
   if d and p==1:b[:,i:i+d,:]=w.M[p]
   if d and p>1:b[:,i:i+d,j:j+e]=w.M[p]
   i+=d;j+=e
  A.append(a);M.append(b)
 return A,M

def canonical(A,M,cut=0.,cap=None,prune=True):
 # Bottom-up orthonormal suffix basis (local SVD). Then top-down reachable
 # row-space compression. Roots and all higher links transformed consistently.
 k=len(A)-1;A=[a.copy() for a in A];M=[None]+[b.copy() for b in M[1:]]
 for p in range(1,k+1):
  n,r,s=M[p].shape
  if not r or not s:
   B=np.zeros((r,0),complex);V=np.zeros((0,N*s),complex)
  else:
   u,v,vh=svd(M[p].transpose(1,0,2).reshape(r,N*s),full_matrices=False,check_finite=False);z=len(v);B=u*v;V=vh
  A[p]=A[p]@B;M[p]=V.reshape(-1,N,s).transpose(1,0,2) if s else np.zeros((N,0,0),complex)
  if p<k:M[p+1]=M[p+1]@B
 if prune:
  for p in range(k,0,-1):
   r=A[p].shape[1]
   if not r:continue
   # Reachable row span: root and all retained higher-grade transitions.
   stack=A[p] if p==k else np.vstack([A[p],M[p+1].reshape(-1,r)])
   _,s,vh=svd(stack,full_matrices=False,check_finite=False)
   z=int(np.sum(s>cut)) if cut else len(s)
   if cap is not None:z=min(z,cap)
   Q=vh[:z].conj().T;A[p]=A[p]@Q;M[p]=np.einsum('ab,ibc->iac',Q.conj().T,M[p])
   if p<k:M[p+1]=M[p+1]@Q
 return canonical(A,M,prune=False) if prune else W(A,M)

def add(items,k=None,cut=1e-13,cap=None):return canonical(*combine(items,k),cut=cut,cap=cap)

def diff(a,b):return canonical(*combine([(1,a),(-1,b)]),prune=False).norm()

def energy(w):
 # H0 applied by block-lift, additive letter energy; terminal is shared.
 A=[np.zeros((2,1),complex)];M=[None]
 for p in range(1,w.k+1):
  a=w.A[p];b=w.M[p];r=a.shape[1];s=b.shape[2];A.append(np.hstack([np.zeros_like(a),a]))
  if p==1:M.append(np.concatenate([b,np.array([(i+1)*b[i] for i in range(N)])],axis=1))
  else:M.append(np.array([np.block([[B,np.zeros_like(B)],[(i+1)*B,B]]) for i,B in enumerate(b)]))
 return W(A,M)

def direction_coeff(t,w):q=w.q();return q,1+ETA*q,7*t+LAM*q

def rhs(t,w,om,k,nonlinear=True,cut=1e-14):
 # Shared-prefix compiler: all prefix terms refer to the original graph, not a copy of each operator.
 q,a,th=direction_coeff(t,w);r=[w.A[p].shape[1] if p<=w.k else 0 for p in range(k+1)];r[0]=1
 # base states and new prefix chain states; roots as contributions (grade,index,row 2-vector)
 nodes=[[] for _ in range(k+1)];roots=[[] for _ in range(k+1)]
 def node(p,letter,lower):
  j=r[p]+len(nodes[p]);nodes[p].append((letter,lower));return j
 def emit(p,u,row,c):
  if p+len(u)>k:return
  if not u:
   roots[p].append((np.arange(r[p]),c*row));return
  # first prefix node nearest suffix encodes two directions separately
  for s in range(2):
   if not np.any(row[s]):continue
   lo=(np.arange(r[p]),row[s]);d=p
   for i in reversed(u):
    d+=1;j=node(d,i,lo);lo=(np.array([j]),np.array([1.+0j]))
   v=np.zeros((2,1),complex);v[s,0]=c;roots[d].append((np.array([j]),v))
 for c,u,v in terms(t,om,a,th):
  for p in range(len(v),w.k+1):
   row=w.A[p];z=p
   for j in v:row=row@w.M[z][j];z-=1
   emit(z,u,row,c)
 # nonlinear: exact on degree 0 and 1; tail coefficient approximated by midpoint of range.
 # norm squared tail controls sup of |f_s(w)|^2. For higher grades use scalar times f.
 s2=sum(nn(b)**2 for b in w.A[2:]);slope=G*s2/(2*(1+s2)) if nonlinear else 0.
 for p in range(min(w.k,k)+1):
  if p==0:
   a0=w.A[0][:,0];v=MU*np.array([np.exp(-1j*th)*a0[1],np.exp(1j*th)*a0[0]])+(sat(a0) if nonlinear else 0);roots[0].append((np.array([0]),v[:,None]))
  elif p==1 and nonlinear:
   for i in range(N):emit(0,(i,),sat(w.value((i,)))[:,None],1.)
  elif p>=2 and slope:roots[p].append((np.arange(r[p]),slope*w.A[p]))
 A=[];M=[None]
 for p in range(k+1):
  d=r[p]+len(nodes[p]);z=np.zeros((2,d),complex)
  for ii,rr in roots[p]:z[:,ii]+=rr
  A.append(z)
  if p:
   b=np.zeros((N,d,r[p-1]+len(nodes[p-1])),complex)
   if p<=w.k:b[:,:r[p],:r[p-1]]=w.M[p]
   for idx,(letter,(ii,rr)) in enumerate(nodes[p]):b[letter,r[p]+idx,ii]=rr
   M.append(b)
 # H0 independently lifted, then combined. Full H or projected H depending on k.
 H=add([(1,W(A,M)),(1,energy(w))],k,cut=cut)
 return H,slope*math.sqrt(s2)

def scaled(w,c):return W([c*a for a in w.A],w.M)

def rk(t,x,h,om,k):
 F,_=rhs(t,x,om,k);mid=add([(1,x),(-.5j*h,F)],k);F2,_=rhs(t+h/2,mid,om,k)
 return add([(1,x),(-1j*h,F2)],k)

def cert(t,x,z,h,om):
 # Piecewise linear interpolation, full infinite support of residual is finite degree k+3.
 mid=add([(.5,x),(.5,z)],cut=0.);v=add([(-1/h,x),(1/h,z)],cut=0.)
 Hv,err=rhs(t+h/2,mid,om,mid.k+3,cut=0.);res=add([(1j,v),(-1,Hv)],cut=0.)
 # ||H(tm,mid)v|| bounded via ||H0v|| + uniform coupling norm *||v||.
 Cmax=1.2*(m.cb(m.a0)+2*m.gamma*m.cb(m.xcoef)*m.cb(m.ycoef))+TH+m.cb(m.bf)+m.cb(m.cf)
 nv=v.norm();nm=mid.norm();Mt=7*TH+abs(om)*(m.cb(m.bf)+m.cb(m.cf));K=v.energy_norm()+(Cmax+1.5*G)*nv+(Mt+FB*nv)*(nm+h*nv/2)
 return h*(res.norm()+err)+h*h*K/4,res.norm(),err

def policy(z,tol,old):
 # Dynamic source degree/rank choice via candidate caps and direct WFA norm differences.
 # choose minimal stored coefficients + .25 change in graded state count.
 opts=[]
 for k in range(1,z.k+1):
  for cap in (1,2,4,8,16):
   b=canonical(*combine([(1,z)],k),cut=1e-13,cap=cap);j=diff(z,b)
   if j<=tol:opts.append((b.stored()+.25*abs(b.dim()-old.dim()),j,b,k,cap))
 if not opts:return z,0.,z.k,999,5*z.k
 _,j,b,k,r=min(opts,key=lambda u:(u[0],u[1]));return b,j,k,r,5*z.k

def simulate(om,c,k,h,adaptive,tol):
 x=initial(k,c);rows=[];bound=0.;peak=0;work=0;ts=time.perf_counter()
 for j in range(round(T/h)):
  t=j*h;z=rk(t,x,h,om,k);loc,r,nl=cert(t,x,z,h,om);jump=0.;pk=k;cap=999;n=0
  if adaptive:z,jump,pk,cap,n=policy(z,tol,x)
  bound+=loc+jump;peak=max(peak,z.stored());work+=n;x=z
  rows.append(dict(step=j+1,time=t+h,degree=pk,rank_cap=cap,states=x.dim(),stored=x.stored(),q=x.q(),theta=direction_coeff(t+h,x)[2],jump=jump,residual=r,nl_bound=nl,certificate=math.exp(L*T)*bound,candidate_count=n))
 return x,math.exp(L*T)*bound,time.perf_counter()-ts,peak,work,rows

def save(name,rows):
 with (D/name).open('w',newline='') as f:w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)

if __name__=='__main__':
 # tests before production
 x=initial(3,0);model=Model(5);H,e=rhs(.07,x,20,5);ref=model.H(.07,model.init(0),20)+sat(model.init(0));print('initial RHS',nn(H.dense(model.w)-ref),e,flush=True);assert nn(H.dense(model.w)-ref)<1e-12
 z=rk(0,x,.01,20,3);print('step',z.dim(),z.norm(),cert(0,x,z,.01,20),flush=True)
