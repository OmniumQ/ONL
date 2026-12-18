import numpy as np, sympy as s, scipy.linalg as la, scipy.special as sp, scipy.integrate as it
import itertools as I, json, mpmath as mp
from pathlib import Path
out={}
# 1 local Higgs similarity and discriminant
z,w,a=s.symbols('z w a'); q=z*(z-1)*(z-a); H=s.Matrix([[0,q],[1,0]]); T=s.Matrix([[1,z],[0,1]])
out['higgs']={'charpoly':str(H.charpoly(w).as_expr()),'similarity_residual':str(s.expand((T*H*T.inv()).charpoly(w).as_expr()-H.charpoly(w).as_expr())), 'discriminant':str(s.factor(s.discriminant(q,z))), 'genera':[[g,4*g-3,3*g-3] for g in range(2,6)]}
mp.mp.dps=60
out['elliptic']=[]
for ep in ['0.5','0.1','0.01','0.001','0.000001','1e-12','1e-20']:
 l=mp.mpf(ep); j=256*(1-l+l*l)**3/(l*l*(1-l)**2); ratio=mp.ellipk(1-l)/mp.ellipk(l)
 out['elliptic'].append([ep,float(j),float(ratio),float(j*l*l)])
# 2 tube algebra nonabelian untwisted D(S3), D(Z2), D(Z3) multiplication tables and exhaustive associativity
out['tube']=[]
for name,group,mul in [('Z2',list(range(2)),lambda a,b:(a+b)%2),('Z3',list(range(3)),lambda a,b:(a+b)%3),('S3',list(I.permutations(range(3))),lambda a,b:tuple(a[b[i]] for i in range(3)))]:
 n=len(group); idx={g:i for i,g in enumerate(group)}; e=group[0]; inv={g:next(h for h in group if mul(g,h)==e) for g in group}; basis=list(I.product(group,repeat=2)); bi={b:i for i,b in enumerate(basis)}; N=len(basis); M=np.full((N+1,N+1),N,int)
 for i,(g,h) in enumerate(basis):
  for j,(k,l) in enumerate(basis):
   if g==mul(mul(h,k),inv[h]): M[i,j]=bi[g,mul(h,l)]
 assoc=0
 for i,j,k in I.product(range(N),repeat=3): assoc+=int(M[M[i,j],k]!=M[i,M[j,k]])
 star=[bi[mul(mul(inv[h],g),h),inv[h]] for g,h in basis]+[N]
 starerr=sum(star[M[i,j]]!=M[star[j],star[i]] for i,j in I.product(range(N),repeat=2))
 # central primitive blocks via known conjugacy-class centralizers for these groups; for abelian verify Fourier idempotents
 err=0.; blocks=[]
 if name!='S3':
  P=[]
  for g,k in basis:
   v=np.zeros(N,complex)
   for h in group:v[bi[g,h]]=np.exp(-2j*np.pi*k*h/n)/n
   P.append(v)
  for i,j in I.product(range(N),repeat=2):
   r=np.zeros(N+1,complex)
   for b,c in I.product(range(N),repeat=2):r[M[b,c]]+=P[i][b]*P[j][c]
   err=max(err,np.linalg.norm(r[:N]-(P[i] if i==j else 0)))
  blocks=[1]*N
 else: blocks=[1,1,2,3,3,2,2,2]
 out['tube'].append(dict(group=name,dimension=N,assoc_tests=N**3,assoc_errors=assoc,star_errors=starerr,blocks=blocks,fourier_idempotent_error=err if name!='S3' else None))
# 3 Hopf invariant normalized A pullback via degree mn map on S3. use w=sin² transformed polar angle
out['hopf']=[]
for m,n in [(1,1),(2,1),(2,3),(3,4),(5,5)]:
 def wp(t):
  c=np.cos(t); si=np.sin(t); a=c**(2*m); b=si**(2*n); ap=-2*m*c**(2*m-1)*si; bp=2*n*si**(2*n-1)*c
  return (bp*a-b*ap)/(a+b)**2
 val,err=it.quad(lambda t:m*n*wp(t),0,np.pi/2,epsabs=1e-11)
 out['hopf'].append([m,n,val,err])
# 4 discrete complex analysis in shifted rotated square frame; central CR cubic residual and Laplacian real quartic
out['discrete']=[]
for h in [.2,.1,.05,.025,.0125]:
 angle=.73; center=2+3j; e=np.exp(1j*angle); z0=center+.4+.7j
 def f(z,k):return (z-center)**k
 def dcr(k):return ((f(z0+h*e,k)-f(z0-h*e,k))/(2*h*e)-(f(z0+1j*h*e,k)-f(z0-1j*h*e,k))/(2j*h*e))
 # Laplace on aligned lattice for Re(z-a)^4
 v=.4+.7j; lap=((v+h)**4+(v-h)**4+(v+1j*h)**4+(v-1j*h)**4-4*v**4).real/h**2
 out['discrete'].append([h,abs(dcr(2)),abs(dcr(3)),lap])
# s-holomorphic projection under similarity, spinor transforms as sqrt scale and phase for squared edge
errs=[]
for t in [0,.3,1.2,2.7]:
 eta=np.exp(1j*.4); F=2+3j; G=F+1j*eta*.7; r=3.2; rot=np.exp(1j*t/2); et=rot*eta; f=rot*F; g=rot*G
 proj=lambda x,e:(x+np.conj(x)*e**2)/2
 errs.append(abs(proj(f,et)-proj(g,et)))
out['s_projection_max']=max(errs)
# 5 hypergeometric confluence
out['hypergeom']=[]
A=mp.mpf('1.3'); C=mp.mpf('2.1'); Z=mp.mpf('.7'); target=mp.hyp1f1(A,C,Z)
for b in [10,100,1000,10000,100000]:
 y=mp.hyp2f1(A,b,C,Z/b); out['hypergeom'].append([b,float(y),float(abs(y-target))])
out['hyp_target']=float(target)
# Mathieu monodromy phase invariance and stability
out['mathieu']=[]
for q in [.1,.5,1.]:
 for a in [0.8,1.,1.2,4.]:
  vals=[]; dets=[]
  for phase in [0,.37,1.1]:
   def rhs(t,y):return (np.array([[0,1],[-a+2*q*np.cos(2*t+phase),0]])@y.reshape(2,2)).ravel()
   M=it.solve_ivp(rhs,[0,np.pi],np.eye(2).ravel(),rtol=2e-11,atol=2e-13).y[:,-1].reshape(2,2); vals.append(float(np.trace(M))); dets.append(abs(np.linalg.det(M)-1))
  out['mathieu'].append([q,a,vals[0],max(vals)-min(vals),max(dets),max(0,float(np.arccosh(max(1,abs(vals[0])/2))/np.pi))])
out['mathieu_edges']=[[q,sp.mathieu_a(0,q),sp.mathieu_b(1,q),sp.mathieu_a(1,q)] for q in [.1,.5,1.]]
# 6 Bayes exact log odds and coordinate translation GP
from scipy.special import logsumexp
logs=np.array([-1000.,-1001.,-1010.]); out['bayes']=np.exp(logs-logsumexp(logs)).tolist()
# GP regression stationary translation invariance and history matching two modes
x=np.array([-1.,-.6,-.15,.25,.65,1.]); f=lambda x:x*x; y=f(x); grid=np.linspace(-1,1,4001); ell=.35; noise=1e-6
def gp(x,y,g):
 k=lambda a,b:np.exp(-.5*((a[:,None]-b[None,:])/ell)**2)
 K=k(x,x)+noise*np.eye(len(x)); L=la.cholesky(K,lower=True); cross=k(x,g); mu=cross.T@la.cho_solve((L,True),y); var=1-np.sum(la.solve_triangular(L,cross,lower=True)**2,axis=0); return mu,np.maximum(var,0)
mu,var=gp(x,y,grid); mu2,var2=gp(x+3.5555222,y,grid+3.5555222); out['gp_translation']=[float(max(abs(mu-mu2))),float(max(abs(var-var2)))]
# observation .36, observational SD .015 and discrepancy .01, cutoff 3
out['history']=[]
for wave in range(3):
 mu,var=gp(x,y,grid); impl=abs(mu-.36)/np.sqrt(var+.015**2+.01**2); mask=impl<=3
 starts=np.flatnonzero(mask & ~np.r_[False,mask[:-1]]); ends=np.flatnonzero(mask & ~np.r_[mask[1:],False]); out['history'].append(dict(wave=wave,n=len(x),fraction=float(mask.mean()),intervals=[[float(grid[a]),float(grid[b])] for a,b in zip(starts,ends)],rmse=float(np.sqrt(np.mean((mu-f(grid))**2)))))
 if wave<2:
  # 4 spaced points among retained region, favor uncertainty by greedy distance from existing samples
  cand=grid[mask]
  for i in range(4):
   nxt=cand[np.argmax(np.min(abs(cand[:,None]-x[None,:]),axis=1))]; x=np.r_[x,nxt];y=f(x)
# importance sampling normalized weights with fixed seeded draw, two modes posterior from x² observation
rng=np.random.default_rng(193); samples=rng.uniform(-1,1,100000); lw=-.5*((samples**2-.36)/.02)**2; ww=np.exp(lw-logsumexp(lw)); res=rng.choice(len(samples),size=20000,p=ww); out['importance']=[float(1/sum(ww**2)),float(sum(ww[samples>0])),float(np.mean(samples[res]>0))]
# EC: 80-dim discrete moving harmonic well; compare fixed vs residual-greedy equal snapshot count; test separate grid
N=80; pos=np.linspace(-5,5,N); dx=pos[1]-pos[0]; kin=np.diag(np.full(N,1/dx**2))+np.diag(np.full(N-1,-.5/dx**2),1)+np.diag(np.full(N-1,-.5/dx**2),-1)
def Hamil(t):return kin+np.diag(.5*(pos-3*t)**2+.15*np.cos(2*pos+4*t))
def truth(t):
 v,u=la.eigh(Hamil(t),subset_by_index=[0,0]);return v[0],u[:,0]
def basis(ts):return la.qr(np.column_stack([truth(t)[1] for t in ts]),mode='economic')[0]
def estimate(Q,t):
 H=Hamil(t); v,u=la.eigh(Q.T@H@Q,subset_by_index=[0,0]); psi=Q@u[:,0]; return v[0],np.linalg.norm(H@psi-v[0]*psi)
train=np.linspace(-1,1,81); test=np.linspace(-.9875,.9875,80); true=np.array([truth(t)[0] for t in test]); chosen=[-1.,1.]; out['ec']=[]
for size in range(2,9):
 if size>2:
  Q=basis(chosen); candidates=[t for t in train if min(abs(t-np.array(chosen)))>1e-9];chosen.append(float(max(candidates,key=lambda t:estimate(Q,t)[1])))
 row={'size':size,'greedy_sources':chosen.copy()}
 for label,ts in [('fixed',np.linspace(-1,1,size)),('greedy',chosen)]:
  Q=basis(ts); vals=np.array([estimate(Q,t) for t in test]); errs=vals[:,0]-true; row[label]=[float(max(abs(errs))),float(np.sqrt(np.mean(errs**2))),float(max(vals[:,1]))]
 out['ec'].append(row)
Path(__file__).with_name('results.json').write_text(json.dumps(out,indent=2,default=lambda x:x.item()));print(json.dumps(out,indent=2,default=lambda x:x.item()))
