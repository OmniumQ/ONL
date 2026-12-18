import numpy as np, sympy as s, json
from scipy.linalg import solve_continuous_lyapunov, expm
from scipy.integrate import cumulative_trapezoid
from pathlib import Path
out={}
def zero(M): return all(s.expand(x)==0 for x in M)
# Hopf algebra C[Z2] in basis 1,g: delta(g)=g tensor g
D=s.Matrix([[1,0],[0,0],[0,0],[0,1]])
e=s.Matrix([[1,1]]); I=s.eye(2); m=s.Matrix([[1,0,0,1],[0,1,1,0]]); eta=s.Matrix([1,0]); S=I
out['hopf']={ 'coassociative':zero(s.kronecker_product(D,I)*D-s.kronecker_product(I,D)*D),'counit_left':zero(s.kronecker_product(e,I)*D-I),'antipode':zero(m*s.kronecker_product(S,I)*D-eta*e),'associative':zero(m*s.kronecker_product(m,I)-m*s.kronecker_product(I,m))}
# transport Hopf structure under arbitrary invertible linear T
T=s.Matrix([[2,1],[1,1]]); Ti=T.inv(); Dp=s.kronecker_product(T,T)*D*Ti; mp=T*m*s.kronecker_product(Ti,Ti); ep=e*Ti; et= T*eta
out['hopf']['transport_coassoc']=zero(s.kronecker_product(Dp,I)*Dp-s.kronecker_product(I,Dp)*Dp)
out['hopf']['transport_antipode']=zero(mp*Dp-et*ep)
# Yang Baxter and infinitesimal braid
P=[]
for a,b in [(0,1),(0,2),(1,2)]:
 M=s.zeros(8)
 for j in range(8):
  bits=list(map(int,format(j,'03b'))); bits[a],bits[b]=bits[b],bits[a]; M[int(''.join(map(str,bits)),2),j]=1
 P.append(M)
u,v,h=s.symbols('u v h'); I8=s.eye(8); R=lambda z,p:z*I8+h*p
out['yang_baxter']={'polynomial_identity':zero(R(u-v,P[0])*R(u,P[1])*R(v,P[2])-R(v,P[2])*R(u,P[1])*R(u-v,P[0])),'KZ_braid_identity':zero(P[0]*(P[1]+P[2])-(P[1]+P[2])*P[0])}
# GF2 homology periodic square cell torus
def rank2(A):
 A=A.copy()%2; r=0
 for j in range(A.shape[1]):
  ids=np.flatnonzero(A[r:,j]);
  if not len(ids):continue
  k=r+ids[0]; A[[r,k]]=A[[k,r]]; ids=np.flatnonzero(A[:,j]); ids=ids[ids!=r]; A[ids]^=A[r]; r+=1
  if r==A.shape[0]:break
 return r
out['homology']=[]
for n in [2,3,4,8]:
 N=n*n; d1=np.zeros((N,2*N),dtype=np.uint8); d2=np.zeros((2*N,N),dtype=np.uint8); ix=lambda x,y:(x%n)*n+y%n
 for x in range(n):
  for y in range(n):
   k=ix(x,y); a=ix(x+1,y); b=ix(x,y+1)
   d1[[k,a],k]=1; d1[[k,b],N+k]=1
   d2[[k,b,N+k,N+a],k]=1
 r1,r2=rank2(d1),rank2(d2); out['homology'].append(dict(n=n,cells=[N,2*N,N],ranks=[r1,r2],betti=[N-r1,2*N-r1-r2,N-r2],chain_residual=int(np.max((d1@d2)%2))))
# category transport composition and counterexample compression
A=s.Matrix([[1,2],[3,4]]); B=s.Matrix([[2,1],[0,1]]); U=s.Matrix([[1,1],[0,1]]); V=s.Matrix([[2,1],[1,1]]); W=s.Matrix([[1,0],[3,1]])
P0=s.diag(1,0); F=s.Matrix([[0,0],[1,0]]); G=F.T
out['category']={'composition':zero((W*B*V.inv())*(V*A*U.inv())-W*B*A*U.inv()),'compression_composed':int((P0*G*F*P0)[0,0]),'composed_compressions':int((P0*G*P0*F*P0)[0,0])}
# Z2 x Z2 modular S, Verlinde coefficients
labels=[(0,0),(1,0),(0,1),(1,1)]; Sm=s.Matrix(4,4,lambda i,j:s.Rational(1,2)*(-1)**(labels[i][0]*labels[j][1]+labels[i][1]*labels[j][0])); count=0
for i in range(4):
 for j in range(4):
  for k in range(4):
   val=sum(Sm[i,l]*Sm[j,l]*Sm[k,l]/Sm[0,l] for l in range(4)); expected=int(tuple(a^b for a,b in zip(labels[i],labels[j]))==labels[k]); count+=int(val==expected)
out['modular']={'unitary':zero(Sm*Sm.T-s.eye(4)),'verlinde_pass':count,'total':64}
# hyperbolicity collapse
out['hyperbolicity']=[]
for eps in [1,.1,.01,.001]:
 A=np.array([[0.,1.],[eps**2,0.]]); time=np.pi/(2*eps); prop=expm(1j*A*time); out['hyperbolicity'].append(dict(eps=eps,time=time,norm=float(np.linalg.norm(prop,2)),symmetrizer_condition=1/eps**2))
# PDE periodic homogenization, exact normalized integral and error
out['homogenization']=[]
for n in [1,5,20,100,500]:
 x=np.linspace(0,1,200*n+1); inv=1/(2+np.sin(2*np.pi*n*x)); q=1/np.trapezoid(inv,x); sol=q*cumulative_trapezoid(inv,x,initial=0); out['homogenization'].append(dict(n=n,flux=q,max_error=float(np.max(abs(sol-x)))))
# correlated OU source tracking stationary via Lyapunov (a=1 sigma=1)
out['OU']=[]
for tau in [1,.1,.01,.001]:
 A=np.array([[-1.,0],[1/tau,-1/tau]]); B=np.array([[1.],[0.]]); C=solve_continuous_lyapunov(A,-B@B.T); l=np.array([1.,-1.]); err=l@C@l; out['OU'].append(dict(tau=tau,variance=err,exact=tau/(2*(1+tau)),rms=np.sqrt(err)))
# smooth loops shrinking in sup norm but area persists, duration 2pi
out['area']=[]
for n in [1,10,100,1000]:
 t=np.linspace(0,2*np.pi,200*n+1); r=n**-.5; x=r*(np.cos(n*t)-1); dy=r*n*np.cos(n*t); out['area'].append(dict(n=n,max_radius=2*r,integral=float(np.trapezoid(x*dy,t))))
# Galerkin and weak derivative, source selection singular limits
out['spectral']=[dict(N=n,operator_norm_error=1.,vector_tail=4.**(-n),resolvent_error=1/(1+(n+1)**2)) for n in [2,4,10,100]]
# Sturm Liouville exact eigenvalues on [a,a+L]
out['sturm']=[dict(L=L,eigenvalues=[(k*np.pi/L)**2 for k in [1,2,3]]) for L in [1,2,3]]
# weighted germs and flat functions identical Taylor jet
out['limits']=[dict(c=c,weighted_limit=c/(1+c*c)) for c in [-2,-1,0,1,2]]
# GBM Ito vs smooth Stratonovich exact expectation, no MC
out['ito_stratonovich']=[dict(t=t,ito_mean=1.,stratonovich_mean=float(np.exp(t/2))) for t in [.1,1,2,4]]
path=Path(__file__).parent/'results.json';path.write_text(json.dumps(out,indent=2));print(json.dumps(out,indent=2))
