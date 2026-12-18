import numpy as np, json, csv
from pathlib import Path
from itertools import product
from scipy.linalg import expm
from scipy.integrate import solve_ivp
from fractions import Fraction as Q
P=Path(__file__).parent
rows=[]
def record(name,n,error,note): rows.append(dict(test=name,checks=n,max_error=float(error),note=note))
# existing AR algebra, direct product, diagonal embedding and mean covariance
mul=lambda a,b,t: np.stack((a[...,0]*b[...,0]+t*a[...,1]*b[...,1],a[...,0]*b[...,1]+a[...,1]*b[...,0]),axis=-1)
err=0; n=0
for t,a,b,c,d in product([-2,0,2],range(-2,3),range(-2,3),range(-2,3),range(-2,3)):
 A=np.array([a,b]); B=np.array([c,d]); X=np.tile(A,(3,1)); Y=np.tile(B,(3,1)); err=max(err,np.max(abs(mul(X,Y,t)-np.tile(mul(A,B,t),(3,1)))));n+=1
record('AR diagonal multiplication',n,err,'exact integer checks')
# mixed source states, fast exchange real and unitary; mean invariant under exchange only
L=3*np.eye(3)-np.ones((3,3)); I=np.eye(3); P0=np.ones((3,3))/3
rng=np.random.default_rng(12); err=0; e2=0; e3=0; e4=0; e5=0;n=0; dynamics=[]
for k,t in product([0,1,10,100,1000],[0,.001,.01,.1,1]):
 M=P0+np.exp(-3*k*t)*(I-P0); U=P0+np.exp(-3j*k*t)*(I-P0)
 for tau in [-2,0,2]:
  X=rng.normal(size=(3,2));Y=rng.normal(size=(3,2)); Xm=M@X;Ym=M@Y; xb=X.mean(0);yb=Y.mean(0)
  err=max(err,np.max(abs(Xm.mean(0)-xb)))
  covariance=mul(X-xb,Y-yb,tau).mean(0)
  e2=max(e2,np.max(abs(mul(Xm,Ym,tau).mean(0)-mul(xb,yb,tau)-np.exp(-6*k*t)*covariance)))
  e3=max(e3,abs(np.linalg.norm(U@X)-np.linalg.norm(X)))
  e4=max(e4,np.linalg.norm(M@X-Xm));e5=max(e5,np.linalg.norm(M-expm(-k*t*L)))
  n+=1
 dynamics.append(dict(k=k,t=t,real_difference_factor=np.exp(-3*k*t),real_covariance_factor=np.exp(-6*k*t),unitary_difference_factor=1.))
record('exchange mean',n,err,'real symmetric exchange');record('AR nonlinear covariance identity',n,e2,'exact identity numerical evaluation');record('unitary norm',n,e3,'dimensionless time');record('matrix exponential comparison',25,e5,'closed form vs scipy expm')
# existing R03 financial quadratic residual, and Hilbert16 radial polynomial: mean nonlinear term
# identical layer states preserve old nonlinear dynamics, deviations can alter mean.
err=0; n=0
for beta,s in product([1,2,4,8],[0,.025,.0625,.1,.2]):
 z=np.array([.1,.2,.3]); f=lambda z:s+beta*z*z-z
 err=max(err,abs(f(z).mean()-f(z.mean())-beta*np.var(z)));n+=1
record('D11 financial quadratic mean correction',n,err,'existing Riccati RHS; not market forecast')
# full nonlinear coupled financial ODE, short time only, no blow-up claim
for k in [0,1,10,100,1000]:
 beta=4;s=.1;z=np.array([.01,.02,.03]);T=.05
 sol=solve_ivp(lambda t,x:s+beta*x*x-x-k*L@x,[0,T],z,rtol=1e-10,atol=1e-12,method='Radau')
 ref=solve_ivp(lambda t,x:s+beta*x*x-x,[0,T],[z.mean()],rtol=1e-12,atol=1e-14).y[0,-1]
 dynamics.append(dict(k=k,t=T,financial_mean_difference=float(sol.y[:,-1].mean()-ref),financial_spread=float(np.linalg.norm(sol.y[:,-1]-sol.y[:,-1].mean()))))
# exact MT transport, SORT jet transport; QD/SR critical example
err=0;n=0
for a,b,c,h in product(range(-2,3),repeat=4):
 T=np.array([[1,h,h*h],[0,1,2*h],[0,0,1]]); v=np.array([a,b,c]);err=max(err,np.max(abs(T@v-np.array([a+h*b+h*h*c,b+2*h*c,c]))));n+=1
record('SIM SORT jet shift',n,err,'exact integer test; same shift each layer')
err=0;n=0
for xi in np.linspace(-1,1,401):
 E=np.array([[0,xi],[1,0]]);F=-1j*E.T;D=np.diag([np.sqrt(1-xi*xi),0]);J=np.vstack([F,D]);err=max(err,np.max(abs(J.conj().T@J-np.eye(2))));n+=1
record('ZERO SR RAD isometry',n,err,'existing formula in each layer; xi=0 not invertible')
# D3 positive weighting support invariant, exact counts
n=0;err=0
for bits in product([0,1],repeat=6):
 for k in [1,2,4]:
  w=[k+i for i in range(6)];err=max(err,int((sum(x*y for x,y in zip(bits,w))>0)!=any(bits)));n+=1
record('D3 positive support',n,err,'finite Boolean supports, not general SAT solver')
# D4 finite diagonal Hecke example polynomial from archived README, known identities
# Archived reported table, independently unverified provenance
with (P/'sources/reported_hecke.csv').open() as f: hecke={int(r['p']):np.array([int(r[c]) for c in ['210.a','210.b','210.d','210.e']]) for r in csv.DictReader(f)}
a=hecke[19]; e=max(np.max(abs(a*a/8-a/2-4-hecke[11])),np.max(abs(-a**3/16+a*a/4+2*a-6-hecke[17])))
record('D4 reported Hecke polynomial identities',8,e,'archived reported data, not independent LMFDB verification')
# D2 AS, orthogonal projection and D10 RAD tail
err=0;n=0
for k in range(1,17):
 X=rng.normal(size=(3,16));tail=X[:,k:];err=max(err,abs(np.linalg.norm(tail)**2-np.sum(tail**2)));n+=1
record('D2 AS orthogonal tail',n,err,'three layer coefficients')
# D1 and D8 existing 3-channel Hamiltonian spectral identity; layer coupling tensor sum
err=0;n=0
for a,b,k in product([.1,.5,1.],[.1,.5,1.],[0,1,100]):
 H=np.array([[0,b,0],[b,0,a],[0,a,0]]);G=np.kron(I,H)+k*np.kron(L,I);U=expm(-1j*.1*G);u=np.ones(3)/np.sqrt(3);x=np.array([1,0,0]);err=max(err,np.linalg.norm(U@np.kron(u,x)-np.kron(u,expm(-1j*.1*H)@x)));n+=1
record('D1 D8 finite Hamiltonian synchronized reduction',n,err,'historical toy model, not GR QFT or physical element')
# D9 Schur block effective Hamiltonian: identical blocks + layer exchange gives synchronized original H
err=0;n=0
for omega,g in product([8,32,128,512],[.25,.5,1.]):
 A=np.array([[.2,.1],[.1,-.2]]);G=np.diag([.1,.3]);T=g*np.sqrt(omega)*G;H=np.block([[A,T],[T,A+omega*np.eye(2)]]);u=np.ones(3)/np.sqrt(3);V=np.kron(u[:,None],np.eye(4));HH=np.kron(I,H)+10*np.kron(L,np.eye(4));err=max(err,np.linalg.norm(HH@V-V@H));n+=1
record('D9 Schur block synchronized reduction',n,err,'representative matrices, not original full D9 network')
# D6 existing radial polynomial family, synchronized reduction under layer coupling
err=0;n=0
for m in range(1,7):
 for r in [.5,1.,1.5]:
  x=np.full(3,r); f=-np.prod([x*x-i*i for i in range(1,m+1)],axis=0)/10**(m-1);err=max(err,np.linalg.norm(f-100*L@x-f));n+=1
record('D6 radial polynomial synchronized RHS',n,err,'not limit cycle certificate rerun')
# D7 exact Fourier helper from archived source, imported only functions, run representative initial RHS
import ast
path=str(P/'sources/ns_source.py'); src=Path(path).read_text();tree=ast.parse(src);tree.body=[v for v in tree.body if isinstance(v,(ast.Import,ast.ImportFrom,ast.FunctionDef)) or isinstance(v,ast.Assign) and any(isinstance(w,ast.Name) and w.id in ['Z'] for w in v.targets)];ns={'__file__':str(P/'ns_source.py')};exec(compile(tree,path,'exec'),ns)
n=0;err=0
for geom,amp,nu in product([(Q(1),)*3,(Q(1),Q(2),Q(3,2))],[Q(1,100),Q(1,50),Q(1,25)],[Q(1,10),Q(1,5)]):
 a=ns['init'](amp,geom); b=ns['plus'](ns['visc'](a,nu,geom),ns['B'](a,a,geom));err=max(err,max(abs(ns['dot'](ns['wave'](k,geom),v)) for k,v in b.items()));n+=1
record('D7 Fourier divergence exact',n,err,'original helpers; synchronized layer coupling zero; no regularity proof')
# D5 archived zeros, recalculate finite moment sum; synchronized readout preserves it
import io
data=list(csv.DictReader(io.StringIO((P/'sources/zeros.csv').read_text()))); gam=np.array([float(x['gamma']) for x in data]); vals=1/(gam*gam+.25);err=abs(np.tile(vals,(3,1)).mean(0).sum()-vals.sum());record('D5 finite zero moment readout',len(vals),err,'archived ordinates; not new zeta zero verification')
# D4 actual archived Hecke table inspect in report later
with (P/'results.csv').open('w') as f:
 w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
(P/'results.json').write_text(json.dumps({'checks':rows,'dynamics':dynamics},indent=2))
print(json.dumps(rows,indent=2));print(dynamics[-5:])
