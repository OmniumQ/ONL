from pathlib import Path
import numpy as np,pandas as pd
from scipy.linalg import eigh_tridiagonal,expm
from scipy.optimize import brentq
from collections import defaultdict
D=Path(__file__).parent
rows=[]; maps=defaultdict(set)
def test(id, family, error,tol, topics=()):
 rows.append(dict(id=id,family=family,error=float(error),tolerance=tol,passed=bool(error<=tol)))
 for t in topics: maps[t].add(family)
def M(*n):return [('MAT',i) for i in n]
def Q(*n):return [('QFT',i) for i in n]
def G(*n):return [('GR',i) for i in n]
# Topological base (line and circle); internal dimensions do not alter incidence.
for n in (3,9,31):
 for closed in (False,True):
  edges=[(j,j+1) for j in range(n-1)]+([(n-1,0)] if closed else [])
  B=np.zeros((n,len(edges)))
  for j,(a,b) in enumerate(edges): B[a,j]=-1; B[b,j]=1
  r=np.linalg.matrix_rank(B);test(f'top_{n}_{closed}','base_homology',max(abs(n-r-1),abs(len(edges)-r-int(closed))),0,M(31,32,33,35,37,78))
# spectral positive form, symmetric and antisymmetric branches
spec=[]
for mu in (.01,.1,1.,10.):
 for kap in (0.,1.,4.):
  for g in (0.,.5,2.):
   for sign in (0,1):
    c=kap+2*g*sign
    root=brentq(lambda k:k/np.tan(k)+c-mu*k*k,1e-9,np.pi-1e-10,xtol=1e-14)**2
    errs=[]
    for n in (20,40,80,160,320):
     h=1/n; mass=np.full(n,h);mass[0]=h/2+mu
     diag=np.full(n,2/h);diag[0]=1/h+c
     val=eigh_tridiagonal(diag/mass,-1/h/np.sqrt(mass[:-1]*mass[1:]),select='i',select_range=(0,0))[0][0]
     err=abs(val/root-1);errs.append(err)
     spec.append(dict(mu=mu,kappa=kap,g=g,branch=sign,n=n,exact=root,numeric=val,relative_error=err))
    test(f'spec_{mu}_{kap}_{g}_{sign}','spectrum',errs[-1],3e-5,M(4,41,51,52,55,87,97)+Q(11,21,181))
    test(f'conv_{mu}_{kap}_{g}_{sign}','convergence',abs(np.log2(errs[-2]/errs[-1])-2),.03,M(87))
pd.DataFrame(spec).to_csv(D/'spectrum.csv',index=False)
# Infinite two leads; S from Robin dynamic mass condition; compare exact scalar formula
sc=[]
for mu in (.01,.1,1.,10.):
 for kap in (0.,1.,4.):
  for g in (0.,.5,2.):
   K=np.array([[kap+g,-g],[-g,kap+g]])
   for k in (.01,.1,.5,1.,2.,10.,100.):
    A=K-mu*k*k*np.eye(2);S=-np.linalg.solve(A-1j*k*np.eye(2),A+1j*k*np.eye(2));T=abs(S[1,0])**2
    a=kap-mu*k*k;b=a+2*g
    exact=4*g*g*k*k/((a*a+k*k)*(b*b+k*k))
    err=max(np.max(abs(S.conj().T@S-np.eye(2))),abs(T-exact))
    test(f'scat_{mu}_{kap}_{g}_{k}','scattering',err,1e-10,M(4,41,51,82,97)+Q(65))
    sc.append(dict(mu=mu,kappa=kap,g=g,k=k,T=T,R=abs(S[0,0])**2,exact=exact,error=err))
pd.DataFrame(sc).to_csv(D/'scattering.csv',index=False)
# Coherence and loss under diagonal projection, same populations
co=[]; K=np.array([[2.,-1.],[-1.,2.]])
for p in (.1,.25,.5,.75,.9):
 for theta in np.linspace(0,2*np.pi,9):
  z=np.array([np.sqrt(p),np.exp(1j*theta)*np.sqrt(1-p)]);rho=np.outer(z,z.conj());diag=np.diag(np.diag(rho));E=np.trace(K@rho).real;ref=2-2*np.sqrt(p*(1-p))*np.cos(theta)
  err=max(abs(E-ref),abs(np.trace(rho)-1),abs(np.trace(rho@rho)-1),abs(np.linalg.norm(rho-diag,'fro')**2-2*p*(1-p)))
  test(f'co_{p}_{theta:.5f}','coherence',err,1e-12,M(4,7,41,82,94)+Q(12,16,19,177,179))
  co.append(dict(p=p,theta=theta,energy=E,dephased_energy=np.trace(K@diag).real))
pd.DataFrame(co).to_csv(D/'coherence.csv',index=False)
# Compression with internal rank 2; positivity/rank and exact Schur resolvent
rng=np.random.default_rng(20261206)
for n in (4,8,16,32):
 for j in range(8):
  A=rng.normal(size=(n,n))+1j*rng.normal(size=(n,n));H=(A+A.conj().T)/2;P=H[:-2,:-2];B=H[:-2,-2:];C=H[-2:,-2:];D0=(H@H)[:-2,:-2]-P@P;exact=B@B.conj().T
  z=2j;F=np.linalg.inv(z*np.eye(n)-H)[:-2,:-2];F2=np.linalg.inv(z*np.eye(n-2)-P-B@np.linalg.solve(z*np.eye(2)-C,B.conj().T))
  err=max(np.linalg.norm(D0-exact)/max(1,np.linalg.norm(exact)),max(0,-np.min(np.linalg.eigvalsh(D0))),np.linalg.norm(F-F2),max(0,np.linalg.matrix_rank(exact,tol=1e-8)-2))
  test(f'proj_{n}_{j}','projection',err,1e-9,M(4,41,53,97)+G(186,187,200)+Q(51,106,179))
# actual GR interface regularization: independent geometric base single center, two traces
from scipy.integrate import quad
cur=[]
for kap in (.1,1.,3.):
 for eps in (.1,.01,.001,.0001):
  # x=eps*sinh(u) yields stable integral
  lim=np.arcsinh(1/eps)
  val=quad(lambda u:-2*kap/np.cosh(u)**2,-lim,lim,epsabs=1e-11)[0]; exact=-4*kap/np.sqrt(1+eps**2)
  test(f'gr_{kap}_{eps}','interface_curvature',abs(val-exact),1e-9,M(38,39,47)+G(43,191))
  cur.append(dict(kappa=kap,epsilon=eps,integral=val,exact=exact))
pd.DataFrame(cur).to_csv(D/'curvature.csv',index=False)
# Inventory: explicit mapping, no claim untested rows were computed
inv=pd.read_csv(D/'baseline_inventory.csv')
inv['R2_test_families']=[';'.join(sorted(maps[(r.domain,r.no)])) for r in inv.itertuples()]
inv['R2_status']=np.where(inv.R2_test_families!='','REPRESENTATIVE_TEST','NOT_TESTED_R2')
inv.to_csv(D/'inventory500.csv',index=False,encoding='utf-8-sig')
t=pd.DataFrame(rows);t.to_csv(D/'tests.csv',index=False);print(t.groupby('family').passed.agg(['count','sum']));print(inv.groupby(['domain','R2_status']).size());print('maxerr',t.groupby('family').error.max());print(pd.DataFrame(spec).query('mu==1 and kappa==1 and n==320').to_string(index=False));print(pd.DataFrame(sc).query('mu==1 and kappa==1 and g==2').to_string(index=False))
