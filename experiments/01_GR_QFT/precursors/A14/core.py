import sympy as s, numpy as np, json, csv, math
from scipy.integrate import solve_ivp, quad
from scipy.linalg import expm
from pathlib import Path
D=Path(__file__).parent; out={}; rows=[]
def rec(domain,name,formula,result,note=''):
 rows.append(dict(domain=domain,topic=name,formula=formula,result=str(result),scope=note))
r,th,t,x,y,z=s.symbols('r theta t x y z',real=True); e=s.symbols('epsilon',positive=True)
# Schwarzschild geometry directly with diagonal metric, rs=1, exterior
f=1-1/r; coords=[t,r,th,z]; g=s.diag(-f,1/f,r*r,r*r*s.sin(th)**2); inv=g.inv()
C=[[[s.simplify(sum(inv[i,l]*(s.diff(g[l,k],coords[j])+s.diff(g[l,j],coords[k])-s.diff(g[j,k],coords[l]))/2 for l in range(4))) for k in range(4)] for j in range(4)] for i in range(4)]
Ric=s.Matrix(4,4,lambda j,k:s.trigsimp(s.simplify(sum(s.diff(C[i][j][k],coords[i])-s.diff(C[i][j][i],coords[k])+sum(C[i][i][l]*C[l][j][k]-C[i][k][l]*C[l][j][i] for l in range(4)) for i in range(4)))))
assert Ric==s.zeros(4); rec('GR','Schwarzschild vakum Einstein denklemi','R_mu nu',Ric,'Exterior chart')
# direct curvature for spherical metrics via orthonormal components
K=s.simplify(s.diff(f,r,2)**2+4*(s.diff(f,r)/r)**2+4*((1-f)/r**2)**2);rec('GR','Kretschmann','f"²+4(f\'/r)²+4((1-f)/r²)²',K)
rec('GR','Olay ufku limitleri','r=1±eps; K', [s.limit(K.subs(r,1+d*e),e,0) for d in [-1,1]])
rec('GR','Merkez tekilliği','r=eps; valuation',s.simplify(K.subs(r,e)))
rec('GR','Eddington-Finkelstein','det [[-f,1],[1,0]]',s.det(s.Matrix([[-f,1],[1,0]])))
rec('GR','Foton küresi','d(f/r²)/dr=0',s.solve(s.diff(f/r**2,r),r))
# timelike circular orbit L²=r²/(2r-3); derivative zero at r=3
L2=r*r/(2*r-3);rec('GR','ISCO','d L²/dr=0',s.solve(s.diff(L2,r),r),'physical r>1.5 gives r=3')
for a in [0,.5,.9,.999]:
 rec('GR','Kerr horizons a/M='+str(a),'r±/M=1±sqrt(1-a²)',[1-np.sqrt(1-a*a),1+np.sqrt(1-a*a)])
rec('GR','Kerr critical horizon','a/M=1-eps; difference',s.series(2*s.sqrt(2*e-e**2),e,0,3))
rec('GR','Hawking temperature scaling','T_H(M)/T_H(1)=1/M at M=2,10',[.5,.1],'Semiclassical Schwarzschild formula, no new physics')
rec('GR','Area entropy scaling','S_BH(M)/S_BH(1)=M²',[4,100])
rec('GR','ADM Hamiltonian constraint de Sitter','Kij=-H hij, R3=0, K²-KijKij=6H²',9-3,'H=1, Lambda=3')
rec('GR','FLRW radiation','rho(a=2)/rho(a=1)=2^-4',2**-4)
rec('GR','FLRW dust','rho(a=2)/rho(a=1)=2^-3',2**-3)
rec('GR','Newtonian limit','Phi=-M/r, radial laplacian',s.simplify(s.diff(-1/r,r,2)+2/r*s.diff(-1/r,r)),'r>0')
rec('GR','Linearized TT wave','hxx=-hyy=A cos(t-z), box h',s.simplify(-s.diff(s.cos(t-z),t,2)+s.diff(s.cos(t-z),z,2)))
# exact two-field FLRW equal total initial energy; solve amplitude by root formula
rho0=.01125; back=[]
for k in [0,.2,1,4]:
 for lam in [0,1]:
  # phi0^2 solves .25 lam y²+.5(1+k)y=rho0; stable expression
  a0=np.sqrt(2*rho0/(.5*(1+k)+np.sqrt(.25*(1+k)**2+lam*rho0)))
  def parts(q):
   p,b,dp,db,H,lnA=q; d=p-b; V=.5*p*p+1.125*b*b+.5*k*d*d+.25*lam*d**4; F=k*d+lam*d**3
   return .5*(dp*dp+db*db)+V,p+F,2.25*b-F
  q0=[a0,0,0,0,np.sqrt(rho0/3),0]; assert abs(parts(q0)[0]-rho0)<1e-14
  def rhs(t,q):
   p,b,dp,db,H,lnA=q;rho,F1,F2=parts(q);return [dp,db,-3*H*dp-F1,-3*H*db-F2,-.5*(dp*dp+db*db),H]
  sol=solve_ivp(rhs,[0,10],q0,rtol=2e-11,atol=2e-13,dense_output=True); Q=sol.sol(np.linspace(0,10,1001)); rho=parts(Q)[0];p,b,dp,db,H,lnA=Q[:,-1]
  back.append(dict(kappa=k,lambda4=lam,phi0=a0,initial_rho=rho0,a_final=np.exp(lnA),rho_ratio=rho[-1]/rho0,source_free_energy_fraction=(.5*db*db+1.125*b*b)/rho[-1],constraint=float(np.max(abs(3*Q[4]**2-rho)/rho))))
out['equal_energy_fields']=back; rec('GR','Coupled scalars equal initial rho','Friedmann + two KG fields',back,'Physical test fields, not implied by ONL')
# QFT free scalar canonical modes, Dirac Clifford, gauge invariance, correlation and source shift
I=np.eye(2); X=np.array([[0,1],[1,0]],complex);Y=np.array([[0,-1j],[1j,0]]);Z=np.diag([1.,-1.]);O=np.zeros((2,2)); gam=[np.block([[I,O],[O,-I]])]+[np.block([[O,q],[-q,O]]) for q in [X,Y,Z]]; et=np.diag([1,-1,-1,-1]);res=max(np.linalg.norm(gam[i]@gam[j]+gam[j]@gam[i]-2*et[i,j]*np.eye(4)) for i in range(4) for j in range(4));assert res<1e-12;rec('QFT','Dirac Clifford algebra','16 anticommutators max residual',res,'Mostly minus signature here')
# Dirac mass shell inverse identity
p=[3,.5,1,2]; sl=gam[0]*p[0]-sum(gam[i]*p[i] for i in range(1,4));p2=p[0]**2-sum(q*q for q in p[1:]);rec('QFT','Dirac propagator numerator','(slash p-m)(slash p+m)-(p²-m²)I',np.linalg.norm((sl-np.eye(4))@(sl+np.eye(4))-(p2-1)*np.eye(4)))
N=30; b=np.diag(np.sqrt(np.arange(1,N)),1); comm=b@b.T-b.T@b;rec('QFT','CCR finite Fock truncation','[a,a†] on first N-1 states; last boundary', (np.linalg.norm(comm[:-1,:-1]-np.eye(N-1)),comm[-1,-1]),'Finite truncation not exact full algebra')
rec('QFT','Wick theorem Gaussian','<x⁴> / variance²',quad(lambda x:x**4*np.exp(-x*x/2)/np.sqrt(2*np.pi),-np.inf,np.inf)[0])
rec('QFT','Gaussian generating functional','log Z[J]-log Z[0]=J²/(2m²)',.5*2**2/3**2,'Euclidean zero-dimensional Gaussian, m=3,J=2')
# local gauge invariance pure gauge and Ward tree vertex
chi=x*x*y+t*z;A=[s.diff(chi,q) for q in [t,x,y,z]];F=s.Matrix(4,4,lambda i,j:s.diff(A[j],[t,x,y,z][i])-s.diff(A[i],[t,x,y,z][j]));assert F==s.zeros(4);rec('QFT','U(1) gauge invariance','F=d(dchi)',F)
q=[.4,.2,-.1,.3];slash=lambda p:gam[0]*p[0]-sum(gam[i]*p[i] for i in range(1,4));rec('QFT','Ward tree identity','q_mu gamma^mu=[S^-1(p+q)-S^-1(p)]',np.linalg.norm(slash(q)-(slash(np.array(p)+q)-slash(p))))
rec('QFT','Kallen-Lehmann positive measure','p² sum wi/(p²+mi²), w=.7,.3; m²=1,4',[(k,float(k*k*(.7/(k*k+1)+.3/(k*k+4)))) for k in [1,10,100,1000]])
rec('QFT','Higher derivatives','1/[p²(1+p²/M²)] partial fractions, z=p²',s.apart(1/(x*(1+x/4)),x),'Negative residue, not a UV solution')
rec('QFT','Renormalization group phi4 1-loop','lambda(mu)=lambda0/(1-3 lambda0 log(mu)/(16pi²))',[(mu,.1/(1-3*.1*np.log(mu)/(16*np.pi**2))) for mu in [1,10,1000]],'Perturbative 4D real scalar convention lambda/4!')
rec('QFT','Optical theorem finite S matrix','S=exp(i X theta); T=(S-I)/i; i(T†-T)=T†T',float(np.linalg.norm((lambda T:1j*(T.conj().T-T)-T.conj().T@T)((expm(1j*.7*X)-I)/1j))))
# source shifts in potential, retained linear terms
n=s.sqrt(2);V=x*x/2+x**4/4;rec('QFT','Field shift Taylor exact','V(n+u)',s.expand(V.subs(x,n+x)))
# local current continuity for complex plane wave
omega,k=s.symbols('omega k',real=True);phi=s.exp(s.I*(k*x-omega*t)); j0=s.simplify(s.I*(s.conjugate(phi)*s.diff(phi,t)-phi*s.diff(s.conjugate(phi),t))); jx=s.simplify(-s.I*(s.conjugate(phi)*s.diff(phi,x)-phi*s.diff(s.conjugate(phi),x)));rec('QFT','Noether U(1) continuity','partial_t j0+partial_x jx',s.simplify(s.diff(j0,t)+s.diff(jx,x)))
# Floquet monodromy stable vs resonance selected oscillator, true numerical integration
flo=[]
for om in [1,2,10]:
 for b0 in [.8,3.8,4.0]:
  period=np.pi/om
  def rhs(t,m):return (np.array([[0.,1.],[-(b0+.4*np.cos(om*t)**2),0.]])@m.reshape(2,2)).ravel()
  M=solve_ivp(rhs,[0,period],np.eye(2).ravel(),rtol=1e-11,atol=1e-13).y[:,-1].reshape(2,2);flo.append(dict(omega=om,base=b0,mu=max(0.,np.log(max(abs(np.linalg.eigvals(M))))/period),symplectic_residual=abs(np.linalg.det(M)-1)))
out['floquet']=flo;rec('QFT','Floquet parametric amplification','monodromy per period',flo)
# quantum squeezed covariance physical positivity and number, Bogoliubov alpha beta
for rr in [.1,.5,1]:
 a,beta=np.cosh(rr),np.sinh(rr);rec('QFT','Bogoliubov transformation r='+str(rr),'|alpha|²-|beta|²; <N>',(a*a-beta*beta,beta*beta))
rec('QFT','Microcausality example massless 3+1','Pauli-Jordan support t²-r²=0; spacelike separation t=1,r=2',0,'Analytic known support; not proof for interacting QFT')
rec('QFT','Unruh effect','T=a/(2pi), a=1,2',[1/(2*np.pi),2/(2*np.pi)],'Standard formula, physical accelerated detector, not coordinate relabeling')
rec('QFT','EFT operator power counting','d=6, E/Lambda=.1: suppression',(0.1)**2)
# write
out['checks']=rows
with (D/'core_checks.csv').open('w',encoding='utf-8-sig',newline='') as f:
 w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
(D/'core.json').write_text(json.dumps(out,ensure_ascii=False,indent=2,default=str))
print('checks',len(rows));print(json.dumps(back,indent=2));print(json.dumps(flo,indent=2))
