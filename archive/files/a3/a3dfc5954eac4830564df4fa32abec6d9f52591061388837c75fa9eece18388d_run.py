import sympy as s, numpy as np, math, csv, json
from pathlib import Path
from scipy.integrate import solve_ivp, quad
from scipy.linalg import expm
from scipy.special import ndtr
from itertools import product
D=Path(__file__).parent
rows=[]; extra={}; t,u,v,w,x,y,z=s.symbols('t u v w x y z',real=True); e=s.symbols('epsilon',positive=True); n=2+t*t; a=1+t*t; J=s.Matrix([[1,0],[s.diff(n,t)+s.diff(a,t)*u,a]])
eta=s.diag(-1,1); G=J.T*eta*J
# actual curvature from metric, independent of asserted coordinate invariance

def geom(g,coords):
 d=len(coords); inv=g.inv().applyfunc(s.simplify)
 C=[[[s.simplify(sum(inv[i,l]*(s.diff(g[l,k],coords[j])+s.diff(g[l,j],coords[k])-s.diff(g[j,k],coords[l]))/2 for l in range(d))) for k in range(d)] for j in range(d)] for i in range(d)]
 Ric=s.Matrix(d,d,lambda j,k:s.simplify(sum(s.diff(C[i][j][k],coords[i])-s.diff(C[i][j][i],coords[k])+sum(C[i][i][l]*C[l][j][k]-C[i][k][l]*C[l][j][i] for l in range(d)) for i in range(d))))
 return C,Ric,s.simplify(s.trace(inv*Ric))
C,Ric,R=geom(G,[t,u]); assert Ric==s.zeros(2)
# four dimensional de Sitter moving chart x=u+t², y=v,z=w
J4=s.eye(4); J4[1,0]=2*t; gd=J4.T*s.diag(-1,s.exp(2*t),s.exp(2*t),s.exp(2*t))*J4
Cd,Rd,Rscalar=geom(gd,[t,u,v,w]); assert Rscalar==12 and (Rd-3*gd).applyfunc(s.simplify)==s.zeros(4)
extra['geometry']={'flat_metric':str(G),'flat_R':str(R),'flat_Gamma_u_tt':str(C[1][0][0]),'deSitter_R':str(Rscalar),'deSitter_Ricci_residual':str((Rd-3*gd).applyfunc(s.simplify)),'deSitter_det':str(s.simplify(gd.det()))}
# Explicit time dependent basis in quantum mechanics (mode/subspace test)
X=np.array([[0,1],[1,0]],complex); Y=np.array([[0,-1j],[1j,0]],complex); Z=np.diag([1.,-1.]); H=Z/2
th=lambda t:2*t+.4*np.sin(3*t); dth=lambda t:2+1.2*np.cos(3*t); U=lambda t:np.cos(th(t)/2)*np.eye(2)-1j*np.sin(th(t)/2)*Y
qout={}
for connection in [True,False]:
 def rhs(t,p):
  V=U(t); h=V.conj().T@H@V-(dth(t)*Y/2 if connection else 0)
  return -1j*h@p
 res=solve_ivp(rhs,[0,1],np.array([1.,0.],complex),rtol=2e-12,atol=2e-14)
 p=U(1)@res.y[:,-1]; qout[str(connection)]={'excited_probability':float(abs(p[1])**2),'norm_error':float(abs(np.vdot(p,p)-1)),'state_error':float(np.linalg.norm(p-np.array([np.exp(-.5j),0])))}
assert qout['True']['state_error']<1e-10
extra['quantum_basis']=qout
# same L2 source intensity: force a harmonic field mode, exact coherent state n=|int J exp(it)dt|²/2
T=2*np.pi; drives=[]
for om in [.5,1,1.1,2,5,10,50]:
 norm=quad(lambda t:np.cos(om*t)**2,0,T,epsabs=1e-10,limit=500)[0]; amp=1/np.sqrt(norm)
 re=quad(lambda t:amp*np.cos(om*t)*np.cos(t),0,T,epsabs=1e-10,limit=500)[0]; im=quad(lambda t:amp*np.cos(om*t)*np.sin(t),0,T,epsabs=1e-10,limit=500)[0]
 N=(re*re+im*im)/2
 sol=solve_ivp(lambda t,q:[q[1],-q[0]+amp*np.cos(om*t)],[0,T],[0.,0.],rtol=1e-10,atol=1e-12)
 en=np.dot(sol.y[:,-1],sol.y[:,-1])/2
 drives.append(dict(omega=om,source_L2=1,occupation=N,energy_classical=en,residual=abs(en-N)))
assert max(d['residual'] for d in drives)<1e-8; extra['driven_mode']=drives
# angle distribution null beam gas stress at fixed rho=1: ± each axis; net momentum zero
stress=[]
for d in [2,3,4,10,100,1000]:
 isot=np.ones(d)/d; beam=np.r_[1.,np.zeros(d-1)]
 stress.append(dict(d=d,isotropic_pressure=1/d,beam_trace=float(beam.sum()),isotropic_trace=float(isot.sum()),beam_anisotropy=float(np.linalg.norm(beam-isot))))
extra['direction_stress']=stress
# independent two dynamical scalar fields, passive coordinate source vs physical field; GR exact homogeneous model, no external source
# V=.5*m1² phi²+.5*m2² s²+.5*k(phi-s)² +lambda/4*(phi-s)^4. MbarP=1.
back=[]
for kappa in [0,.2,1,4]:
 for lam in [0,1]:
  m1,m2=1.,1.5
  def parts(q):
   p,b,dp,db,h,lna=q; d=p-b; V=.5*m1*m1*p*p+.5*m2*m2*b*b+.5*kappa*d*d+.25*lam*d**4; f=kappa*d+lam*d**3
   rho=.5*(dp*dp+db*db)+V; return rho,m1*m1*p+f,m2*m2*b-f
  q0=np.array([.15,0,0,.0,0,0.]);q0[4]=np.sqrt(parts(q0)[0]/3)
  def rhs(t,q):
   p,b,dp,db,h,lna=q; rho,F1,F2=parts(q);return [dp,db,-3*h*dp-F1,-3*h*db-F2,-.5*(dp*dp+db*db),h]
  sol=solve_ivp(rhs,[0,10],q0,rtol=2e-10,atol=2e-12,dense_output=True); Q=sol.sol(np.linspace(0,10,1001)); rho=parts(Q)[0]; err=np.max(abs(3*Q[4]**2-rho)/rho)
  p,b,dp,db,h,lna=Q[:,-1]; es=.5*(db*db+m2*m2*b*b)
  back.append(dict(kappa=kappa,lam=lam,a_final=float(np.exp(lna)),rho_ratio=float(rho[-1]/rho[0]),source_field_energy_fraction=float(es/rho[-1]),constraint=float(err),max_source_amplitude=float(np.max(abs(Q[1])))))
assert max(r['constraint'] for r in back)<1e-7; extra['conservative_two_fields']=back
# UV infinite modes: coherent displacement alpha_j=j^-p, omega_j=j; compare finite occupation and energy
spect=[]
for p in [.5,.75,1,1.25,2]:
 for N in [10,100,1000,10000,100000]:
  j=np.arange(1,N+1,dtype=float); spect.append(dict(p=p,N=N,number=float(np.sum(j**(-2*p))),energy=float(np.sum(j**(1-2*p)))))
extra['infinite_modes']=spect
# 40 domains, two explicit calculations each; I=unchanged, R=refinement, D=selected different dynamics/measurement.
def add(i,name,ge,gr,qe,qr,kind,note=''):
 rows.append(dict(no=i,area=name,GR_test=ge,GR_result=str(gr),QFT_test=qe,QFT_result=str(qr),classification=kind,note=note))
I='Kovaryant/değişmez'; F='Temsil/ölçek'; DYN='Ek fiziksel dinamik/istatistik'
add(1,'Aritmetik','source shifted radial coordinate n=sqrt(2), r=n+eps; r-n',s.simplify(s.sqrt(2)+e-s.sqrt(2)),'complex field n=2+3i, phi=n+eps²; phi-n',s.simplify(2+3*s.I+e**2-(2+3*s.I)),I)
add(2,'Kümeler','4D local source fiber cardinality',3**4,'2 complex coordinates =4 real coordinates; sign fiber',3**4,F,'Only labels, not physical states')
add(3,'Kombinatorik','4D symmetric metric independent entries',math.comb(5,2),'4 real scalar symmetric mass matrix entries',math.comb(5,2),I)
L=s.Matrix([[s.cosh(t),s.sinh(t)],[s.sinh(t),s.cosh(t)]])
add(4,'Soyut cebir','Lorentz L^T eta L-eta',s.simplify(L.T*eta*L-eta),'rotation of Pauli commutator at t=1',np.linalg.norm((U(1).conj().T@X@U(1))@(U(1).conj().T@Y@U(1))-(U(1).conj().T@Y@U(1))@(U(1).conj().T@X@U(1))-2j*U(1).conj().T@Z@U(1)),I)
pr=list(s.primerange(1,101)); add(5,'Sayılar teorisi','prime coordinate labels translated sqrt(2); distinct',len(set(j-s.sqrt(2) for j in pr)),'prime Fourier labels shifted by integer 5 and recovered',sum(s.isprime((j+5)-5) for j in range(1,101)),I,'Number labels only')
add(6,'Modüler aritmetik','angular chart theta+2pi*3; cos difference',s.simplify(s.cos(t+6*s.pi)-s.cos(t)),'periodic momentum labels under translation by 8 lattice sites',np.exp(2j*np.pi*3*8/8),I)
add(7,'Lineer cebir','moving flat metric rank at t=1,u=1',G.subs({t:1,u:1}).rank(),'unitary rotation of diag(1,eps,eps²); rank over extension',s.diag(1,e,e**2).rank(),I)
add(8,'Matris teorisi','moving flat metric determinant',s.factor(G.det()),'source-dependent two-mode mass matrix determinant, k=.2',np.linalg.det([[1.2,-.2],[-.2,2.45]]),DYN,'GR coordinate density; QFT physical spring coupling')
add(9,'Reel analiz','Schwarzschild lapse at r=1±eps',tuple(s.factor(1-1/(1+j*e)) for j in [-1,1]),'source-local mass-shell denominator ±eps',(-1/e,1/e),F)
add(10,'Diferansiyel hesap','x=n+a*u, u=t, xdot at t=2',s.diff(n+a*t,t).subs(t,2),'quartic expansion about source sqrt(2), V" at source',s.diff(x*x/2+x**4/4,x,2).subs(x,s.sqrt(2)),I)
add(11,'İntegral','volume integral x² dx [0,1] moving chart t=1',s.integrate((3+2*u)**2*2,(u,-s.Rational(3,2),-1)),'unit L² force resonant occupation',drives[1]['occupation'],DYN,'QFT driven oscillator')
add(12,'Sayısal analiz','gamma near light speed eps=1e-18 stable',1/math.sqrt(2e-18-1e-36),'energy difference sqrt(1+eps²)-1 eps=1e-10',1e-20/(math.sqrt(1+1e-20)+1),F)
add(13,'Trigonometri','arbitrary angle theta=t+1.3sin(t); derivative at pi',s.diff(t+s.Rational(13,10)*s.sin(t),t).subs(t,s.pi),'phase rotation generator at t=1',float(dth(1)/2),F)
add(14,'Projektif geometri','r=1/eps; Schwarzschild invariant',12*e**6,'UV massive Euclidean propagator',e**2/(1+e**2),F)
add(15,'Topoloji','translated split 4D source chart components',3**4,'continuous direction sphere S³ vs 81 discrete labels',3**4,F,'Changing physical topology requires independent assumption')
add(16,'Cebirsel topoloji','sphere S² Euler characteristic',1+1,'complex nonzero phase circle Euler characteristic',1-1,I)
add(17,'Kompleks analiz','horizon logarithm jump',2*s.pi*s.I,'mass shell +/- i eps at pole',(1/(s.I*e),1/(-s.I*e)),F)
add(18,'Olasılık','independent rare events 1e-6, N=1e6',-np.expm1(1e6*np.log1p(-1e-6)),'resonantly driven coherent vacuum P(n>=1)',-np.expm1(-drives[1]['occupation']),DYN)
mu=2;p=.01;h=np.log((1-p)/p)/(2*mu); risk=lambda h:(1-p)*ndtr(-mu-h)+p*ndtr(h-mu)
add(19,'İstatistik','hypothetical binary observational classifier p=.01, dynamic threshold',risk(h),'same Gaussian likelihood threshold (not quantum law)',h,DYN)
add(20,'Bilgi teorisi','source label entropy [.2,.5,.3]',-sum(p*np.log2(p) for p in [.2,.5,.3]),'pure coherent state von Neumann entropy (finite exact density)',0,F,'No physical storage capacity inferred')
add(21,'Ölçü teorisi','pullback measure sqrt(abs(det g))',s.sqrt(-G.det()).simplify(),'positive spectral measure .7δ1+.3δ4, G(0)',.7+.3/4,I)
add(22,'Fonksiyonel analiz','L2 normalized function translation, norm squared',quad(lambda q:np.exp(-2*(q-2)**2),-np.inf,np.inf)[0],'unitary basis transformed norm error',qout['True']['norm_error'],I)
add(23,'ODE','two homogeneous fields k=1,lambda=0 expansion',back[4]['a_final'],'driven oscillator exact vs ODE occupation discrepancy',max(d['residual'] for d in drives),DYN)
# moving scalar wave phi=sin(x-t), x=u+t²; D_t=partial_t-2t partial_u
f=s.sin(u+t*t-t); Dt=lambda f:s.diff(f,t)-2*t*s.diff(f,u)
add(24,'PDE','wave equation pulled back x=u+t²',s.simplify(-Dt(Dt(f))+s.diff(f,u,2)),'KG mode omega²=k²+m² with m=1',s.simplify(-(s.sqrt(x*x+1))**2+x*x+1),I)
add(25,'Dinamik sistemler','coupled field potential stationary at origin, Hessian k=1',np.linalg.eigvalsh([[2,-1],[-1,3.25]]),'quartic double well stationary points',s.solve(s.diff(x**4/4-x*x/2,x),x),DYN)
N=8; Gg=2*np.eye(N)-np.roll(np.eye(N),1,axis=0)-np.roll(np.eye(N),-1,axis=0); P=np.roll(np.eye(N),3,axis=0)
add(26,'Graf teorisi','cyclic lattice relabeling norm residual',np.linalg.norm(P.T@Gg@P-Gg),'same periodic graph Laplacian zero mode',np.linalg.eigvalsh(Gg)[0],I,'Discretization only')
add(27,'Spektral analiz','null ray stress spectrum d=3 isotropic vs beam',([1/3]*3,[1,0,0]),'two-mode coupled mass eigenvalues k=1',np.linalg.eigvalsh([[2,-1],[-1,3.25]]),DYN)
add(28,'Fourier analizi','fast source derivative mean square',quad(lambda q:np.cos(q)**2,0,2*np.pi)[0]/(2*np.pi),'equal-intensity resonant vs off-resonant drive',[(q['omega'],q['occupation']) for q in drives],DYN)
add(29,'Dağılımlar','delta(x-n) test exp(-(x-n)^2) evaluated at n=2',float(np.exp(-(2-2)**2)),'Lorentzian delta regularization integral eps=.001',quad(lambda q:.001/(np.pi*(q*q+1e-6)),-np.inf,np.inf)[0],I)
add(30,'Konveks analiz','positive coupled potential Hessian k=1',np.linalg.eigvalsh([[2,-1],[-1,3.25]]),'V=phi²/2+phi⁴/4 minimum curvature',s.diff(x*x/2+x**4/4,x,2).subs(x,0),I)
add(31,'Optimizasyon','Schwarzschild photon sphere derivative f/r², rs=1',s.solve(s.diff((1-1/x)/x**2,x),x),'ground state quadratic coupled potential min',s.solve([2*x-y, -x+s.Rational(13,4)*y],[x,y]),I)
add(32,'Mantık','null invariant st(eps²)=0 but eps² nonzero',bool(e**2!=0),'nonzero amplitude eps² yields probability eps^4',e**4,F)
add(33,'Kategori teorisi','translations commute with composition, n1=2,n2=sqrt2',s.simplify((x+2+s.sqrt(2))-(x+(2+s.sqrt(2)))),'unitary composition U†U-I norm',np.linalg.norm(U(1).conj().T@U(1)-np.eye(2)),I)
add(34,'Tensör cebiri','4D de Sitter Ricci-3g',str((Rd-3*gd).applyfunc(s.simplify)),'rank tensor product two invertible 2x2 matrices',np.linalg.matrix_rank(np.kron(U(1),U(.5))),I)
Qa=np.array([[-2,2],[.2,-.2]]); Qb=np.array([[-.2,.2],[2,-2]]); p0=np.array([1.,0.])
add(35,'Stokastik süreçler','phenomenological two-regime CTMC p1 AB vs BA',((p0@expm(.5*Qa)@expm(.5*Qb))[1],(p0@expm(.5*Qb)@expm(.5*Qa))[1]),'Markovian qubit phase rate .01 over t=1',(1-np.exp(-.01))/2,DYN,'Not derived from GR or QFT')
add(36,'İnterpolasyon','linear scalar sampled x=2,3 in moving chart',np.interp(.1111,[0,1],[5,7]),'same physical interpolation after complex source subtract',complex(np.interp(.1111,[0,1],[5,7]),3),I)
add(37,'Diferansiyel geometri','moving flat R; moving de Sitter R',(R,Rscalar),'time dependent unitary basis excitation with/without connection',(qout['True']['excited_probability'],qout['False']['excited_probability']),I,'Omitting connection is not equivalent physics')
add(38,'Asimptotik analiz','eps sin(t/eps) derivative squared period avg',s.integrate(s.cos(t)**2,(t,0,2*s.pi))/(2*s.pi),'infinite modes alpha_j=j^-1: particle number finite energy grows',[(q['N'],q['number'],q['energy']) for q in spect if q['p']==1],F)
add(39,'Tekillik teorisi','horizon vs center Kretschmann rs=1',(12/(1+e)**6,12/e**6),'positive free propagator UV p²G ->',s.limit(x*x/(x*x+1),x,s.oo),F)
add(40,'Algoritmalar','exact moving coordinate inversion at t=2,u=3',s.simplify(((n+a*u)-n)/a).subs({t:2,u:3}),'Schrodinger integration error vs exact basis connection',qout['True']['state_error'],I)
assert len(rows)==40
with (D/'40_GR_QFT.csv').open('w',encoding='utf-8-sig',newline='') as f:
 wr=csv.DictWriter(f,fieldnames=list(rows[0]));wr.writeheader();wr.writerows(rows)
(D/'results.json').write_text(json.dumps({'40_pairs':rows,**extra},ensure_ascii=False,indent=2,default=str))
print(json.dumps(extra,ensure_ascii=False,indent=2,default=str))
