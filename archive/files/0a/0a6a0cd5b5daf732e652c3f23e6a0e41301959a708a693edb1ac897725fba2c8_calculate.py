import sympy as s
import numpy as np
from scipy.integrate import solve_ivp, quad
from scipy.linalg import expm
from scipy.special import ndtr
from scipy.optimize import brentq
from itertools import product
import csv,json, pathlib, math
D=pathlib.Path(__file__).parent
e,t,u,x=s.symbols('epsilon t u x', real=True); n=2+t+t**2
rows=[]
def add(k,name,model,old,new,kind): rows.append(dict(no=k,area=name,model=model,fixed=str(old),dynamic=str(new),classification=kind))
# I = invariant under consistent rebase; D = new selected model; R = retained information / representation
I='Değişmez'; R='Temsil / ek bilgi'; DYN='Yeni dinamik / koşul'
add(1,'Aritmetik','x=n+e; x-n',e,s.simplify(n+e-n),I)
A=[-2,-1,0,1,2]; B=[1,2,3,4,5]; add(2,'Kümeler','A+3; merkez 3 lifini üçle',len(A),len(B)+2,R)
add(3,'Kombinatorik','4 bağımsız yerel kaynak; 3 etiket/koordinat',3**4,3**4,I)
a=s.sqrt(2); b=2+3*s.I; add(4,'Soyut cebir','taşınmış toplama x+y-n ve çarpma n+(x-n)(y-n)',s.expand((a+e)*b),s.expand((n+(a+e+n-n)*(b+n-n))-n),I)
pr=list(s.primerange(1,101)); add(5,'Sayılar teorisi','n=sqrt(2), asal etiket p-n, ters eşleme',len(pr),len(set([p-s.sqrt(2) for p in pr])),I)
add(6,'Modüler aritmetik','84 mod 30; kaydırılmış temsil +17',84%30,(84-17)%30, R) # restore by +17 mod30
M=s.diag(1,e,e**2); add(7,'Lineer cebir','M ve koordinat kayması; rütbe aynı',M.rank(),M.rank(),I)
B=s.Matrix([[1,1],[1,1+e**2]]); add(8,'Matris teorisi','kaynağa göre Jacobian sabit',B.det(),B.det(),I)
add(9,'Reel analiz','f(x)=x²; x->n=sqrt(2)',0,s.limit(x*x,x,s.sqrt(2)),R)
f=x**3-2*x+1; xt=3*t*t+2*t+1; ut=xt-n
add(10,'Diferansiyel hesap','x=3t²+2t+1; n=2+t+t²; t=2; (x\',u\')',s.diff(xt,t).subs(t,2),s.diff(ut,t).subs(t,2),R)
add(11,'İntegral','integral_0^1 x² dx; u=x-n, n=2',s.integrate(x*x,(x,0,1)),s.integrate((u+2)**2,(u,-2,-1)),I)
# Stable cancellation across multiple centers, exact integer representation
add(12,'Sayısal analiz','(n+1e-6)-n, n=10^12; symbolic residual',float(1e12+1e-6)-1e12,s.Rational(1,10**6),R)
add(13,'Trigonometri','z=(cos θ,sin θ), phase θ= t+1.3 sin t; θ\' at π',1,1-1.3,DYN)
add(14,'Projektif geometri','1/(x-n), x=n+e² for complex n',e**-2,s.simplify(1/(b+e**2-b)),I)
add(15,'Topoloji','translate 4D split center',3**4,3**4,I)
add(16,'Cebirsel topoloji','translate split line; H0 rank',3,3,I)
add(17,'Kompleks analiz','Log branch at z=-1+iε; shifted coordinate z=n+u',s.I*s.pi,s.I*s.pi,I)
add(18,'Olasılık','1000 independent events; p fixed .001 vs alternating .0002,.0018',-np.expm1(1000*np.log1p(-.001)),-np.expm1(500*(np.log1p(-.0002)+np.log1p(-.0018))),DYN)
# dynamic Bayesian threshold
mu=2; p=.01; th=np.log((1-p)/p)/(2*mu); risk=lambda h:(1-p)*ndtr(-mu-h)+p*ndtr(h-mu)
add(19,'İstatistik','Gaussian means ±2, prior .01; adaptive Bayes threshold',risk(0),risk(th),DYN)
ps=np.array([.2,.5,.3]); add(20,'Bilgi teorisi','three labels relabelled at moving source',-sum(ps*np.log2(ps)),-sum(ps*np.log2(ps)),I)
add(21,'Ölçü teorisi','delta atom shifted with origin; integral of local u² over [-1,1] plus atom 0.5 at center',s.Rational(2,3),s.integrate((x-2)**2,(x,1,3))+s.Rational(1,2)*0,I)
add(22,'Fonksiyonel analiz','L² translation of exp(-x²); norm squared',np.sqrt(np.pi/2),quad(lambda x:np.exp(-2*(x-3.5555222)**2),-np.inf,np.inf)[0],I)
# ODE active tracking with source target 2+sin(omega*t), tau=.05; steady amplitude
omega=20.; tau=.05; gain=1/np.sqrt(1+(omega*tau)**2); lag=np.arctan(omega*tau)
add(23,'ODE','tau*x_dot=n(t)-x; n=2+sin(20t), steady amplitude',0,gain,DYN)
# PDE change variables in heat, advective correction u_t= D u_yy + n_dot u_y; compare Gaussian peak
add(24,'PDE','heat Gaussian width sqrt(1+2t), physical peak x=0; n(t)=3t, t=1',0,-3,R)
# dynamical feedback n(x)=a*x - b*x^3; dot x=n-x; bistability
add(25,'Dinamik sistemler','x_dot=n(x)-x, n=1.5x-x³; equilibrium roots', '[0]',s.solve(s.Rational(1,2)*x-x**3,x),DYN)
L=np.array([[1,-1,0],[-1,3,-2],[0,-2,2]],float); p0=np.array([1.,0,0]); L2=np.array([[2,-2,0],[-2,3,-1],[0,-1,1]],float)
add(26,'Graf teorisi','two time-dependent edge weights, t=.5+.5; probability vector',expm(-L)@p0,expm(-L2*.5)@expm(-L*.5)@p0,DYN)
add(27,'Spektral analiz','A=diag(1,4); active coupling g=1; smallest eigenvalue',1,np.linalg.eigvalsh([[1,1],[1,4]])[0],DYN)
add(28,'Fourier analizi','translate sin x by n=π/3; Fourier sine/cos coefficients','(1,0)',(np.cos(np.pi/3),np.sin(np.pi/3)),R)
add(29,'Dağılımlar','D H(x-n); test function exp(-x²), n=2',1,np.exp(-4),DYN)
add(30,'Konveks analiz','f=(x-n)²+|x-n|, translate n=sqrt(2); min value',0,0,I)
add(31,'Optimizasyon','min (x-n)², n=sqrt(7)',0,s.sqrt(7),R)
add(32,'Mantık','x=n+ε, exact x=n vs standard part of residual=0','false/true','false/true',I)
add(33,'Kategori teorisi','translation is bijection; maps from 3-label fiber to 2 values factoring quotient',2,sum(len(set(a))==1 for a in product([0,1],repeat=3)),I)
add(34,'Tensör cebiri','A⊗A rank under invertible rebase Jacobian',9,s.kronecker_product(M,M).rank(),I)
# CTMC switching with same integrated rates but not commute, 2-state A/B
Qa=np.array([[-2,2],[.2,-.2]]); Qb=np.array([[-.2,.2],[2,-2]])
add(35,'Stokastik süreçler','two-state CTMC, initial 0, half-time regimes A,B; final p1, reverse order',(np.array([1.,0])@expm(.5*Qa)@expm(.5*Qb))[1],(np.array([1.,0])@expm(.5*Qb)@expm(.5*Qa))[1],DYN)
add(36,'İnterpolasyon','linear interpolation f(x)=2x+1 at x=2.1111; moving reference n=2',np.interp(2.1111,[2,3],[5,7]),np.interp(.1111,[0,1],[5,7]),I)
add(37,'Diferansiyel geometri','moving chart y=x-n(t) in flat (t,x) metric; Riemann curvature',0,0,I)
add(38,'Asimptotik analiz','n(t)=2+ε sin(t/ε); n->2 but average (dn/dt)^2',0,quad(lambda z:np.cos(z)**2,0,2*np.pi)[0]/(2*np.pi),DYN)
add(39,'Tekillik teorisi','F(u,v)=u² v/(u⁴+v²); n=(sqrt2,π), path v=u²; translated limit',s.Rational(1,2),s.simplify(e**2*e**2/(e**4+e**4)),I)
# algorithm tracking dynamic optimum: gradient update x+=eta(n-x), target step; moving source exact evaluation vs iterative
add(40,'Algoritmalar','target n=3.5555222; 10 gradient steps eta=.5 from 0; vs direct known target',3.5555222*(1-.5**10),3.5555222,R)
with (D/'results.csv').open('w',encoding='utf-8-sig',newline='') as f:
 w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
# focused dynamic source response and nonlinear feedback; same external disturbance
omega=20.; T=20*np.pi/omega
out={}
for tau in [.1,.05,.01,.001]:
 g=1/np.sqrt(1+(omega*tau)**2); out[str(tau)]={'amplitude':g,'phase_deg':np.degrees(np.arctan(omega*tau)),'rms_tracking_error':omega*tau*g/np.sqrt(2)}
# moving source feedback n(x)=kx-x³, equilibrium and relaxation rate
st=[]
for k in [0,.5,1,1.5,2]:
 roots=[0.] if k<=1 else [-np.sqrt(k-1),0.,np.sqrt(k-1)]
 st.append({'k':k,'equilibria':[(float(x),float(k-1-3*x*x)) for x in roots]})
# source chosen from complex disk to cancel complex disturbance; limited tracking versus fixed control
# H=(Re[b-n]X+Im[b-n]Y)/2; rotating b=e^(i omega t), n= filtered b. exact rotating field solution at full periods
# U=exp(-i omega T Z/2) exp[-i T(A X-omega Z)/2]; phase of b-n irrelevant to trace
T=1.; omega=2*np.pi*10
q=[]
for tau in [None,.1,.01,.001,.0001]:
 amp=1 if tau is None else omega*tau/np.sqrt(1+(omega*tau)**2)
 delta=T*amp**2/(2*(np.sqrt(omega**2+amp**2)+omega))
 q.append({'tau':tau,'residual_amplitude':amp,'infidelity':np.sin(delta)**2})
# compare fixed threshold and dynamic prior with same observations
out2={'tracking':out,'feedback':st,'qec_coherent_control':q,'bayes':{'threshold':th,'fixed_risk':risk(0),'adaptive_risk':risk(th)},'graph_commutator_norm':np.linalg.norm(L@L2-L2@L),'counts':{k:sum(r['classification']==k for r in rows) for k in [I,R,DYN]}}
# Independent numerical verification of rotating-frame analytical formula, steady-state controller assumed.
X=np.array([[0,1],[1,0]],complex); Y=np.array([[0,-1j],[1j,0]],complex)
for record in q[:4]:
 amp=record['residual_amplitude']
 U=solve_ivp(lambda t,v:(-1j*amp/2*(np.cos(omega*t)*X+np.sin(omega*t)*Y)@v.reshape(2,2)).ravel(),[0,T],np.eye(2,dtype=complex).ravel(),rtol=1e-11,atol=1e-13).y[:,-1].reshape(2,2)
 V=U-np.trace(U)/2*np.eye(2)
 record['numerical_infidelity']=float(np.linalg.norm(V)**2/2)
 record['unitarity_residual']=float(np.linalg.norm(U.conj().T@U-np.eye(2)))
 assert abs(record['numerical_infidelity']-record['infidelity'])<1e-10
(D/'details.json').write_text(json.dumps(out2,indent=2,ensure_ascii=False));print(json.dumps(out2,indent=2,ensure_ascii=False));print('rows',len(rows))
