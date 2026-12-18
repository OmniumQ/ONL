import sympy as s
import math,json,numpy as np
from pathlib import Path
p=Path(__file__).parent
t,x,y,z=s.symbols('t x y z',real=True);e=s.Symbol('eps',positive=True); m,g,xi,R=s.symbols('m g xi R',real=True)
# Maxwell pure gauge test F=dA, A=d Lambda
coords=[t,x,y,z];Lam=e*s.sin(t/e)*x*y; A=[s.diff(Lam,c) for c in coords];F=s.Matrix(4,4,lambda i,j:s.simplify(s.diff(A[j],coords[i])-s.diff(A[i],coords[j])))
# Dirac Clifford algebra (mostly-minus) exact
I=s.I;I2=s.eye(2);O=s.zeros(2);pauli=[s.Matrix([[0,1],[1,0]]),s.Matrix([[0,-I],[I,0]]),s.diag(1,-1)]; gam=[s.diag(1,1,-1,-1)]+[O.row_join(P).col_join((-P).row_join(O)) for P in pauli];eta=s.diag(1,-1,-1,-1)
checks=[gam[i]*gam[j]+gam[j]*gam[i]-2*eta[i,j]*s.eye(4) for i in range(4) for j in range(4)]
# Lorentz invariant mass shell; variable mass 4-force orthogonality differs: p·dp/dtau=m dm/dtau (c=1, mostly minus)
# One-loop phi^4 beta convention V=lambda phi^4/4!, weak-coupling calculation.
lam0=.1; rg=[{'mu_over_mu0':v,'lambda_1loop':lam0/(1-3*lam0*math.log(v)/(16*math.pi**2))} for v in [1,10,100,1000,1e6]]
# Two scalar fields with bilinear mixing; positivity requires |offdiag|<sqrt(m1²*m2²).
portal=[]
for q in [0,.1,.5,1.,2.,2.1]:
 eig=np.linalg.eigvalsh([[1,q],[q,4]])
 portal.append({'offdiag_mass2':q,'eigenvalues':eig.tolist(),'stable_positive':bool(eig.min()>0)})
# Schur complement, exact derivative expansion: G^{-1} = p²+m² - g²/(p²+M²)
p2=s.Symbol('p2',real=True);M=s.Symbol('M',positive=True)
expr=p2+m*m-g*g/(p2+M*M)
# Rindler curvature and FLRW scalar curvature symbolic identities
# FRW conservation for perfect fluid: rho~a^-3(1+w)
a,w=s.symbols('a w',positive=True);rho=a**(-3*(1+w));continuity=s.simplify(a*s.diff(rho,a)+3*(1+w)*rho)
# scalar/tensor gravity kinetic normalization for F=1-xi phi²
phi=s.Symbol('phi',real=True);ff=1-xi*phi**2;Z=s.factor(1/ff+s.Rational(3,2)*(s.diff(ff,phi)/ff)**2)
result={'Maxwell_pure_gauge_F':str(F),'Clifford_anticommutators_pass':all(c==s.zeros(4) for c in checks),'FLRW_continuity_residual':str(continuity),'QFT_phi4_RG':rg,'bilinear_portal':portal,'Schur_inverse_expansion':str(s.series(expr,p2,0,3)),'nonminimal_Einstein_frame_Z':str(Z),'F_and_Z_phi_sqrt_Nb_xi_8_51':{'F':float(ff.subs({xi:s.Rational(8,51),phi:math.sqrt(.6335453401820732)})),'Z':float(Z.subs({xi:s.Rational(8,51),phi:math.sqrt(.6335453401820732)}))}}
assert F==s.zeros(4) and result['Clifford_anticommutators_pass'] and continuity==0
(p/'symmetries.json').write_text(json.dumps(result,indent=2,ensure_ascii=False));print(json.dumps(result,indent=2))
