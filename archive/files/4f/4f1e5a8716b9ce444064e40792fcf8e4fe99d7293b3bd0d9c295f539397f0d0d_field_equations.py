import sympy as s, json
from pathlib import Path
D=Path(__file__).parent
t=s.symbols('t',real=True); a=s.Function('a')(t); N=s.Function('N')(t); rho=s.Function('rho')(a); M2=s.symbols('M2',positive=True); ad=s.diff(a,t); add=s.diff(a,t,2)
# flat FLRW lapse and matter effective minisuperspace action, homogeneous barotropic fluid rho(a).
L=-3*M2*a*ad**2/N-N*a**3*rho
EN=s.simplify(s.diff(L,N));Ea=s.simplify(s.diff(L,a)-s.diff(s.diff(L,ad),t));p=-rho-a*s.diff(rho,a)/3
expectedN=3*M2*a*ad**2/N**2-a**3*rho
expectedA=3*M2*ad**2+6*M2*a*add+3*a*a*p
unitN={N:1,s.diff(N,t):0}
# compute full Ricci from 4D Christoffels at N=1
z=s.symbols('x y z'); coords=(t,*z);g=s.diag(-1,a*a,a*a,a*a);gi=g.inv();C=[[[s.simplify(sum(gi[i,l]*(s.diff(g[l,k],coords[j])+s.diff(g[l,j],coords[k])-s.diff(g[j,k],coords[l]))/2 for l in range(4))) for k in range(4)] for j in range(4)] for i in range(4)]
R=s.Matrix(4,4,lambda j,l:s.simplify(sum(s.diff(C[i][j][l],coords[i])-s.diff(C[i][j][i],coords[l])+sum(C[i][i][m]*C[m][j][l]-C[i][l][m]*C[m][j][i] for m in range(4)) for i in range(4))))
Rs=s.simplify(s.trace(gi*R));G=s.simplify(R-g*Rs/2);mix=s.simplify(gi*G)
div=[s.simplify(sum(s.diff(mix[i,j],coords[i])+sum(C[i][i][k]*mix[k,j]-C[k][i][j]*mix[i,k] for k in range(4)) for i in range(4))) for j in range(4)]
res={'Ricci':str(R),'Ricci_scalar':str(Rs),'Einstein_tensor':str(G),'Bianchi_divergence':[str(v) for v in div],'lapse_variation_residual':str(s.simplify(EN-expectedN)),'scale_variation_residual':str(s.simplify(Ea.subs(unitN)-expectedA)),'continuity_residual':str(s.simplify(s.diff(rho,t)+3*ad/a*(rho+p)))}
assert all(v=='0' for v in res['Bianchi_divergence']) and all(res[k]=='0' for k in ['lapse_variation_residual','scale_variation_residual','continuity_residual'])
(D/'field_equations.json').write_text(json.dumps(res,indent=2),encoding='utf8');print(json.dumps(res,indent=2))
