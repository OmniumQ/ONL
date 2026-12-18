import ast,csv,itertools as it
from pathlib import Path
import numpy as np
from scipy.linalg import eigh
p=Path(__file__).parent
src=p.parent/'ONL_DENEY8_R7'/'experiment.py'
# Import only model definition and helpers: no rerun of closed experiment.
a=ast.parse(src.read_text()); a.body=[n for n in a.body if isinstance(n,(ast.Import,ast.ImportFrom,ast.FunctionDef)) or isinstance(n,ast.Assign) and any(isinstance(t,ast.Name) and t.id in ('e','bary','lep','neutron','D') for t in n.targets)]
# e,bary,lep,neutron are separate semicolon statements in AST.
ns={'__file__':str(src)};exec(compile(a,str(src),'exec'),ns)
def evolve(H,x,t):
    w,V=eigh(H); return V@((V.conj().T@x)[:,None]*np.exp(-1j*w[:,None]*t))
def save(name,rows):
    with open(p/name,'w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
rows=[];t=np.linspace(0,12,481)
for E,g,omega in it.product([5,11,17],[.25,.5,1.],[8,32,128,512]):
    labels,o,_,X,Y,J,P=ns['build'](E);K=X+Y+J+2*P; D=1+np.abs(K).sum(1).max(); i=labels.index((E,0,0,0,0)); R=ns['reachable'](K,i); A=K[np.ix_(R,R)]/D; N=len(R); x=np.eye(len(labels))[:,i][R]; G=np.diag(o['geometry_energy'][R]/2); I=np.eye(N); T=g*np.sqrt(omega)*G; H=np.block([[A,T],[T,A+omega*I]]); Hphys=H+E*np.eye(2*N); y=np.r_[x,np.zeros(N)]; f=evolve(H,y,t); eff=evolve(A-g*g*G@G,x,t); naive=evolve(A,x,t); obs=np.r_[G.diagonal(),G.diagonal()]; q=obs@abs(f)**2; qe=G.diagonal()@abs(eff)**2; qn=G.diagonal()@abs(naive)**2; v=abs(f[N:])**2; energy=np.einsum('it,ij,jt->t',f.conj(),Hphys,f).real; charge=max(np.max(abs(np.r_[o[c][R],o[c][R]]@abs(f)**2)) for c in ['B','L','charge']); assert np.linalg.eigvalsh(Hphys)[0]>0 and charge==0
    # Exact resolvent at z=0 vs leading approximation; operator norm bound from Neumann series.
    S=A-T@np.linalg.solve(A+omega*I,T); delta=np.linalg.norm(S-(A-g*g*G@G),2); a_norm=np.linalg.norm(A,2); bound=g*g*np.linalg.norm(G,2)**2*a_norm/(omega-a_norm); assert delta<=bound+1e-12
    rows.append(dict(E=E,g=g,omega=omega,full=2*N,reduced=N,leak=v.sum(0).max(),obs_error_corrected=np.max(abs(q-qe)),obs_error_naive=np.max(abs(q-qn)),state_error_corrected=np.max(np.linalg.norm(f-np.vstack([eff,np.zeros_like(eff)]),axis=0)),energy_error=np.max(abs(energy-E)),norm_error=np.max(abs((abs(f)**2).sum(0)-1)),charge_error=charge,schur_error=delta,schur_bound=bound))
save('quantum.csv',rows)
for omega in [8,32,128,512]:
    r=[a for a in rows if a['omega']==omega];print(omega, {k: max(a[k] for a in r) for k in ['leak','obs_error_corrected','obs_error_naive','state_error_corrected','energy_error','norm_error','schur_error']},'wins',sum(a['obs_error_corrected']<a['obs_error_naive'] for a in r))
print('sizes',sum(r['full'] for r in rows),sum(r['reduced'] for r in rows))
# FLRW metric check using full cycle cosmic-time average; c=1, arbitrary inverse-time unit.
geo=[];theta=np.linspace(0,2*np.pi,16384,endpoint=False)
for k,w in it.product([.1,.3,1.],[8,32,128,512]):
    H=k*np.cos(theta); dH=-k*w*np.sin(theta); R=6*(dH+2*H**2); rho=3*H**2; pressure=-2*dH-3*H**2 # in units 8piG=1, Lambda=0
    geo.append(dict(k=k,omega=w,max_metric_deviation=np.expm1(2*k/w),Rmean=R.mean(),Rexpected=6*k*k,Rrms=np.sqrt(np.mean(R*R)),rho_mean=rho.mean(),pressure_mean=pressure.mean(),NEC_violation_fraction=np.mean(rho+pressure< -1e-12)))
    assert abs(R.mean()-6*k*k)<1e-10
save('geometry.csv',geo);print('geometry k=.3', [r for r in geo if r['k']==.3])
