import numpy as np, sympy as sp, csv, json
from scipy.integrate import solve_ivp, quad_vec
from scipy.linalg import expm
from scipy.special import jv
from pathlib import Path
out=Path(__file__).resolve().parent
X=np.array([[0,1],[1,0]],complex); Y=np.array([[0,-1j],[1j,0]],complex); Z=np.diag([1,-1]).astype(complex); I=np.eye(2,dtype=complex)
s=sp.symbols('s',real=True); a=sp.symbols('a',real=True)
x=sp.cos(s)+a*sp.cos(2*s); y=sp.sin(s)
mean3=sp.simplify(sp.integrate(sp.expand(x**3),(s,0,2*sp.pi))/(2*sp.pi))
assert sp.simplify(mean3-3*a/4)==0
# u(s) dimensionless. All times in units of total observation time T=1; gT=1.
def vec(s,case):
    if case=='uniform_linear': return np.array([np.cos(s),np.sin(s)])
    if case=='phase_mod_linear': return np.array([np.cos(s+1.3*np.sin(s)),np.sin(s+1.3*np.sin(s))])
    u=np.array([np.cos(s)+.4*np.cos(2*s),np.sin(s)])
    return u if case=='asymmetric_linear' else u+.5*u**3

def H(s,case):
    x,y=vec(s,case); return (x*X+y*Y)/2

def sim(m,case):
    omega=2*np.pi*m
    sol=solve_ivp(lambda s,v:(-1j/omega*H(s,case)@v.reshape(2,2)).ravel(),(0,2*np.pi),I.ravel(),method='DOP853',rtol=2e-13,atol=2e-15)
    assert sol.success
    U1=sol.y[:,-1].reshape(2,2)
    U=np.linalg.matrix_power(U1,m)
    # polar numerical reunitarization; report original drift.
    drift=np.linalg.norm(U.conj().T@U-I)
    u,_,vh=np.linalg.svd(U); U=u@vh
    mean=quad_vec(lambda s:vec(s,case),0,2*np.pi,epsabs=1e-12)[0]/(2*np.pi)
    Uavg=expm(-1j*(mean[0]*X+mean[1]*Y)/2)
    pe=float(abs(U[1,0])**2)
    # stable infidelity: squared nonidentity Pauli coefficients for unitary
    inf=float(sum(abs(np.trace(P@U)/2)**2 for P in [X,Y,Z]))
    diff=float(np.linalg.norm(U-Uavg,ord=2))
    return dict(case=case,cycles=m,omega=omega,mean_x=float(mean[0]),mean_y=float(mean[1]),excitation=pe,entanglement_infidelity=inf,avg_limit_infidelity=float(np.sin(np.linalg.norm(mean)/2)**2),operator_error_vs_average=diff,unitarity_drift=float(drift))
rows=[sim(m,c) for c in ['uniform_linear','asymmetric_linear','asymmetric_cubic','phase_mod_linear'] for m in [1,10,100,1000,10000]]
# uniform linear analytical rotating frame exact: U(T)=(-1)^m exp[-i/2 (X-omega Z)]
for r in rows:
    if r['case']=='uniform_linear':
        omega=r['omega']; h=np.sqrt(1+omega**2); expected=np.sin((1/(h+omega))/2)**2
        assert abs(r['entanglement_infidelity']-expected)<1e-11,(r,expected)
# direction rates of source coordinates (before constitutive map)
sgrid=np.linspace(0,2*np.pi,100001); xx=np.cos(sgrid)+.4*np.cos(2*sgrid); yy=np.sin(sgrid)
dx=-np.sin(sgrid)-.8*np.sin(2*sgrid);dy=np.cos(sgrid)
rate=(xx*dy-yy*dx)/(xx*xx+yy*yy)
# coherent accumulation vs zero average leading order; Pauli twirl not involved
summary={'symbolic_cubic_mean':str(mean3),'phase_mod_mean_x':float(-jv(1,1.3)), 'asymmetric_source_radius_minmax':[float(np.hypot(xx,yy).min()),float(np.hypot(xx,yy).max())],'asymmetric_angular_rate_over_omega_minmax':[float(rate.min()),float(rate.max())], 'phase_mod_rate_over_omega_minmax':[-.3,2.3], 'rows':rows}
(out/'results.json').write_text(json.dumps(summary,indent=2),encoding='utf-8')
with (out/'results.csv').open('w',newline='') as f:
 w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
print(json.dumps(summary,indent=2))
# Four spin-1/2 total-spin-zero logical qubit.
z0=np.array([1,0],complex); z1=np.array([0,1],complex)
sing=(np.kron(z0,z1)-np.kron(z1,z0))/np.sqrt(2)
trip0=(np.kron(z0,z1)+np.kron(z1,z0))/np.sqrt(2)
tripp=np.kron(z0,z0); tripm=np.kron(z1,z1)
V=np.column_stack([np.kron(sing,sing),(np.kron(tripp,tripm)-np.kron(trip0,trip0)+np.kron(tripm,tripp))/np.sqrt(3)])
from functools import reduce
res=[float(np.linalg.norm(sum(reduce(np.kron,[P if k==j else I for k in range(4)]) for j in range(4))@V)) for P in [X,Y,Z]]
assert max(res)<1e-14 and np.linalg.norm(V.conj().T@V-I)<1e-14

def unit(m,case,g):
    sol=solve_ivp(lambda s,v:(-1j*g/(2*np.pi*m)*H(s,case)@v.reshape(2,2)).ravel(),(0,2*np.pi),I.ravel(),method='DOP853',rtol=2e-13,atol=2e-15)
    a,_,b=np.linalg.svd(np.linalg.matrix_power(sol.y[:,-1].reshape(2,2),m));return a@b

dfs=[]
for case in ['uniform_linear','asymmetric_cubic','phase_mod_linear']:
    for d in [0,.01,.05,.1]:
        U=reduce(np.kron,[unit(1000,case,g) for g in [1+d,1-d,1+d,1-d]])
        A=V.conj().T@U@V
        fe=abs(np.trace(A)/2)**2
        leak=1-np.trace(A.conj().T@A).real/2
        dfs.append({'case':case,'relative_mismatch':d,'logical_infidelity_including_leakage':max(0,float(1-fe)),'average_leakage':max(0,float(leak))})
summary['dfs_collective_residual_XYZ']=res;summary['dfs']=dfs
(out/'results.json').write_text(json.dumps(summary,indent=2),encoding='utf-8')
with (out/'dfs.csv').open('w',newline='') as f:
 w=csv.DictWriter(f,fieldnames=list(dfs[0]));w.writeheader();w.writerows(dfs)
print('DFS',json.dumps(dfs,indent=2),'residual',res)
