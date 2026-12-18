from fractions import Fraction as F
import csv, json, math, pathlib
import mpmath as mp
import numpy as np
p=pathlib.Path(__file__).resolve().parent
mp.mp.dps=60
checks=[]
def check(group,case,err,tol=0):
    checks.append(dict(group=group,case=case,error=str(err),tolerance=str(tol),passed=bool(err<=tol)))
def save(name,rows):
    with (p/name).open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
# Projection: exact arithmetic, variable weights, arbitrary constant shifts.
rows=[]
for n in (2,3,5,16,64):
    w=[F(i+1,n*(n+1)//2) for i in range(n)]; f=[F((-1)**i*(i+2),i+1) for i in range(n)]
    avg=lambda x:sum(a*b for a,b in zip(w,x))
    Q=lambda x:[a-avg(x) for a in x]
    for k in (0,31,52,123,200):
        c=F(10**k); q=Q([a+c for a in f]); err=max(abs(a-b) for a,b in zip(q,Q(f)))
        check('projection_shift',f'{n}/{k}',err);check('projection_idempotence',f'{n}/{k}',max(abs(a-b) for a,b in zip(Q(q),q)));check('projection_zero_mean',f'{n}/{k}',abs(avg(q)))
        rows.append(dict(n=n,shift_exponent=k,error=str(err)))
save('projection.csv',rows)
# Dimensionless low energy FLRW family: H_m^2=rho_m0/(3 Mpl^2); H_m=Mpl=1. No observed Lambda as an input.
r=mp.mpf('0.000092')/mp.mpf('0.3153'); rows=[]
for Ls in ('0','0.01','0.1','0.5','1','2','3','10'):
    L=mp.mpf(Ls)
    H=lambda a:mp.sqrt(a**-3+r*a**-4+L)
    Hd=lambda a:-mp.mpf('1.5')*a**-3-2*r*a**-4
    for afs in ('1','10','100','1000'):
        ai=mp.mpf('.001'); af=mp.mpf(afs); lo,hi=mp.log(ai),mp.log(af)
        # dV = a^3/H d log a; common unit comoving volume
        def integ(f):return mp.quad(lambda x:mp.exp(3*x)/H(mp.exp(x))*f(mp.exp(x)),[lo,(lo+hi)/2,hi])
        V=integ(lambda a:1); avg=lambda f:integ(f)/V
        gb=avg(lambda a:24*H(a)**2*(H(a)**2+Hd(a)))
        gb_b=8*(af**3*H(af)**3-ai**3*H(ai)**3)/V
        tavg=avg(lambda a:-3*a**-3)
        var=avg(lambda a:9*a**-6)-tavg**2
        traceless=avg(lambda a:mp.mpf(3)/4*(3*a**-3+4*r*a**-4)**2)
        delta=3*L-tavg/4
        delta2=mp.mpf(3)/8*(gb+2*traceless-var/6)
        rel=lambda a,b:abs(a-b)/max(1,abs(a),abs(b))
        check('GB_boundary',f'{Ls}/{afs}',rel(gb,gb_b),mp.mpf('1e-45'))
        check('GB_constraint',f'{Ls}/{afs}',rel(delta**2,delta2),mp.mpf('1e-40'))
        rows.append(dict(L=Ls,a_initial=str(ai),a_final=afs,OmegaLambda=float(L/(1+r+L)),GB=float(gb),GB_boundary=float(gb_b),Delta=float(delta),Delta_squared_reconstructed=float(delta2),GB_asymptotic=float(24*L**2),rel_constraint_error=float(rel(delta**2,delta2))))
save('FLRW_flux.csv',rows)
# Phase transition: step in vacuum value, diagnostic fixed geometry, no claim of self consistent backreaction.
L=mp.mpf('2'); H=lambda a:mp.sqrt(a**-3+r*a**-4+L)
rows=[]
for at in (mp.mpf('.001'),mp.mpf('.01'),mp.mpf('.1'),mp.mpf('1')):
    ai=mp.mpf('.0001')
    def vol(a,b):return mp.quad(lambda x:mp.exp(3*x)/H(mp.exp(x)),[mp.log(a),mp.log(b)])
    pre=vol(ai,at)
    for af in (mp.mpf('2'),mp.mpf('10'),mp.mpf('100')):
        total=vol(ai,af); frac=pre/total
        check('phase_volume',f'{at}/{af}',max(0,-frac,frac-1))
        rows.append(dict(a_transition=float(at),a_final=float(af),pre_fraction=float(frac),post_residual_per_unit_jump=float(-frac)))
save('phase_history.csv',rows)
# Spectral filter Euclidean toy on a periodic finite lattice, not nonlinear covariant gravity.
rows=[]
for n in (16,64,256):
    k=2*np.pi*np.fft.fftfreq(n); lam=4*np.sin(k/2)**2
    for m in (.001,.01,.1,1):
        w=lam/(lam+m*m)
        check('filter_constant',f'{n}/{m}',abs(w[0]))
        check('filter_positive_contraction',f'{n}/{m}',max(0.,-w.min(),w.max()-1))
        rows.append(dict(n=n,m=m,zero_mode=w[0],first_mode=w[1],max_mode=w.max()))
save('filter.csv',rows)
# Uniform vacuum shift and radiative hierarchy, natural units GeV; reference rho= (2.25 meV)^4 only for comparison.
rows=[]; Mpl=mp.mpf('2.435e18'); rho=mp.mpf('2.25e-12')**4
for M in map(mp.mpf,('0.000511','125','1000','1e6','1e12','1e16')):
    rows.append(dict(M_GeV=float(M),matter_M4_over_ref=float(M**4/rho),mixed_M6_over_Mpl2_ref=float(M**6/Mpl**2/rho),mixed_M8_over_Mpl4_ref=float(M**8/Mpl**4/rho)))
save('loop_scales.csv',rows)
# Moving mean: d(P_t f)/dt = P_t f' + covariance with log weight derivative.
# Algebraic toy with integer weights w_i(t)=i+1+t(i+1)^2, normalized.
rows=[]
for n in (2,3,5,16):
    for t in map(F,('0','1/10','1','10','100')):
        w=[F(i+1)+t*(i+1)**2 for i in range(n)]; wd=[F((i+1)**2) for i in range(n)]
        f=[F((-1)**i*(i+1))+t*F(i+1,2) for i in range(n)]; fd=[F(i+1,2) for i in range(n)]
        W=sum(w); Wd=sum(wd); V=sum(a*b for a,b in zip(w,f)); Vd=sum(a*b+c*d for a,b,c,d in zip(w,fd,wd,f))
        direct=(Vd*W-V*Wd)/W**2; mean=V/W; avgfd=sum(a*b for a,b in zip(w,fd))/W
        connection=sum(d*(a-mean) for d,a in zip(wd,f))/W
        check('moving_mean',f'{n}/{t}',abs(direct-avgfd-connection)); rows.append(dict(n=n,t=str(t),mean=str(mean),derivative=str(direct),connection=str(connection),missing_connection_error=float(abs(connection))))
save('moving_mean.csv',rows)
# Early-cutoff dependence of GB integral. Not a UV-complete or singularity-resolved FLRW model.
rows=[]; L=mp.mpf('2'); H=lambda a:mp.sqrt(a**-3+r*a**-4+L)
for ais in ('0.1','0.01','0.001','0.0001','0.00001'):
    ai=mp.mpf(ais)
    for afs in ('10','100','1000'):
        af=mp.mpf(afs); lo,hi=mp.log(ai),mp.log(af)
        V=mp.quad(lambda x:mp.exp(3*x)/H(mp.exp(x)),[lo,(lo+hi)/2,hi]); gb=8*(af**3*H(af)**3-ai**3*H(ai)**3)/V
        rows.append(dict(a_initial=ais,a_final=afs,GB=float(gb),late_limit=96.))
save('cutoff.csv',rows)
save('checks.csv',checks)
summary=dict(total=len(checks),passed=sum(c['passed'] for c in checks),groups={g:sum(c['group']==g for c in checks) for g in sorted({c['group'] for c in checks})},mp_digits=mp.mp.dps,scope='finite-window FLRW consistency, not independent prediction or quantum loop computation')
(p/'summary.json').write_text(json.dumps(summary,indent=2))
print(summary)
