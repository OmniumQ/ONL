import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq
import csv, math
H0=67.36*1000/3.085677581491367e22; c=299792458.; G=6.67430e-11
rho0=3*H0**2*c*c/(8*np.pi*G); hubble_gyr=1/H0/(365.25*86400*1e9)
r=.000092; m=.3153; L=1-r-m; q=.3153-.1200/.6736**2
rows=[]
for ab in [1e-6,1e-12,1e-30]:
    Nb=np.log(ab); xb=ab**-3
    b=(r*ab**-4+m*xb+L)/(xb-1)**2
    for s in [.7,1.,2.,10.]:
        def D(N):
            x=np.exp(-3*N); return r*np.exp(-4*N)+m*x+L-b*(x-1)**2-s*max(1-x,0)**4
        def dD(N):
            x=np.exp(-3*N); return -4*r*np.exp(-4*N)-3*m*x+6*b*x*(x-1)-12*s*x*max(1-x,0)**3
        def integ(a,z,left=False,right=False,tol=1e-10):
            # Endpoint singularities removed with a sin^2 map; root-near expansion protects cancellation.
            def fn(u):
                sn=np.sin(u); cs=np.cos(u); N=a+(z-a)*sn**2
                if right and z-N<1e-8:
                    dist=(z-a)*cs**2; den=-dD(z)*dist
                elif left and N-a<1e-8:
                    dist=(z-a)*sn**2; den=dD(a)*dist
                else: den=D(N)
                return 2*(z-a)*sn*cs/np.sqrt(den)
            return quad(fn,0,np.pi/2,epsabs=tol,epsrel=tol,limit=350)[0]*hubble_gyr
        Nt=brentq(D,0,20,xtol=1e-14)
        age=integ(Nb,0,left=True); turn=integ(0,Nt,right=True); full=2*(age+turn)
        future=age+2*turn
        age2=integ(Nb,0,left=True,tol=1e-8); turn2=integ(0,Nt,right=True,tol=1e-8)
        def fp(x): return -2*b*(x-1)+4*s*max(1-x,0)**3
        def fpp(x): return -2*b-12*s*max(1-x,0)**2
        xt=np.exp(-3*Nt)
        cs_today=fpp(1)/q; cs_turn=xt*fpp(xt)/(q+fp(xt)); cs_bounce=xb*fpp(xb)/(q+fp(xb))
        xcross=1+q/(2*b); across=xcross**(-1/3)
        rows.append(dict(a_bounce=ab,b=b,s=s,a_turn=np.exp(Nt),age_Gyr=age,turn_Gyr=turn,next_bounce_Gyr=future,period_Gyr=full,positive_rho_at_bounce_Jm3=rho0*(r*ab**-4+m*xb+L),enthalpy_at_bounce_Jm3=-rho0*dD(Nb)/3,Hdot_bounce_s2=H0**2*dD(Nb)/2,cs2_today=cs_today,cs2_turn=cs_turn,cs2_bounce=cs_bounce,a_enthalpy_zero=across,quad_difference_Gyr=max(abs(age-age2),abs(turn-turn2))))
with open('/mnt/data/ONL_D1_YENI/replay/ONL_D1_R7/results.csv','w') as f:
    w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
print('rho0',rho0,'Hubble Gyr',hubble_gyr,'q',q,'Lambda',3*H0**2*L/c**2)
for row in rows: print(' '.join(f'{k}={v:.9g}' for k,v in row.items()))
