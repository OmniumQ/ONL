from run import *
from scipy.special import lambertw
rows=[]
for mode in ['ONL','OMNL','OONL']:
 for strength in [.0,.45,.85]:
  n,layer,g,K,lam,w=build(mode,strength)
  for i,rate in enumerate(g):
   # One shared origin in each run, with conditional scale and branch orientation.
   o=2.75;h=1/(1+rate);beta=.2+.1*rate;sigma=1 if i%2==0 else -1
   a,b,c=2,1,1;d=a+b+c;ref,_=kernel(a,b,c,lam,w)
   def fn(x):
    y=abs(x-o)/h;t=y-beta+float(lambertw(beta*math.exp(beta-y)).real);t=max(0.,t);z=math.exp(-t);p0=(1-z)**2*(z+2)/2;p1=-math.expm1(-3*t);p2=(2+3*z+z**3)/2
    return p0**a*p1**b*p2**c*float(w@np.exp(-lam*t))/(h*(1+beta*z))
   val,est=quad(fn,o,np.inf,epsabs=2e-10,epsrel=2e-10) if sigma==1 else quad(fn,-np.inf,o,epsabs=2e-10,epsrel=2e-10)
   val/=3**d;rows.append(dict(mode=mode,strength=strength,branch=i,orientation=sigma,origin=o,h=h,beta=beta,field=val,reference=ref,relative_error=abs(val-ref)/ref))
pd.DataFrame(rows).to_csv('dynamic_charts.csv',index=False);print('dynamic charts',len(rows),'max relative',max(r['relative_error'] for r in rows))
