import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
import csv
r=.000092; m=.3153; L=1-r-m
rows=[]
for ab in [1e-6,1e-12,1e-30]:
    Nb=np.log(ab); xb=ab**-3; base=r*ab**-4+m*xb+L
    b=base/(xb-1)**2
    for s in [.7,1.,2.,10.]:
        def D(N):
            x=np.exp(-3*N);return r*np.exp(-4*N)+m*x+L-b*(x-1)**2-s*max(1-x,0)**4
        def der(N):
            x=np.exp(-3*N);return -4*r*np.exp(-4*N)-3*m*x+6*b*x*(x-1)-12*s*x*max(1-x,0)**3
        Nt=brentq(D,0,20,xtol=1e-14)
        for name,N0,S,target,direction in [('bounce',Nb,base,1.,1),('turn',Nt,1.,-min(.5,Nt),-1)]:
            def fun(t,y):return [y[1],der(N0+y[0])/(2*S)]
            def event(t,y):return y[0]-target
            event.terminal=True;event.direction=direction
            sol=solve_ivp(fun,(0,100),[0.,0.],events=event,rtol=1e-11,atol=1e-13,method='DOP853',max_step=.05)
            err=max(abs(h*h-D(N0+n)/S) for n,h in sol.y.T)
            rows.append(dict(a_bounce=ab,s=s,endpoint=name,reached=bool(len(sol.t_events[0])),scaled_constraint_error=err,final_scaled_H=sol.y[1,-1]))
with open('/mnt/data/ONL_D1_YENI/replay/ONL_D1_R7/endpoint_check.csv','w') as f:
    w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
print('count',len(rows),'maxerr',max(r['scaled_constraint_error'] for r in rows),'reached',sum(r['reached'] for r in rows))
