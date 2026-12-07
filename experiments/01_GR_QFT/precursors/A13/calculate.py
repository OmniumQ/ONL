import numpy as np, json, math
from scipy.integrate import solve_ivp
from pathlib import Path
from scipy.special import gamma
import mpmath as mp
mp.mp.dps=60
out={}
# epsilon=1-v/c; dimensionless mass-energy scalings
out['relativity']=[]
for e in ['0.1','0.01','0.001','0.000001','0.000000001','1e-12','1e-18']:
    x=mp.mpf(e); G=1/mp.sqrt(2*x-x*x)
    out['relativity'].append(dict(eps=e,gamma=float(G),proper_time_ratio=float(1/G),E_over_Mc2={str(a):float(x**a*G) for a in [0,.5,1]}))
# actual expanding scalar background, reduced Planck units. Same initial rho.
rho0=3e-4; H0=math.sqrt(rho0/3)
models=[('quadratic',1.,0.),('quartic',0.,1e6),('mixed',1.,2/rho0)]
out['FLRW']=[]; out['spectator']=[]
for name,m,lam in models:
    m2=m*m
    A=math.sqrt(2*rho0/m2) if lam==0 else math.sqrt(4*rho0/(m2+math.sqrt(m2*m2+4*lam*rho0)))
    def V(x):return .5*m2*x*x+.25*lam*x**4
    def rho(x,v):return .5*v*v+V(x)
    def rhs(t,y):
        a,x,v,H=y
        return [a*H,v,-3*H*v-m2*x-lam*x**3,-.5*v*v]
    def stop(t,y):return y[0]-2
    stop.terminal=True;stop.direction=1
    omega0=math.sqrt(m2+3*lam*A*A)
    sol=solve_ivp(rhs,[0,300],[1,A,0,H0],rtol=2e-10,atol=2e-13,method='DOP853',max_step=.3/max(1,omega0),events=stop,dense_output=True)
    assert sol.success and len(sol.t_events[0])
    tend=sol.t[-1]; a,x,v,H=sol.y[:,-1]; rr=rho(x,v)
    rhos=rho(sol.y[1],sol.y[2]); constraint=np.max(np.abs(3*sol.y[3]**2-rhos)/rhos)
    ww=-1-math.log(rr/rho0)/(3*math.log(a))
    # log-a averaged curvature trace / density, R/rho=1-3w
    entry=dict(model=name,m=m,lam=lam,initial_amplitude=A,initial_H=H0,initial_curvature_mass=omega0,elapsed=tend,rho_ratio=float(rr/rho0),H_ratio=float(H/H0),effective_w=ww,mean_R_over_rho_log_a=1-3*ww,relative_constraint_error=float(constraint),final_field=float(x))
    out['FLRW'].append(entry)
    # conformally rescaled quantum spectator mode, xi=1/6, v=a*chi. No backreaction.
    for k in [.9,2.0]:
      for coupling in [0.,.4/(A*A)]:
        def Om2(t):
            a,x,_,_=sol.sol(t)
            return k*k+a*a*coupling*x*x
        Om0=math.sqrt(Om2(0)); u0=1/math.sqrt(2*Om0)
        def mode(t,y):
            a,x,_,H=sol.sol(t); u,du=y
            return [du,-H*du-Om2(t)/a**2*u]
        ms=solve_ivp(mode,[0,tend],[complex(u0),-1j*Om0*u0],rtol=2e-9,atol=1e-11,method='DOP853',max_step=.25/max(1,omega0,k))
        u,du=ms.y[:,-1]; Om=math.sqrt(Om2(tend)); up=a*du
        # instantaneous conformal basis. For no interaction exactly conformal vacuum.
        n=abs(up+1j*Om*u)**2/(2*Om)
        W=(u*up.conjugate()-u.conjugate()*up)/1j
        out['spectator'].append(dict(model=name,k=k,coupling_g2=coupling,n=float(n),wronskian_error=float(abs(W-1))))
# Exact QFT time-dependent single oscillator in flat space: external periodic mass-squared modulation.
out['flat_quantum_mode']=[]
T=20*math.pi
for w in [1.,2.,10.]:
  for E2 in [.8,4.]:
    def om2(t):return E2+.4*math.cos(w*t)**2
    O0=math.sqrt(om2(0)); f0=1/math.sqrt(2*O0)
    def rhs(t,y):return [y[1],-om2(t)*y[0]]
    s=solve_ivp(rhs,[0,T],[complex(f0),-1j*O0*f0],method='DOP853',rtol=2e-10,atol=2e-12,max_step=.12/w)
    f,df=s.y[:,-1]; Of=math.sqrt(om2(T)); n=abs(df+1j*Of*f)**2/(2*Of); W=(f*df.conjugate()-f.conjugate()*df)/1j
    out['flat_quantum_mode'].append(dict(omega=w,k2_plus_m2=E2,n=float(n),wronskian_error=float(abs(W-1))))
# high-frequency finite energy: phi=A*cos(wt); A=A0 or A0/w; kinetic mean
out['high_freq_energy']=[dict(omega=w,constant_amplitude_K=.25*w*w,fixed_energy_amplitude=1/w,scaled_amplitude_K=.25) for w in [1,10,100,1000]]
# old trajectory speed dimensionless
s=np.linspace(0,2*np.pi,100000,endpoint=False); a=.4
speed=np.sqrt((-np.sin(s)-2*a*np.sin(2*s))**2+np.cos(s)**2)
out['trajectory']={'max_speed_over_Romega':float(speed.max()),'max_frequency_Hz_at_R_1um':299792458/(2*np.pi*1e-6*float(speed.max()))}
# scalar mass shift for prior nonlinear waveform, average square
out['nonlinear_mass']=[dict(a=a,lambda_=l,mean_phi_sq=(1+a*a)/2,delta_mass_sq=3*l*(1+a*a)/2,mean_cubic=3*a/4) for a in [0,.4,.8] for l in [.1,.5,1]]
out['mass_velocity_example']={'base_m2':1,'effective_m2':1.87,'mass_ratio':math.sqrt(1.87),'fixed_p_over_c':1,'v_over_c_original':1/math.sqrt(2),'v_over_c_effective':1/math.sqrt(2.87)}
Path(__file__).with_name('results.json').write_text(json.dumps(out,indent=2))
for k,v in out.items(): print(k, json.dumps(v,ensure_ascii=False))
