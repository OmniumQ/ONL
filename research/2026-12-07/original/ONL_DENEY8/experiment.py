import numpy as np, csv, itertools, json
from scipy.integrate import solve_ivp
from scipy.linalg import expm
from scipy.integrate import trapezoid
import sympy as s
from pathlib import Path
P=Path(__file__).parent
alpha=.0072973525693; a=(3-np.sqrt(3))/2-alpha/17; b=1-a; T=np.exp(-2*np.pi*a*b); kappa=np.pi*a; d=a/T
# symbolic source three-channel matrix, ordered Q,O,C
A,B,z=s.symbols('a b z', real=True); H=s.Matrix([[0,B,0],[B,0,A],[0,A,0]])
assert H.charpoly().all_coeffs()==[1,0,-A*A-B*B,0]
assert H*s.Matrix([A,0,-B])==s.zeros(3,1)
assert s.simplify((H**3-(A*A+B*B)*H))==s.zeros(3)
# Full matrix and Fourier representation: exact unitary FFT convention.
rows=[]; closures=[]; stat=[]; ts=np.linspace(0,1.5,301)
for N in [9,17,33,65]:
    k=np.rint(np.fft.fftfreq(N)*N).astype(int); o=np.zeros(N,complex); o[0]=1
    eig=4*d*np.sin(np.pi*k/N)**2
    def Hf(t,w):
        q=np.zeros(N,complex); c=q.copy()
        q[1]=np.exp(-1j*w*t)/np.sqrt(2); q[-1]=q[1].conjugate()
        c[2]=np.exp(-2j*w*t)/np.sqrt(2); c[-2]=c[2].conjugate()
        return np.diag(eig)+kappa*(b*(np.outer(q,o)+np.outer(o,q.conj()))+a*(np.outer(c,o)+np.outer(o,c.conj())))
    # static invariant subspace 3 and direct transfer bound no detunings (separate source model)
    j=np.arange(N); V=np.column_stack([np.ones(N)/np.sqrt(N),np.sqrt(2/N)*np.cos(2*np.pi*j/N),np.sqrt(2/N)*np.cos(4*np.pi*j/N)])
    L=2*np.eye(N)-np.roll(np.eye(N),1,axis=0)-np.roll(np.eye(N),-1,axis=0)
    h=d*L+kappa*V@np.array([[0,b,a],[b,0,0],[a,0,0]])@V.T
    hr=V.T@h@V; init=V[:,0]; err=max(np.linalg.norm(expm(-1j*h*t)@init-V@expm(-1j*hr*t)@np.array([1,0,0])) for t in [0,.2,.7,1.5])
    stat.append(dict(N=N,static_rank=3,rotating_rank=5,static_error=err,zero_mode_coupling=np.linalg.norm(h@init),gap_unscaled=4*np.sin(np.pi/N)**2,gap_fixed_circumference=4*N*N*np.sin(np.pi/N)**2))
    S={0,1,2,N-1,N-2}; sizes=[len(S)]
    while len(S)<N:
        new=S|{(i-j+l)%N for i in S for j in S for l in S}; sizes.append(len(new));
        if new==S:break
        S=new
    closures.append(dict(N=N,sizes=';'.join(map(str,sizes))))
    for w,g in itertools.product([0.,.7],[0.,.2,.8]):
        def rhs(t,y):
            p=np.fft.ifft(y,norm='ortho'); non=np.fft.fft(abs(p)**2*p,norm='ortho')
            # use sparse coupling via vector products (matrix expression for audit)
            out=eig*y.copy(); q1=np.exp(-1j*w*t)/np.sqrt(2); c2=np.exp(-2j*w*t)/np.sqrt(2)
            out[0]+=kappa*(b*(q1.conjugate()*y[1]+q1*y[-1])+a*(c2.conjugate()*y[2]+c2*y[-2]))
            out[1]+=kappa*b*q1*y[0];out[-1]+=kappa*b*q1.conjugate()*y[0]
            out[2]+=kappa*a*c2*y[0];out[-2]+=kappa*a*c2.conjugate()*y[0]
            return -1j*(out+g*non)
        assert np.linalg.norm(rhs(.31,o)+1j*(Hf(.31,w)@o+g*np.fft.fft(abs(np.fft.ifft(o,norm='ortho'))**2*np.fft.ifft(o,norm='ortho'),norm='ortho')))<1e-12
        ref=solve_ivp(rhs,[0,ts[-1]],o,t_eval=ts,method='DOP853',rtol=2e-12,atol=2e-14).y
        for r in sorted(set(min(x,N//2) for x in [2,4,8,16,N//2])):
            ids=np.where(abs(k)<=r)[0]; mask=np.zeros(N,bool);mask[ids]=True
            def lift(x):
                y=np.zeros(N,complex);y[ids]=x;return y
            def red(t,x):return rhs(t,lift(x))[ids]
            y=solve_ivp(red,[0,ts[-1]],o[ids],t_eval=ts,method='DOP853',rtol=2e-12,atol=2e-14).y
            Y=np.zeros_like(ref);Y[ids,:]=y
            res=np.array([np.linalg.norm(rhs(t,Y[:,j])[~mask]) for j,t in enumerate(ts)])
            # quadrature estimate of continuous residual bound; not an interval certificate
            bound=trapezoid(res*np.exp(3*g*(ts[-1]-ts)),ts)
            errs=np.linalg.norm(ref-Y,axis=0)
            rows.append(dict(N=N,w=w,g=g,m=len(ids),max_error=max(errs),final_error=errs[-1],residual_estimate=bound,norm_drift=max(abs(np.sum(abs(Y)**2,axis=0)-1)),ref_norm_drift=max(abs(np.sum(abs(ref)**2,axis=0)-1))))
for name, data in [('results',rows),('static',stat),('closure',closures)]:
    with open(P/(name+'.csv'),'w') as f:
        wr=csv.DictWriter(f,fieldnames=list(data[0]));wr.writeheader();wr.writerows(data)
summary={'cases':len(set((r['N'],r['w'],r['g']) for r in rows)),'runs':len(rows),'max_linear_5_error':max(r['max_error'] for r in rows if r['g']==0 and r['m']==5),'max_norm_drift':max(r['norm_drift'] for r in rows),'max_ref_norm_drift':max(r['ref_norm_drift'] for r in rows),'max_final_over_est':max(r['final_error']/r['residual_estimate'] for r in rows if r['residual_estimate']>1e-12),'bare_transfer_max':4*a*a*b*b/(a*a+b*b)**2,'g_zero_mode':kappa*np.sqrt(a*a+b*b)}
for tol in [1e-3,1e-5]:
    chosen=[]
    for key in sorted(set((r['N'],r['w'],r['g']) for r in rows)):
        rr=[r for r in rows if (r['N'],r['w'],r['g'])==key and r['residual_estimate']<=tol and r['max_error']<=tol]; chosen.append(min(rr,key=lambda r:r['m']))
    summary[str(tol)]={'selected_total':sum(r['m'] for r in chosen),'full_total':sum(r['N'] for r in chosen),'selected_dims':[r['m'] for r in chosen]}
print(json.dumps(summary,indent=2)); print(stat);print(closures)
(P/'summary.json').write_text(json.dumps(summary,indent=2))
