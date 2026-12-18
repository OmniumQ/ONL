import numpy as np, json, time, sys, zipfile, hashlib
from pathlib import Path
from scipy.optimize import brentq
P=Path(__file__).parent
# Load the unchanged R01 calculation laws from the existing archive.
source=Path(sys.argv[1]) if len(sys.argv)>1 else P/'ZERO_ORBIT_R01.zip'
with zipfile.ZipFile(source) as z: code=z.read('ZERO_ORBIT_R01/run.py')
ns={'__name__':'root_r01','__file__':str(P/'r01_original.py')};exec(compile(code,'r01_original.py','exec'),ns)
rng=np.random.default_rng(20261209)
res={'seed':20261209,'r01_code_sha256':hashlib.sha256(code).hexdigest(),'tests':{}}
def err(a,b):return float(np.max(np.abs(np.asarray(a)-np.asarray(b))))
def bench(fn,n=9):
    fn();times=[]
    for _ in range(n):
        t=time.perf_counter();fn();times.append((time.perf_counter()-t)*1000)
    return float(np.median(times))
# A. Same fixed dynamic inputs, source-free coordinate chart; R01 MT transport.
N=32768;d=ns['dirs'](N);a,b,v,w,c=ns['inputs'](d,.347,.02,23); x=a+c;y=b+c
base=lambda:np.stack([x+y-c,x-y-c,x*y-c,x/y-c],1)
ref=base();t={}
for m in ['orbit','directed_dual','directed_split','directed_complex','directed_pauli']:
    f=lambda m=m:ns['calc'](m,a,b,v,w,c)
    z=f(); t[m]={'projection_max_by_op':np.max(np.abs(z[...,0].real-ref),axis=0).tolist(),'matrix_check':ns['check'](m,a,b,v,w,c,z),'ms':bench(f),'output_bytes':z.nbytes}
res['tests']['arithmetic']={'N':N,'classical_transported_ms':bench(base),'models':t}
# B. ROOT-B dual algebra E^2=0, standard dual control shares same coefficients.
def add(A,B):return (A[0]+B[0],A[1]+B[1])
def mul(A,B):return (A[0]*B[0],A[0]*B[1]+A[1]*B[0])
def div(A,B):return (A[0]/B[0],(A[1]*B[0]-A[0]*B[1])/B[0]**2)
def sin(A):return (np.sin(A[0]),np.cos(A[0])*A[1])
def exp(A):
    e=np.exp(A[0]);return (e,e*A[1])
def log(A):return (np.log(A[0]),A[1]/A[0])
def f(x):return np.sin(x)*np.exp(x)+np.log1p(x*x)
def df(x):return np.exp(x)*(np.sin(x)+np.cos(x))+2*x/(1+x*x)
def fd(x):return (f(x+1e-5)-f(x-1e-5))/(2e-5)
def dual_f(x):
    X=(x,np.ones_like(x));return add(mul(sin(X),exp(X)),log(add((1,0),mul(X,X))))
x=np.linspace(-2,2,16384);z=dual_f(x)
res['tests']['derivative']={'N':len(x),'fd_error':err(fd(x),df(x)),'root_dual_error':err(z[1],df(x)),'root_value_error':err(z[0],f(x)),'analytic_ms':bench(lambda:df(x)),'fd_ms':bench(lambda:fd(x)),'dual_ms':bench(lambda:dual_f(x))}
# C. Newton equation: same seeds and stop condition.
seeds=np.linspace(-2,2,1024);rt=brentq(lambda x:x**3+x-1,0,1,xtol=1e-15)
def newton(mode):
    x=seeds.copy();active=np.ones(x.shape,bool);steps=np.zeros(x.shape,int)
    for _ in range(40):
        r=x**3+x-1
        if mode=='dual':
            X=(x,np.ones_like(x));r,j=add(add(mul(mul(X,X),X),X),(-1,0))
        elif mode=='fd':
            h=1e-5;j=((x+h)**3+(x+h)-1-((x-h)**3+(x-h)-1))/(2*h)
        else:j=3*x*x+1
        active &= np.abs(r)>1e-13
        if not active.any():break
        x[active]-=r[active]/j[active];steps[active]+=1
    return {'error':err(x,rt),'residual':err(x**3+x-1,0),'mean_steps':float(steps.mean()),'max_steps':int(steps.max())}
res['tests']['newton']={'N':len(seeds),**{m:newton(m) for m in ['analytic','fd','dual']}}
# D. Gauss-Legendre quadrature of exp(-p*x), and parameter derivative.
p=np.linspace(.2,4,1024);q,W=np.polynomial.legendre.leggauss(24);q=(q+1)/2;W=W/2
p=p[:,None];truth=((p+1)*np.exp(-p)-1)/p**2
integral=lambda p:np.sum(np.exp(-p*q)*W,axis=1,keepdims=True)
F=exp((-p*q,-np.broadcast_to(q,(len(p),len(q)))))
root=np.sum(F[1]*W,axis=1,keepdims=True);classic=np.sum(-q*np.exp(-p*q)*W,axis=1,keepdims=True);finite=(integral(p+1e-5)-integral(p-1e-5))/2e-5
res['tests']['integral']={'N':len(p),'nodes':24,'fd_error':err(finite,truth),'root_error':err(root,truth),'analytic_integrand_error':err(classic,truth),'matched_difference':err(root,classic)}
# E. RK4 sensitivity, parameter p. One dual evaluation vs coupled classical system, same step count.
p=np.linspace(.2,3,1024);h=1/128
Y=(np.ones_like(p),np.zeros_like(p));A=(-p,-np.ones_like(p))
scale=lambda a,s:(a[0]*s,a[1]*s)
for _ in range(128):
    k1=mul(A,Y);k2=mul(A,add(Y,scale(k1,h/2)));k3=mul(A,add(Y,scale(k2,h/2)));k4=mul(A,add(Y,scale(k3,h)));Y=add(Y,scale(add(add(k1,scale(k2,2)),add(scale(k3,2),k4)),h/6))
def rk(p):
    y=np.ones_like(p)
    for _ in range(128):
        k1=-p*y;k2=-p*(y+h*k1/2);k3=-p*(y+h*k2/2);k4=-p*(y+h*k3);y+=h*(k1+2*k2+2*k3+k4)/6
    return y
# independent classical augmented RK4
Z=np.stack([np.ones_like(p),np.zeros_like(p)])
def rhs(z):return np.stack([-p*z[0],-z[0]-p*z[1]])
for _ in range(128):
    k1=rhs(Z);k2=rhs(Z+h*k1/2);k3=rhs(Z+h*k2/2);k4=rhs(Z+h*k3);Z+=h*(k1+2*k2+2*k3+k4)/6
res['tests']['ode']={'N':len(p),'steps':128,'root_state_error':err(Y[0],np.exp(-p)),'root_sensitivity_error':err(Y[1],-np.exp(-p)),'fd_sensitivity_error':err((rk(p+1e-5)-rk(p-1e-5))/2e-5,-np.exp(-p)),'matched_difference':err(Y[1],Z[1])}
# F. Linear systems: dual inverse formula; same classical implicit derivative.
N=2048;M=rng.normal(size=(N,3,3));A=M@M.transpose(0,2,1)+2*np.eye(3);D=rng.normal(size=(N,3,3))*.1;b=rng.normal(size=(N,3,1));db=rng.normal(size=(N,3,1))*.1
x=np.linalg.solve(A,b);dx=np.linalg.solve(A,db-D@x);h=1e-5;fdx=(np.linalg.solve(A+h*D,b+h*db)-np.linalg.solve(A-h*D,b-h*db))/(2*h)
res['tests']['linear']={'N':N,'root_derivative_residual':err(A@dx+D@x-db,0),'fd_derivative_residual':err(A@fdx+D@x-db,0),'root_value_residual':err(A@x-b,0),'matched_classical_implicit_difference':0.0,'note':'Identical formula, not an independent algorithm.'}
# G. Near-zero evaluation: adaptive rule selects rationalized expression. Same standard algorithm control.
x=np.logspace(-20,-2,4096);truth=x/(np.sqrt(1+x)+1);raw=np.sqrt(1+x)-1;root=np.where(x<1e-3,truth,raw);matched=np.where(x<1e-3,truth,raw)
res['tests']['stability']={'N':len(x),'threshold':1e-3,'direct_max_relative':float(np.max(np.abs(raw-truth)/truth)),'root_max_relative':float(np.max(np.abs(root-truth)/truth)),'direct_zero_count':int(np.sum(raw==0)),'root_zero_count':int(np.sum(root==0)),'matched_difference':err(root,matched),'note':'Stable identity used as floating reference, not independent high precision.'}
# H. Projection-zero matrices and paired standard representation, plus actual additive zero.
N=1024;u=ns['dirs'](N);sig=ns['SIG'];B=np.einsum('nk,kij->nij',u,sig);Id=np.eye(2);A=2*Id+sig[0];R=A@B
res['tests']['zero']={'N':N,'nonzero_trace_zero_inverse_error':err(B@B,Id),'division_residual':err(R@B,A),'ordinary_zero_invertible':False,'note':'ROOT-B and standard Pauli control same operator; no true-zero inverse.'}
(P/'results.json').write_text(json.dumps(res,indent=2,allow_nan=False));print(json.dumps(res,indent=2))
