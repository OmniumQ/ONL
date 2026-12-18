import math,csv
from pathlib import Path
import numpy as np
import sympy as s
import mpmath as mp
from scipy.linalg import expm
from wfa_tools import WA,norm_infty
import tt_tools as tt
from sympy.algebras.quaternion import Quaternion
P=Path(__file__).parent;rows=[]
def ck(n,e,tol=1e-10):
 assert abs(e)<=tol,(n,e,tol);rows.append(dict(test=n,error=float(abs(e)),tolerance=tol))
R=.65;Z=np.diag([-1.,1.]);T=.2
for K,(f,fp,fn) in {-1:(math.sinh(R),math.cosh(R),math.sinh),0:(R,1.,lambda r:r),1:(math.sin(R),math.cos(R),math.sin)}.items():
 h=1e-4;curv=-(fn(R+h)-2*fn(R)+fn(R-h))/(h*h*f);ck('metric_curvature_'+str(K),curv-K,1e-7)
 for j in (1,2,3):
  U=expm(-1j*math.pi*(1-fp)*j*Z);V=np.diag(np.exp(-1j*math.pi*(1-fp)*j*np.diag(Z)));ck('holonomy_'+str(K)+'_'+str(j),np.linalg.norm(U-V));ck('unitarity_'+str(K)+'_'+str(j),np.linalg.norm(U.conj().T@U-np.eye(2)))
# Exact typed values, finite requested source subset (not all reals computationally accessible).
assert s.Rational(2,3)*3==2;ck('rational',0)
assert s.simplify(s.sqrt(2)**2-2)==0;ck('algebraic',0)
assert s.I*s.I==-1;ck('complex',0)
a=Quaternion(0,1,0,0);b=Quaternion(0,0,1,0);assert a*b==-b*a;ck('quaternion_noncommutative',0)
x=s.symbols('x',positive=True);assert s.limit(s.sqrt(x)/x**s.Rational(1,2),x,0,dir='+')==1;ck('Puiseux_order',0)
y=s.symbols('y',real=True);assert s.limit(y/s.Abs(y),y,0,dir='+')==1 and s.limit(y/s.Abs(y),y,0,dir='-')==-1;ck('one_sided_direction',0)
J=s.zeros(3);J[1:,0]=s.Matrix([2,3]);assert J**2==s.zeros(3) and J*J.T-J.T*J==s.Matrix([[-13,0,0],[0,4,6],[0,6,9]]);ck('square_zero_star',0)
P0=s.diag(1,0);P1=s.diag(0,1);Q=s.ones(2)/2;assert (P0*Q)!=s.zeros(2) and (2*s.eye(2)-P0-Q).det()==s.Rational(1,2);ck('noncommuting_kernel',0)
# Distribution failure: span(P0,P1)=H; Q meets each in zero.
assert Q.rank()==1 and s.Matrix.hstack(Q[:,0],P0[:,0]).rank()==2 and s.Matrix.hstack(Q[:,0],P1[:,1]).rank()==2;ck('quantum_nondistributive',0)
# Simultaneous unitary change of projectors and weight: exact joint trace invariant.
U=s.Matrix([[s.Rational(3,5),-s.Rational(4,5)],[s.Rational(4,5),s.Rational(3,5)]]);W=s.diag(2,7)
assert (U*W*U.T*U*P0*U.T).trace()==(W*P0).trace();ck('exact_joint_rotation_trace',0)
# Exact closed loop counterexample, dimensionless integrand; nonzero.
l=s.symbols('lambda',real=True);assert s.integrate((2-s.Rational(1,2))*s.Rational(1,4),(l,0,2*s.pi))==3*s.pi/4;ck('balance_counterexample',0)
# Infinite weighted automaton and high degree TT product: actual transfer contraction.
for rho in (.2,.5,.8):
 f=WA([1],np.array([[[rho/math.sqrt(3)]]]*3),[1]);n,r=norm_infty(f);ck('infinite_WFA_'+str(rho),n-1/(1-rho*rho));ck('transfer_residual_'+str(rho),r)
 for k in (10,100,200):
  a=[np.ones((1,3,1),complex)/math.sqrt(3) for _ in range(k)];ck('TT_norm_'+str(k),tt.nt(a)-1);ck('TT_energy_'+str(k),tt.nt(tt.energy(a))-math.sqrt(4*k*k+2*k/3),1e-8)
# high precision curvature phase, independent mpmath and double implementation
mp.mp.dps=70;ck('70digit_phase_crosscheck',float(mp.pi*(1-mp.cos(mp.mpf('0.65'))))-math.pi*(1-math.cos(.65)))
# GR/QFT reference identities only; not new combined field theory. Exact Schwarzschild curvature scaling and oscillator boundary.
M,r=s.symbols('M r',positive=True);K=48*M**2/r**6;assert s.simplify(K.subs(r,2*r)/K)==s.Rational(1,64);ck('GR_Schwarzschild_scaling',0)
for d in (4,8,16):
 A=np.diag(np.sqrt(np.arange(1,d)),1);C=A@A.T-A.T@A;B=np.eye(d);B[-1,-1]-=d;ck('QFT_oscillator_cut_'+str(d),np.linalg.norm(C-B))
# stochastic direction dephasing with independent sampled paths; actual Monte Carlo, separate solvable channel.
rng=np.random.default_rng(20261207);st=[]
for t in (.2,1.,2.):
 phi=.5*np.sqrt(t)*rng.normal(size=65536);v=np.mean(np.exp(2j*phi));ex=math.exp(-.5*t);ck('dephasing_MC_'+str(t),abs(v-ex),.015);p=(1+ex)/2;S=-p*math.log(p)-(1-p)*math.log(1-p);st.append(dict(time=t,samples=len(phi),coherence_real=v.real,coherence_imag=v.imag,exact_coherence=ex,error=abs(v-ex),entropy_nats=S))
for name,data in [('checks.csv',rows),('stochastic.csv',st)]:
 with (P/name).open('w',newline='') as f:
  w=csv.DictWriter(f,list(data[0]));w.writeheader();w.writerows(data)
print('DONE',len(rows),len(st))
