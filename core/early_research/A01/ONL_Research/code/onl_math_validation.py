"""Reproduce mathematical numerical examples in the ONL research manuscript.
All ONL labels are observations of formal representatives, not extra real zeros.
Run: python onl_math_validation.py. Requires numpy, scipy, sympy, mpmath.
"""
from fractions import Fraction as F
from itertools import product, combinations
from math import comb, sqrt, gamma, log2, exp, sin, cos
import numpy as np
import sympy as sp
from scipy.linalg import expm
from scipy.optimize import brentq
from scipy.integrate import quad
from scipy.special import roots_legendre
import mpmath as mp
E=sp.Symbol('e', positive=True)
S=[-2,-1,'-0','O','+0',1,2]
def s(x): return {'-0':-E,'O':sp.S(0),'+0':E}.get(x,sp.sympify(x)) if not isinstance(x,str) else {'-0':-E,'O':sp.S(0),'+0':E}[x]
def q(x):
    x=sp.expand(x); c=x.subs(E,0)
    if c!=0:return c
    if x==0:return 'O'
    return '+0' if x.as_leading_term(E).as_coeff_exponent(E)[0]>0 else '-0'
def add(a,b):return q(s(a)+s(b))
def mul(a,b):return q(s(a)*s(b))
def order(a,b):return bool((s(b)-s(a)).as_leading_term(E).as_coeff_exponent(E)[0]>0)
if __name__=='__main__':
    triples=list(product(S,repeat=3)); pairs=list(combinations(S,2))
    print('associativity_add',sum(add(add(a,b),c)!=add(a,add(b,c)) for a,b,c in triples))
    print('associativity_mul',sum(mul(mul(a,b),c)!=mul(a,mul(b,c)) for a,b,c in triples))
    print('distributivity',sum(mul(a,add(b,c))!=add(mul(a,b),mul(a,c)) for a,b,c in triples))
    print('strict_add',sum(not order(add(a,c),add(b,c)) for a,b in pairs for c in S))
    print('strict_mul',sum(not order(mul(a,c),mul(b,c)) for a,b in pairs for c in ['+0',1,2]))
    print('weak_add',sum(order(add(b,c),add(a,c)) for a,b in pairs for c in S))
    print('weak_mul',sum(order(mul(b,c),mul(a,c)) for a,b in pairs for c in ['+0',1,2]))
    print('product',sp.expand((3+2*E+E**2)*(4-3*E+2*E**2)))
    L=np.array([[1,-1,0],[-1,3,-2],[0,-2,2]])
    print('graph eigenvalues',np.linalg.eigvalsh(L),'p(1)',expm(-L)[:,0])
    print('entropy',-sum(p*log2(p) for p in [.2,.5,.3]))
    print('interface flux',brentq(lambda j:1.5*j+.5*j**3-1,0,1))
    print('quadrature: N, naive error, corrected error')
    mp.mp.dps=60
    exact=4-mp.exp(-1)-mp.cos(1)
    for N in [20,100,1000,10000]:
        h=mp.mpf(2)/N
        f=lambda x: mp.exp(x) if x<0 else (2+mp.sin(x) if x>0 else mp.mpf(0))
        T=h*((f(-1)+f(1))/2+mp.fsum(f(-1+j*h) for j in range(1,N)))
        C=T+3*h/2
        print(N,float(abs(T-exact)),float(abs(C-exact)))
    print('Gauss-Legendre (total nodes)')
    for n in [4,8]:
        x,w=roots_legendre(n)
        result=.5*(w@np.exp((x-1)/2)+w@(2+np.sin((x+1)/2)))
        print(2*n,abs(result-float(exact)))
    print('adaptive',quad(np.exp,-1,0)[0]+quad(lambda x:2+np.sin(x),0,1)[0]-float(exact))
    print('integrals: cutoff P>=delta')
    for n in [2,3,4]:
        D=sum(1/i for i in range(1,n+1)); a=D/2
        V=2**n*np.prod([gamma(1+1/(2*i)) for i in range(1,n+1)])/gamma(1+a)
        vals=[a*V*(1-d**(a-1))/(a-1) for d in [1e-2,1e-4,1e-6]]
        print(n,D,V,vals,a*V/(a-1) if a>1 else 'divergent')
    print('Rayleigh moments')
    for n in [2,3,4]:
        A=np.zeros((n,n)); A[:2,:2]=[[1,.5],[.5,-1]]
        if n>=3:A[2,2]=2
        if n>=4:A[3,3]=-2
        print(n,np.linalg.eigvalsh(A),np.trace(A)/n,sqrt((np.trace(A)**2+2*np.trace(A@A))/(n*(n+2))))
    print('cusp solution',[(t,6/(t+sqrt(6))**2,-12/(t+sqrt(6))**3) for t in [0,1,2,5,10]])
    print('cancellation',[(r,r**3*((r*r+r**3)-r*r)/(r**6+((r*r+r**3)-r*r)**2)) for r in [1e-6,1e-12,1e-15,1e-16,1e-17]])
    print('equilibria')
    for n in range(2,7):
        assert sum(comb(n,k)*2**k for k in range(1,n+1))==3**n-1
        for k in range(1,n+1):
            u=np.r_[np.ones(k)/sqrt(k),np.zeros(n-k)]; A=np.diag(6*u*u-2*np.sum(u**4))-8*np.outer(u,u**3)
            _,_,vh=np.linalg.svd(u[None,:]); T=vh[1:].T
            expected=sorted([4/k]*(k-1)+[-2/k]*(n-k)); assert np.allclose(np.linalg.eigvalsh(T.T@A@T),expected)
        print(n,3**n-1,2*n,3**n-1-2*n-2**n,2**n)
    from scipy.special import ndtr,xlogy
    print('MI bits at prior 0.2 and sigma 1.25')
    for th in [[0],[-.7,.7],[-.45,1.]]:
        a=np.diff(np.r_[0,ndtr((np.array(th)+1)/1.25),1]); b=np.diff(np.r_[0,ndtr((np.array(th)-1)/1.25),1]); m=.8*a+.2*b
        H=lambda z:-np.sum(xlogy(z,z))/np.log(2)
        print(th,H(m)-.8*H(a)-.2*H(b))
