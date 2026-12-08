from onl_ar import *
from itertools import product
from collections import Counter
import csv,json
from pathlib import Path
import numpy as np
P=Path(__file__).parent
T=[-6,-2,-1,0,1,2,6]
C=Counter(); per=[]
# Independent integer implementation of the product, exact triple tests.
def add(x,y):return (x[0]+y[0],x[1]+y[1])
def sub(x,y):return (x[0]-y[0],x[1]-y[1])
def mul(x,y,t):return (x[0]*y[0]+t*x[1]*y[1],x[0]*y[1]+x[1]*y[0])
V=list(product(range(-2,3),repeat=2))
for t in T:
    k=Counter(); zero=D(0,0,t); one=D(1,0,t)
    for x in V:
        A=D(*x,t)
        assert A+zero==A and A*one==A and A-A==zero; C['identity_records']+=1
        if A.is_null():
            k['null_sources']+=1
            try: inv=A.inverse(); assert inv*A==one; k['null_units']+=1
            except ZeroDivisionError: k['null_nonunits']+=1
        for y in V:
            B=D(*y,t)
            assert tuple((A+B).__dict__[i] for i in ('a','b'))==add(x,y)
            assert tuple((A-B).__dict__[i] for i in ('a','b'))==sub(x,y)
            assert tuple((A*B).__dict__[i] for i in ('a','b'))==mul(x,y,t)
            assert A+B==B+A and A*B==B*A and (A+B)-B==A
            C['pair_records']+=1
            try: q=A/B; assert q*B==A; k['valid_divisions']+=1
            except ZeroDivisionError:
                assert y[0]**2-t*y[1]**2==0; k['undefined_divisions']+=1
            if A.project()==0 and B.project()==0 and (A*B).project()!=0: k['null_projection_product_nonzero']+=1
            for z in V:
                assert add(add(x,y),z)==add(x,add(y,z))
                assert mul(mul(x,y,t),z,t)==mul(x,mul(y,z,t),t)
                assert mul(x,add(y,z),t)==add(mul(x,y,t),mul(x,z,t))
                C['triple_records']+=1
    per.append({'tau':t,**k}); C.update(k)
    for a,b in product(range(-5,6),repeat=2):
        A,B=D(a,0,t),D(b,0,t)
        assert A+B==D(a+b,0,t) and A-B==D(a-b,0,t) and A*B==D(a*b,0,t)
        if b: assert A/B==D(F(a,b),0,t)
        C['classical_records']+=1
# Transition: identity coordinates vs actual isomorphism, exact rational scales.
for t,u in product(T,repeat=2):
    for x,y in product(V,repeat=2):
        A,B=D(*x,t),D(*y,t)
        C['transition_records']+=1
        assert (A+B).recondition(u)==A.recondition(u)+B.recondition(u)
        if (A*B).recondition(u)!=A.recondition(u)*B.recondition(u): C['coordinate_transition_product_mismatch']+=1
for t,s in product([-2,-1,0,1,2], [F(1,2),F(1),F(2),F(3)]):
    u=F(t)/(s*s)
    for x,y in product(V,repeat=2):
        A,B=D(*x,t),D(*y,t)
        assert (A+B).transport(u,s)==A.transport(u,s)+B.transport(u,s)
        assert (A*B).transport(u,s)==A.transport(u,s)*B.transport(u,s)
        assert A.transport(u,s).transport(t,1/s)==A
        C['isomorphic_transport_records']+=1
# Complete four operation tables for conventional and NULL-rich lifts, with exact coefficients.
with (P/'tables.csv').open('w',newline='') as f:
    w=csv.writer(f);w.writerow(['tau','lift','left','right','operation','scalar','internal','status'])
    for t,h,a,b,op in product(T,[0,1],range(11),range(11),['+','-','*','/']):
        A,B=D(a,h,t),D(b,h,t)
        try:
            R={'+':lambda:A+B,'-':lambda:A-B,'*':lambda:A*B,'/':lambda:A/B}[op]();w.writerow([t,h,a,b,op,R.a,R.b,'ok'])
        except ZeroDivisionError:w.writerow([t,h,a,b,op,'','','nonunit'])
        C['table_records']+=1
# Quantum operator realization (numerical): Hermitian inputs; products and quotients may not be Hermitian.
I=np.eye(2,dtype=complex); X=np.array([[0,1],[1,0]],complex);Y=np.array([[0,-1j],[1j,0]],complex);Z=np.diag([1,-1]).astype(complex)
mat=[a*I+b*X+c*Y+d*Z for a,b,c,d in product([-1,0,1],repeat=4)]
rhos=[I/2]+[(I+s*M)/2 for s,M in product([-1,1],[X,Y,Z])]
maxerr=0.; qstats=Counter()
for A,B in product(mat,repeat=2):
    for rho in rhos:
        ex=lambda M:np.trace(rho@M)
        assert abs(ex(A+B)-ex(A)-ex(B))<1e-12 and abs(ex(A-B)-ex(A)+ex(B))<1e-12
        if abs(ex(A))<1e-12 and abs(ex(B))<1e-12 and abs(ex(A@B))>1e-12:qstats['zero_means_nonzero_product']+=1
        qstats['expectation_pair_state_records']+=1
    if np.linalg.matrix_rank(B)<2: qstats['singular_denominator_pairs']+=1;continue
    inv=np.linalg.inv(B); R=A@inv; L=inv@A
    maxerr=max(maxerr,float(np.max(np.abs(R@B-A))),float(np.max(np.abs(B@L-A))))
    assert maxerr<1e-12
    qstats['valid_operator_division_pairs']+=1
    if not np.allclose(R,L):qstats['left_right_different']+=1
    for rho in rhos:
        ex=lambda M:np.trace(rho@M)
        if abs(ex(B))<1e-12:
            qstats['zero_mean_denominator_state_pairs']+=1
            if abs(ex(R))>1e-12:qstats['zero_mean_denominator_nonzero_quotient']+=1
            if abs(ex(A))<1e-12 and abs(ex(R))>1e-12:qstats['both_zero_means_nonzero_quotient']+=1
# Fixed 4x4 quantum operators, exact probability weights (no hardware execution).
B=[F(1),-F(1,7),F(1,7),F(-1)]; A=[1-7*b*b for b in B]; Q=[a/b for a,b in zip(A,B)]
with (P/'quantum_conditions.csv').open('w',newline='') as f:
    w=csv.writer(f);w.writerow(['alpha','A_mean','B_mean','sum_mean','difference_mean','product_mean','right_division_mean','variance'])
    for i in range(121):
        al=F(i,120); p=[(1-al)/8,7*(1-al)/8,7*al/8,al/8]; ex=lambda v:sum(x*y for x,y in zip(p,v))
        assert sum(p)==1 and ex(A)==ex(B)==0 and ex(Q)==12*al-6
        v=ex([q*q for q in Q])-ex(Q)**2; assert v>=0
        w.writerow([al,ex(A),ex(B),ex([a+b for a,b in zip(A,B)]),ex([a-b for a,b in zip(A,B)]),ex([a*b for a,b in zip(A,B)]),ex(Q),v]);C['exact_quantum_conditions']+=1
result={'exact_records':dict(C),'by_tau':per,'quantum_numeric':dict(qstats),'quantum_max_inverse_residual':maxerr,'numpy':np.__version__}
(P/'results.json').write_text(json.dumps(result,indent=2));print(json.dumps(result,indent=2))
