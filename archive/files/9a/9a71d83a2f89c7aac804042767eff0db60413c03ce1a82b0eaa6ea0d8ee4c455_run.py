from fractions import Fraction as F
from itertools import product, permutations
from collections import Counter
import random,json
from pathlib import Path
R={}
# Classical observation and change of chart: induced laws, not extra source axioms.
xs=[F(i,2) for i in range(-8,9)]
count=Counter(); err=F(0)
for o,h in product(map(F,[-2,0,1]),[F(1,2),F(1),F(3)]):
    for x,y in product(xs,repeat=2):
        u,v=(x-o)/h,(y-o)/h
        tests=[('add',u+v+o/h,x+y),('sub',u-v-o/h,x-y),('mul',((o+h*u)*(o+h*v)-o)/h,x*y)]
        if y: tests.append(('div',((o+h*u)/(o+h*v)-o)/h,x/y))
        else: count['undefined_div']+=1
        for name,w,z in tests:
            delta=abs(o+h*w-z);err=max(err,delta);assert delta==0;count[name]+=1
    for x,m in product(xs,[2,6,10,60,100]):
        u=(x-o)/h;n=u//1;theta=u-n;q,j=divmod(n,m);p=(j+theta)/m
        assert 0<=p<1 and x==o+h*m*(q+p);count['SIM']+=1
R['chart']={'counts':dict(count),'max_error':str(err)}
# Reconstruct translations from endpoint data; validate composition and inverse.
c=0
for x,a,b in product(xs,repeat=3):
    T=lambda x,d:x+d
    assert T(T(x,a),b)==T(x,a+b) and T(T(x,a),-a)==x;c+=1
R['translations']={'composition_and_inverse_cases':c}
# Complete observationally equivalent reversible lifts on 3 labels for two steps.
ps=list(permutations(range(3))); hist=Counter(); tests=0
for f,g in product(ps,repeat=2):
    for s in range(3):
        t=f[s];u=g[t];assert f.index(g.index(u))==s;tests+=1
        if s==0:hist[(t,u)]+=1
R['fiber']={'reversible_two_step_lifts':len(ps)**2,'inverse_tests':tests,'distinct_center_endpoint_pairs_for_fixed_start':len(hist),'multiplicity_per_pair':sorted(set(hist.values())),'fixed_start_and_end_0_lifts':sum(v for (t,u),v in hist.items() if u==0),'one_three_one':{'injections_1_to_3':3,'functions_3_to_1':1,'bijections_1_to_3':0,'roundtrip_0_to_1_to_0_recovered_states':1}}
# Compare exact scalar observations of historical dual and split products.
for tau in [0,1,-1]:
    c=Counter();mx=0
    for a,b,d,e in product(range(-3,4),repeat=4):
        p=a*d+tau*b*e;q=a*e+b*d
        c['cases']+=1;c['projection_equal']+=p==a*d;c['projection_different']+=p!=a*d;mx=max(mx,abs(p-a*d))
        assert p-a*d==tau*b*e
    R[f'tau_{tau}']={**c,'max_projection_difference':mx}
# Test generalized trace defect, arbitrary dimension, no chosen source algebra implied.
rng=random.Random(20261209)
for d in [2,3,4,8]:
    c=Counter();mx=F(0)
    for _ in range(1000):
        A=[[rng.randrange(-4,5) for j in range(d)] for i in range(d)]
        B=[[rng.randrange(-4,5) for j in range(d)] for i in range(d)]
        a=F(sum(A[i][i] for i in range(d)),d);b=F(sum(B[i][i] for i in range(d)),d)
        U=[[F(A[i][j])-(a if i==j else 0) for j in range(d)] for i in range(d)]
        V=[[F(B[i][j])-(b if i==j else 0) for j in range(d)] for i in range(d)]
        p=F(sum(A[i][j]*B[j][i] for i in range(d) for j in range(d)),d)
        defect=sum(U[i][j]*V[j][i] for i in range(d) for j in range(d))/d
        assert p-a*b==defect; c['cases']+=1;c['projection_equal']+=defect==0;c['projection_different']+=defect!=0;mx=max(mx,abs(defect))
    R[f'trace_{d}']={**c,'max_projection_difference':str(mx)}
# An exact obstruction to deterministic closure of scalar zero for split and matrix examples.
R['zero_witness']={'dual_E_squared':0,'split_E_squared':1,'matrix_Z_squared':'I','same_scalar_zero':'all', 'reconstructed_multiplication_unique_from_scalar_only':False}
print(json.dumps(R,indent=2));Path(__file__).with_name('results.json').write_text(json.dumps(R,indent=2))
