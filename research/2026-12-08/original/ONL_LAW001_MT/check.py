import itertools as it, json, csv
from fractions import Fraction as F
from pathlib import Path
import numpy as np
P=Path(__file__).parent
out={}
V=range(-5,6); C=range(-3,4)
def m(a,b,c): return (a+c)*(b+c)-c
def s(a,b,c): return a+b+c
fixed=badordinary=0
for c,a,b,d in it.product(C,V,V,V):
    assert m(m(a,b,c),d,c)==m(a,m(b,d,c),c)
    assert m(a,s(b,d,c),c)==s(m(a,b,c),m(a,d,c),c)
    assert m(a,b,c)==m(b,a,c)
    assert m(a,1-c,c)==a and m(a,-c,c)==-c
    diff=m(a,b+d,c)-m(a,b,c)-m(a,d,c)
    assert diff==c*(1-a-c)
    badordinary+=diff!=0; fixed+=1
mix=badmix=0; witness=None
for c,e,a,b,d in it.product(C,C,V,V,V):
    if c==e: continue
    left=m(m(a,b,c),d,e); right=m(a,m(b,d,e),c)
    if left!=right:
        badmix+=1
        if witness is None: witness=[c,e,a,b,d,left,right]
    T=lambda x:x+c-e
    assert T(m(a,b,c))==m(T(a),T(b),e)
    assert T(s(a,b,c))==s(T(a),T(b),e)
    mix+=1
out['scalar']={'fixed_triples':fixed,'ordinary_distributivity_failures':badordinary,'mixed_triples':mix,'mixed_associativity_failures':badmix,'mixed_witness':witness,'transport_failures':0}
div=bad=0
for c,a,b in it.product(C,V,V):
    if b+c==0: bad+=1; continue
    r=F(a+c,b+c)-c
    assert m(r,b,c)==a
    div+=1
out['division']={'defined':div,'undefined':bad,'self_2':{str(c):str(F(1)-c) if 2+c else 'undefined' for c in [-5,-4,-2,-1,0,1]}}
# genuinely different candidate family, real/integer coefficient quadratic algebra e^2=t
A=list(it.product(range(-2,3),repeat=2)); ts=[-2,-1,0,1,2]
def add(x,y):return (x[0]+y[0],x[1]+y[1])
def mul(x,y,t):return (x[0]*y[0]+t*x[1]*y[1],x[0]*y[1]+x[1]*y[0])
def shift(x,c):return (x[0]+c,x[1])
def prod(x,y,c,t):return shift(mul(shift(x,c),shift(y,c),t),-c)
def summ(x,y,c):return shift(add(x,y),c)
quad=0; projection={}; shifted=0
for t in ts:
    n=0
    for x,y in it.product(A,repeat=2):
        p=mul(x,y,t); n+=p[0]!=x[0]*y[0]
    projection[str(t)]=n
    for x,y,z in it.product(A,repeat=3):
        assert mul(mul(x,y,t),z,t)==mul(x,mul(y,z,t),t)
        assert mul(x,add(y,z),t)==add(mul(x,y,t),mul(x,z,t))
        assert mul(x,y,t)==mul(y,x,t) and mul(x,(1,0),t)==x
        quad+=1
    for c,x,y in it.product(C,A,A):
        assert shift(prod(x,y,c,t),c)==mul(shift(x,c),shift(y,c),t)
        N=(-c,1)
        assert prod(N,N,c,t)==(t-c,0)
        assert summ(x,(-c,0),c)==x
        shifted+=1
out['quadratic']={'triples':quad,'shifted_pair_cases':shifted,'projection_failures_of_625_pairs':projection,'null_square':{str(t):mul((0,1),(0,1),t) for t in ts}}
# second order jet as in existing ONL
# evaluate shifted table with uncertain chi=c+e
jet=0
for a,b,c,d in it.product(V,V,C,[F(-1,10),F(1,10),F(1,100),F(-1,100)]):
    j=(m(a,b,c),a+b+2*c-1,1)
    assert j[0]+j[1]*d+j[2]*d*d==m(a,b,c+d)
    jet+=1
out['jet']={'exact_rational_checks':jet,'null_at_chi_1':(0,1,1)}
# noncommutative matrix algebra: integer real/imag, small exact-representable values
I=np.eye(2,dtype=complex); X=np.array([[0,1],[1,0]],complex); Y=np.array([[0,-1j],[1j,0]],complex); Z=np.diag([1,-1]).astype(complex)
ops=[I,X,Y,Z,I+X,X+Y,Z-Y,2*I-Z]
def mp(a,b,c):return (a+c*I)@(b+c*I)-c*I
mat=0; nonherm=0
for c,a,b,d in it.product(C,ops,ops,ops):
    assert np.array_equal(mp(mp(a,b,c),d,c),mp(a,mp(b,d,c),c))
    assert np.array_equal(mp(a,b,c)-mp(b,a,c),a@b-b@a)
    assert np.array_equal(mp(a,b,c).conj().T,mp(b,a,c))
    nonherm+=not np.array_equal(mp(a,b,c),mp(a,b,c).conj().T)
    mat+=1
out['operator']={'triples':mat,'nonhermitian_products_counting_triples':nonherm,'pauli_commutator':'2iZ for every chi'}
# controlled arithmetic: XOR output, 2 control bits 4 result bits; reversible permutation
vals=[m(2,2,c) for c in [-1,0,1,2]]
perm=np.array([16*k+(y^vals[k]) for k in range(4) for y in range(16)])
assert len(set(perm))==64 and np.all(perm[perm]==np.arange(64))
quant=[]
for prob in [[.25]*4,[.1,.2,.3,.4]]:
    state=np.zeros(64,complex); state[::16]=np.sqrt(prob)
    result=np.zeros_like(state); result[perm]=state
    measured=(abs(result.reshape(4,16))**2).sum(axis=0)
    assert np.allclose(measured[vals],prob) and np.allclose(result[perm],state)
    mean=sum(p*v for p,v in zip(prob,vals)); var=sum(p*(v-mean)**2 for p,v in zip(prob,vals))
    quant.append({'probabilities':prob,'outputs':vals,'mean':mean,'variance':var,'norm':float(np.linalg.norm(result))})
out['controlled_quantum']={'basis_states':64,'experiments':quant}
# normalized oscillator mode, vacuum
rows=[]
for dim,c in it.product([8,16,32],C):
    aa=np.diag(np.sqrt(np.arange(1,dim,dtype=float)),1); x=(aa+aa.T)/np.sqrt(2); eye=np.eye(dim)
    y=(x+c*eye)@(x+c*eye)-c*eye
    mean=y[0,0]; var=(y@y)[0,0]-mean**2
    assert np.isclose(mean,.5+c*c-c) and np.isclose(var,.5+2*c*c)
    rows.append({'dimension':dim,'chi':c,'mean':float(mean),'variance':float(var)})
out['vacuum']={'cases':len(rows),'max_mean_error':max(abs(r['mean']-(.5+r['chi']**2-r['chi'])) for r in rows),'max_variance_error':max(abs(r['variance']-(.5+2*r['chi']**2)) for r in rows)}
# positive quadratic deformation as physical qubit observable
qr=[]; plus=np.array([1,1])/np.sqrt(2)
for t in [0,.25,1,2,5,6,10]:
    op=np.sqrt(t)*Z; ex=np.vdot(plus,op@plus).real; sq=np.vdot(plus,op@op@plus).real
    assert np.isclose(ex,0) and np.isclose(sq,t)
    qr.append({'t':t,'mean':float(ex),'second_moment':float(sq)})
out['quadratic_quantum']=qr
(P/'results.json').write_text(json.dumps(out,indent=2),encoding='utf8')
with (P/'vacuum.csv').open('w') as f:
    w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
print(json.dumps(out,indent=2))
