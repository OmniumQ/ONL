import itertools, json, math
from pathlib import Path
import sympy as s
import mpmath as mp
mp.mp.dps=70
e=s.Symbol('epsilon', positive=True)
labels=(-2,-1,'-0','O','+0',1,2)
section={'-0':-e,'O':s.S(0),'+0':e}
def lift(a): return section[a] if a in section else s.S(a)
def obs(v):
    v=s.expand(v); a=v.subs(e,0)
    if a!=0:return int(a) if a.is_Integer else a
    if v==0:return 'O'
    return '+0' if v.as_leading_term(e).coeff(e, v.as_leading_term(e).as_powers_dict().get(e,0))>0 else '-0'
def add(a,b):return obs(lift(a)+lift(b))
def mul(a,b):return obs(lift(a)*lift(b))
triples=list(itertools.product(labels,repeat=3))
counts={'cases':len(triples),'add_associativity_fail':sum(add(add(a,b),c)!=add(a,add(b,c)) for a,b,c in triples),'mul_associativity_fail':sum(mul(mul(a,b),c)!=mul(a,mul(b,c)) for a,b,c in triples),'distributivity_fail':sum(mul(a,add(b,c))!=add(mul(a,b),mul(a,c)) for a,b,c in triples)}
# same data, same computations; no early projection in lift
assert s.expand((1-1)+e)==s.expand(1+(-1+e))
A=s.diag(1,e,e**2)
p=s.Symbol('p',positive=True)
rep={str(n):str(s.expand(sum(s.binomial(n,j)*p**j*(1-p)**(n-j) for j in range(n//2+1,n+1)))) for n in [3,5,7]}
pauli5=s.expand(1-(1-p)**5-5*p*(1-p)**4)
# previous qec model: independently correct all 1-qubit Pauli errors; no claim of exact failure for larger errors
vals=[]
for p0 in [.01,.001,.0001,.00001]:
    x=mp.mpf(str(p0)); vals.append({'p':p0,'3_repeat':float(sum(mp.binomial(3,j)*x**j*(1-x)**(3-j) for j in range(2,4))),'5_general_upper':float(1-(1-x)**5-5*x*(1-x)**4),'7_repeat':float(sum(mp.binomial(7,j)*x**j*(1-x)**(7-j) for j in range(4,8)))})
# rare-event limits, independent events over N cycles
rare=[]
for x in [mp.mpf('0.1'),mp.mpf('0.01'),mp.mpf('0.001'),mp.mpf('0.0001')]:
    N=int(mp.nint(1/x**2)); rare.append({'epsilon':float(x),'N':N,'at_least_one':float(-mp.expm1(N*mp.log1p(-x**2))),'parity_error':float(-mp.expm1(N*mp.log1p(-2*x**2))/2)})
# numerical singularities / boundary geometry
x,c=s.symbols('x c',real=True);y=x**2+c*x**3
cluster=s.cancel(x**3*(y-x*x)/(x**6+(y-x*x)**2))
cancel=[]
for exp in [6,12,15,16,17,20]:
    r=10.**(-exp); yy=r*r+r**3; d=yy-r*r; cancel.append({'epsilon':r,'direct_float64':r**3*d/(r**6+d*d),'delayed_exact':.5})
# 40 branch source includes anisotropic integrals, use exact scaling and gamma volume
integrals=[]
for n in [2,3,4,5,6]:
    D=sum(mp.mpf(1)/i for i in range(1,n+1)); V=2**n*mp.fprod(mp.gamma(1+mp.mpf(1)/(2*i)) for i in range(1,n+1))/mp.gamma(1+D/2); A0=D/2
    integrals.append({'n':n,'D':float(D),'s_critical':float(A0),'I_s1':float(A0*V/(A0-1)) if A0>1 else 'divergent'})
# physics: point interface, exact scattering in dimensionless u=m*g/(hbar^2*k)
scat=[{'u':u,'T':1/(1+u*u),'R':u*u/(1+u*u)} for u in [0,.1,.5,1,2,10]]
# 4d scalar Euclidean radial UV integral (without angular normalization), m=1, cutoff=1/e
uv=[]
for x0 in [mp.mpf('.1'),mp.mpf('.01'),mp.mpf('.001')]:
    cutoff=1/x0; uv.append({'epsilon':float(x0),'integral':float((cutoff**2-mp.log1p(cutoff**2))/2),'epsilon_squared_times_integral':float(x0**2*(cutoff**2-mp.log1p(cutoff**2))/2)})
# topological fibers and chosen sphere flow (source manuscript)
dims=[{'n':n,'central_labels':3**n,'angular_equilibria':3**n-1,'sinks':2*n,'sources':2**n,'saddles':3**n-1-2*n-2**n,'label_entropy_bits':n*math.log2(3)} for n in [2,3,4,5,6,17]]
res={'raw_arithmetic':counts,'matrix':{'det':str(A.det()),'rank_lifted':A.rank(),'rank_standard_part':A.subs(e,0).rank(),'condition_number':str(e**-2)},'polynomial_roots':['-sqrt(epsilon)','sqrt(epsilon)'],'cluster':str(cluster),'cancellation':cancel,'dimensions':dims,'integrals':integrals,'qec_polynomials':rep,'five_general_upper_polynomial':str(pauli5),'qec':vals,'rare_events':rare,'schrodinger_scattering':scat,'uv':uv,'schwarzschild_curvature_ratio_at_r_over_rs_epsilon':str(e**-6)}
# Same small phase per cycle: coherent accumulation versus independent random signs.
coherent=[]
for u in [mp.mpf('.1'),mp.mpf('.01'),mp.mpf('.001'),mp.mpf('.0001')]:
    N=int(mp.nint(1/u)); q=mp.sin(u/2)**2
    coherent.append({'epsilon':float(u),'cycles':N,'single_cycle_error':float(q),'coherent_error':float(mp.sin(N*u/2)**2),'random_sign_error':float(-mp.expm1(N*mp.log(mp.cos(u)))/2)})
res['coherent_accumulation']=coherent
# Rare logical common burst invisible to chosen syndrome, independent of ordinary repetition faults.
bursts=[]
for a in [mp.mpf('.01'),mp.mpf('.001'),mp.mpf('.0001')]:
    r=3*a*a-2*a**3; q=a
    bursts.append({'p':float(a),'independent_logical':float(r),'with_common_logical_burst':float(q+(1-2*q)*r)})
res['common_logical_bursts']=bursts
Path(__file__).with_name('sonuclar.json').write_text(json.dumps(res,indent=2,ensure_ascii=False))
print(json.dumps(res,indent=2,ensure_ascii=False))
