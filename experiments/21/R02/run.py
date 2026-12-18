"""R02: symbolic rational germs, shared source context, IEEE projection comparator."""
import csv, json, math
from pathlib import Path
from dataclasses import dataclass
from collections import Counter
import sympy as s
import numpy as np
P=Path(__file__).parent
e=s.Symbol('eps',positive=True)
@dataclass(frozen=True)
class Source:
    expr: object
    context: str='Omega0'
    def __post_init__(self):
        object.__setattr__(self,'expr',s.cancel(self.expr))
    def project(self):
        v=s.limit(self.expr,e,0,dir='+')
        if v==0 and self.expr!=0:
            return '-0' if self.expr.as_leading_term(e).as_coeff_Mul()[0]<0 else '+0'
        return str(v)
    def apply(self,op,other):
        if self.context!=other.context:
            raise ValueError('ALIGNMENT_REQUIRED')
        a,b=self.expr,other.expr
        if op=='/' and b==0:
            raise ZeroDivisionError('EXACT_ZERO_DENOMINATOR')
        return Source({'+':lambda:a+b,'-':lambda:a-b,'*':lambda:a*b,'/':lambda:a/b}[op](),self.context)

def fproj(source):
    x=source.project()
    if x=='-0':return np.float64(-0.)
    if x in ('+0','0'):return np.float64(0.)
    if x=='oo':return np.float64(np.inf)
    if x=='-oo':return np.float64(-np.inf)
    return np.float64(s.sympify(x))
def ieee(op,a,b):
    with np.errstate(all='ignore'):
        return str({'+':np.add,'-':np.subtract,'*':np.multiply,'/':np.divide}[op](fproj(a),fproj(b)))
cases=[
('A01',1/e,'+',7,1/e+7),
('A02',1/e,'*',-2,-2/e),
('A03',1/e,'*',e,1),
('A04',1/e,'*',2*e,2),
('A05',1/e,'*',-e,-1),
('A06',1/e,'*',e**2,e),
('A07',1/e**2,'*',e,1/e),
('A08',1/e,'*',0,0),
('A09',e,'/',e,1),
('A10',2*e,'/',e,2),
('A11',e**2,'/',e,e),
('A12',e,'/',e**2,1/e),
('A13',-e,'/',e,-1),
('A14',0,'/',e,0),
('A15',7,'/',e,7/e),
('A16',7,'/',-e,-7/e),
('A17',1/e,'/',1/e,1),
('A18',3/e,'/',1/e,3),
('A19',1/e**2,'/',1/e,1/e),
('A20',1/e,'/',1/e**2,e),
('A21',1/e+7,'-',1/e,7),
('A22',1/e,'-',1/e,0),
('A23',1/e,'-',2/e,-1/e),
('A24',1/e+e,'-',1/e,e),
('A25',e,'+',-e,0),
('A26',e,'+',e,2*e),
('A27',0,'/',0,None),
('A28',7,'/',0,None),
('A29',e+e**2,'/',e,1+e),
('A30',1/e+7,'/',1/e,1+7*e),
]
out=[]
for name,a,op,b,expected in cases:
    a,b=Source(a),Source(b)
    classic=ieee(op,a,b)
    try:
        c=a.apply(op,b); assert expected is not None and s.cancel(c.expr-expected)==0
        expression,projection,status=str(c.expr),c.project(),'RESOLVED'
        # verify exact eval at two finite scales against operands
        for k in [s.Rational(1,10),s.Rational(1,1000)]:
            def val(x):return x.subs(e,k)
            av,bv=val(a.expr),val(b.expr)
            assert s.cancel({'+':lambda:av+bv,'-':lambda:av-bv,'*':lambda:av*bv,'/':lambda:av/bv}[op]()-val(c.expr))==0
    except ZeroDivisionError:
        assert expected is None
        expression,projection,status='','', 'EXACT_ZERO_DENOMINATOR'
    out.append(dict(id=name,a=str(a.expr),operation=op,b=str(b.expr),ieee=classic,source_result=expression,projection=projection,status=status))
with (P/'cases.csv').open('w') as f:
    w=csv.DictWriter(f,fieldnames=list(out[0]));w.writeheader();w.writerows(out)
# exponent law: (a eps^p)(b eps^q) = ab eps^(p+q), division exponent subtraction
counts=Counter(); checks=0
for p in range(-5,6):
    for q in range(-5,6):
        a,b=Source(2*e**p),Source(-3*e**q)
        for op,expected in [('*',-6*e**(p+q)),('/',-s.Rational(2,3)*e**(p-q))]:
            c=a.apply(op,b);assert s.cancel(c.expr-expected)==0
            exponent=p+q if op=='*' else p-q
            counts[(op,'infinite' if exponent<0 else 'finite_nonzero' if exponent==0 else 'directed_zero')]+=1
            checks+=1
# source information loss under early scalar projection:
recover=[]
for n in [-7,-2,0,2,7,100]:
    source=Source(1/e+n)
    assert source.project()=='oo'
    result=source.apply('-',Source(1/e))
    assert result.expr==n
    recover.append({'hidden_offset':n,'ieee_project_then_subtract':'nan','source_subtract_then_project':result.project()})
# distinct origins require explicit identification
try:
    Source(1/e,'A').apply('-',Source(1/e,'B'))
    raise AssertionError()
except ValueError as exc: alignment=str(exc)
# direction-dependent ratios: (x^2-y^2)/(x^2+y^2) on x=eps*u,y=eps*v
paths=[]
for u,v in [(1,0),(0,1),(1,1),(3,4),(4,3),(1,-1)]:
    num=Source(e**2*(u*u-v*v)); den=Source(e**2*(u*u+v*v))
    result=num.apply('/',den)
    paths.append(dict(direction=[u,v],ieee=ieee('/',num,den),source=result.project()))
# higher-dimensional candidate: squared direction share of first two coordinates
geometry=[]
for name,vec in [('OMNL upper',(0,1)),('OONL axial',(1,0,0)),('OONL diagonal',(1,1,1)),('ONNL+ candidate 4D',(1,1,1,1)),('ONNL+ candidate extra axis',(0,0,0,1))]:
    den=Source(e**2*sum(x*x for x in vec));num=Source(e**2*sum(x*x for x in vec[:2]))
    geometry.append(dict(model=name,direction=vec,ieee=ieee('/',num,den),source=num.apply('/',den).project()))
result={'cases':len(out),'resolved':sum(r['status']=='RESOLVED' for r in out),'ieee_nan':sum(r['ieee']=='nan' for r in out),'ieee_nan_resolved':sum(r['ieee']=='nan' and r['status']=='RESOLVED' for r in out),'ieee_nan_finite_projection':sum(r['ieee']=='nan' and r['status']=='RESOLVED' and r['projection'] not in ('oo','-oo') for r in out),'ieee_nan_infinite_projection':sum(r['ieee']=='nan' and r['status']=='RESOLVED' and r['projection'] in ('oo','-oo') for r in out),'monomial_checks':checks,'exponent_patterns':{op+'_'+k:v for (op,k),v in counts.items()},'recover_offsets':recover,'different_source_alignment':alignment,'direction_paths':paths,'geometry_candidate':geometry}
(P/'results.json').write_text(json.dumps(result,indent=2))
print(json.dumps(result,indent=2))
# FP64 finite-scale stress case, not literal IEEE infinities.
# x=3eps, y=4eps; q=(x*x-y*y)/(x*x+y*y) = -7/25.
stress=[]
for k in [1,10,100,150,160,162,170,200,300,309,320,324]:
    # exact input generated first; then projected to FP64 as two separate operands.
    x=np.float64(float(s.Rational(3,10**k)));y=np.float64(float(s.Rational(4,10**k)))
    with np.errstate(all='ignore'):
        raw=(x*x-y*y)/(x*x+y*y)
        scale=max(abs(x),abs(y))
        if scale>0:
            u,v=x/scale,y/scale; stable=(u*u-v*v)/(u*u+v*v)
        else: stable=np.nan
    stress.append(dict(k=k,fp64_raw=str(raw),fp64_stable=str(stable),source_exact='-7/25',source_float=-.28))
result['finite_scale_stress']=stress
(P/'results.json').write_text(json.dumps(result,indent=2))
with (P/'stress.csv').open('w') as f:
    w=csv.DictWriter(f,fieldnames=list(stress[0]));w.writeheader();w.writerows(stress)
print(json.dumps(stress,indent=2))
