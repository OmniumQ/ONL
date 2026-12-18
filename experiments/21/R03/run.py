"""Candidate R03: total typed quotient constructor, contextual source lift, source alignment."""
from dataclasses import dataclass
from pathlib import Path
import sympy as s
import json
e=s.Symbol('eps',positive=True)
@dataclass(frozen=True)
class Quotient:
    numerator: object
    denominator: object
    context: str
    value: object
    lift: object
    mode: str

def divide(a,b,context='Omega0',lift=None):
    a,b=s.cancel(a),s.cancel(b)
    if b!=0:
        if lift is not None: raise ValueError('lift only for projected algebraic zero')
        return Quotient(a,b,context,s.cancel(a/b),b,'ordinary')
    if lift is None:
        return Quotient(a,b,context,None,None,'formal-source-quotient')
    lift=s.cancel(lift)
    if lift==0 or s.limit(lift,e,0,dir='+')!=0:
        raise ValueError('need nonzero source lift with zero projection')
    return Quotient(a,b,context,s.cancel(a/lift),lift,'contextual-source-quotient')
def transform(f,scale,power=1):
    scale=s.Rational(scale)
    if scale<=0 or not isinstance(power,int) or power<1: raise ValueError('positive scale and positive integer exponent')
    return s.cancel(s.sympify(f).subs(e,scale*e**power))
def proj(f):
    return str(s.limit(f,e,0,dir='+')) if f is not None else None
cases=[]
for a in [0,7,-7,e,2*e,e**2,1/e]:
    for h in [e,-e,2*e,e**2,-3*e**2]:
        q=divide(a,0,lift=h)
        assert s.cancel(q.value*q.lift-a)==0
        cases.append(dict(a=str(a),b='0',lift=str(h),value=str(q.value),projection=proj(q.value),recovery=True))
formal=[divide(a,0) for a in [0,7,-7,e,1/e]]
assert all(q.value is None and q.denominator==0 for q in formal)
# Same projected zeros, different internal states: ratio recovered.
ratios=[]
for a in [e,-e,2*e,e**2]:
    for b in [e,-e,2*e,e**2]:
        q=divide(a,0,lift=b)
        assert s.cancel(q.value*b-a)==0
        ratios.append({'numerator_source':str(a),'denominator_source':str(b),'value':str(q.value),'projection':proj(q.value)})
# alignment mapping is a parameter substitution preserving operations.
checks=0
fs=[1/e+7,e,2*e**2,-3/e,1+e,0]
for k in [s.Rational(1,2),s.Rational(2),s.Rational(3)]:
    for f in fs:
        assert s.cancel(transform(transform(f,k),1/k)-f)==0; checks+=1
        for g in fs:
            for op in ['+','*','/']:
                if op=='/' and g==0:continue
                fun={'+':lambda a,b:a+b,'*':lambda a,b:a*b,'/':lambda a,b:a/b}[op]
                assert s.cancel(transform(fun(f,g),k)-fun(transform(f,k),transform(g,k)))==0;checks+=1
# noninvertible in rational field: powers>1 are injective but inverse makes fractional exponent.
maps=[{'source':'B','destination':'A','source_expression':'1/eps + 7','alignment':'eps_B=2 eps_A','aligned':str(transform(1/e+7,2)),'difference_with_aligned_reference':str(s.cancel(transform(1/e+7,2)-1/(2*e)))},
{'source':'B','destination':'A','source_expression':'eps','alignment':'eps_B=3 eps_A^2','aligned':str(transform(e,3,2))}]
res={'contextual_divisions':len(cases),'contextual_recovery_success':sum(c['recovery'] for c in cases),'unresolved_numeric_formal_quotients':len(formal),'ratio_checks':len(ratios),'alignment_checks':checks,'cases':cases,'ratios':ratios,'maps':maps}
Path(__file__).with_name('results.json').write_text(json.dumps(res,indent=2))
print({k:v for k,v in res.items() if k not in ['cases','ratios']})
