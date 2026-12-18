from itertools import product
from collections import Counter, defaultdict
import json
from pathlib import Path
U=frozenset(range(4)); P=[frozenset(i for i in U if m>>i&1) for m in range(16)]
ops={'union':lambda a,b:a|b,'intersection':lambda a,b:a&b,'difference':lambda a,b:a-b,'symmetric_difference':lambda a,b:a^b}
def mask(a): return sum(1<<i for i in a)
def rot(v,n,k):
    k%=n; return ((v<<k)|(v>>(n-k)))&((1<<n)-1)
# Explicit finite candidate, not an ontological deduction. Source channels are
# directional (2), layered (3), or multidirectional (4). No legacy module.
def forward(x,y,n,c,a,b,op):
    k=(c+mask(a).bit_count()+op)%n; l=(c+mask(b).bit_count()+1)%n
    u=x^rot(y,n,k); v=y^rot(u,n,l)
    return u,v
def inverse(u,v,n,c,a,b,op):
    k=(c+len(a)+op)%n; l=(c+len(b)+1)%n
    y=v^rot(u,n,l); x=u^rot(y,n,k); return x,y
def realize(u,v,n,c):
    # Separate source-generated realization, not ordinary intersection.
    if c==0: return frozenset()
    return frozenset(i for i in U if ((u|v)>>(i%n))&1 and (i+c)%3!=0)
def lift(a): return (a,0,0)
def classic_op(name,x,y): return lift(ops[name](x[0],y[0]))
res={}
for name,n in [('ONL',2),('OMNL',3),('OONL',4)]:
    counts=Counter(); fibers=defaultdict(set)
    for a,b,d in product(P,repeat=3):
        A,B,D=map(lift,(a,b,d)); j=lambda x,y:classic_op('union',x,y); i=lambda x,y:classic_op('intersection',x,y)
        checks=[j(A,B)==j(B,A),i(A,B)==i(B,A),j(j(A,B),D)==j(A,j(B,D)),i(i(A,B),D)==i(A,i(B,D)),i(A,j(B,D))==j(i(A,B),i(A,D)),j(A,i(B,D))==i(j(A,B),j(A,D)),i(A,j(A,B))==A,j(A,i(A,B))==A,i(A,lift(frozenset()))==lift(frozenset()),j(A,lift(frozenset()))==A,j(A,A)==A,i(A,A)==A]
        assert all(checks); counts['classical_embedding_checks']+=len(checks)
    for a,b,x,y,c in product(P,P,range(1<<n),range(1<<n),range(3)):
        for op,(key,f) in enumerate(ops.items()):
            u,v=forward(x,y,n,c,a,b,op); visible=f(a,b); generated=realize(u,v,n,c)
            assert inverse(u,v,n,c,a,b,op)==(x,y)
            # independent membership oracle
            expected=frozenset(i for i in U if [(i in a or i in b),(i in a and i in b),(i in a and i not in b),((i in a)!=(i in b))][op])
            assert visible==expected
            counts['active_cases']+=1; counts['projection_checks']+=1; counts['inverse_checks']+=1
            if key=='intersection':
                counts['intersection_cases']+=1
                if not visible:
                    counts['empty_intersection']+=1; counts['empty_intersection_generated']+=bool(generated)
                if not a and not b:
                    counts['both_empty']+=1; counts['both_empty_generated']+=bool(generated)
                    fibers[(c,generated)].add((x,y))
                if c==0: assert not generated
    counts['max_hidden_pairs_same_empty_input_shadow']=max(map(len,fibers.values()))
    res[name]=dict(counts)
print(json.dumps(res,indent=2)); Path(__file__).with_name('results.json').write_text(json.dumps(res,indent=2))
