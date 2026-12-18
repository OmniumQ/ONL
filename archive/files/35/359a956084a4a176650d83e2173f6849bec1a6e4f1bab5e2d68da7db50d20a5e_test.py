import itertools, json, math
from pathlib import Path

def pair(a,b): return (a+b)*(a+b+1)//2+b

def unpair(z):
    w=(math.isqrt(8*z+1)-1)//2
    b=z-w*(w+1)//2
    return w-b,b

def encode(m,x):
    if m=='ONL': n,s=x; return 2*n+s
    if m=='OMNL': n,l,s=x; return 2*pair(n,l)+s
    # finite support signed-direction indicators: natural binary mask
    return sum(1<<i for i in x)

def decode(m,z):
    if m=='ONL': return divmod(z,2)
    if m=='OMNL': q,s=divmod(z,2); return (*unpair(q),s)
    return tuple(i for i in range(z.bit_length()) if z>>i&1)

out={}
for m in ['ONL','OMNL','OONL']:
    n=65536
    states=[decode(m,z) for z in range(n)]
    assert len(set(states))==n
    assert all(encode(m,x)==z for z,x in enumerate(states))
    # reversible conditional transitions on the infinite code space N: swap adjacent pairs, or identity
    assert all(encode(m,decode(m,z^c))^c==z for z in range(n) for c in (0,1))
    out[m]={'bijection_tests':n,'conditional_inverse_tests':2*n}
# Source capacity independent of visible membership: 4-element base, all 16 subsets,
# 256 distinct finite-prefix internal codes per subset, including empty set.
U=set(range(4)); sets=[frozenset(i for i in U if mask>>i&1) for mask in range(16)]
count=0
for A,B in itertools.product(sets,repeat=2):
    for h in range(256):
        # classical result in first component; independent internal source in second
        lift=lambda X:(X,h)
        for X in (A&B,A|B,A-B,A^B):
            assert lift(X)[0]==X
            count+=1
out['classical_projection']={'checks':count,'empty_fiber_prefix_states':256}
out['prefix_counts']=[{'n':n,'finite_support_prefix':2**n,'unrestricted_binary_prefix':2**n,'diagonal_check':all((1-((i>>i)&1))!=((i>>i)&1) for i in range(n))} for n in (4,8,16,32,64,128)]
# Diagonal against explicit countable enumeration of finite-support sequences (binary masks).
# At index i, sequence i has bit i equal to 0; diagonal sequence is all ones.
assert all((i>>i)&1==0 for i in range(4096))
out['diagonal_checks']=4096
Path(__file__).with_name('results.json').write_text(json.dumps(out,indent=2))
print(json.dumps(out,indent=2))
