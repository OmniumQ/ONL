from itertools import product
from collections import Counter
import json
from pathlib import Path

# Single source reference: all states produced from the same source label.
OMEGA0 = 'Omega0'
# Input is finite polynomial model; condition-dependent second-order jet.
def D(source, p, c):
    assert source == OMEGA0
    a,b,d=p
    return (a+b*c+d*c*c,b+2*d*c,d)

def mul(x,y):
    return tuple(sum(x[i]*y[k-i] for i in range(k+1)) for k in range(3))

def compare(x,y,i,j,counts):
    # Difference in truncated source algebra, first nonzero coefficient.
    for k in range(3):
        counts[k]+=1
        delta=x[k]-y[k]
        if delta: return (delta>0)-(delta<0)
    counts[3]+=1
    return (i>j)-(i<j)

def rank_sort(polys,c,counts):
    states=[D(OMEGA0,p,c) for p in polys]
    n=len(states); ranks=[0]*n
    for i in range(n):
        for j in range(i+1,n):
            if compare(states[i],states[j],i,j,counts)<0: ranks[j]+=1
            else: ranks[i]+=1
    output=[None]*n
    for i,r in enumerate(ranks):
        assert 0<=r<n and output[r] is None
        output[r]=i
    assert all(i is not None for i in output)
    # projection correctness, conservation of full state multiset
    assert [states[i][0] for i in output]==sorted(x[0] for x in states)
    assert Counter(states[i] for i in output)==Counter(states)
    return output,states

def run():
    pool=[(0,0,0),(0,1,0),(0,-1,0),(0,0,1),(1,0,0)]
    count=[0]*4; tests=0; changed=0; null_pairs=0
    for n in range(6):
        for ps in product(pool, repeat=n):
            for c in (-1,0,1):
                out,states=rank_sort(ps,c,count)
                assert out==sorted(range(n),key=lambda i:(states[i],i))
                changed+=out!=sorted(range(n),key=lambda i:states[i][0])
                tests+=1
    # Independent algebra identity: jet product of two quadratic polynomials.
    algebra=0
    for p,q,c in product(pool,pool,(-1,0,1)):
        pq=[sum(p[i]*q[k-i] for i in range(3) if 0<=k-i<3) for k in range(5)]
        expected=tuple(sum(pq[j]*__import__('math').comb(j,k)*c**(j-k) for j in range(k,5)) for k in range(3))
        assert mul(D(OMEGA0,p,c),D(OMEGA0,q,c))==expected
        algebra+=1
    example=[(0,2,0),(0,-1,3),(0,0,0),(0,0,1),(1,0,0)]
    examples={}
    for c in (-1,0,1):
        o,s=rank_sort(example,c,[0]*4)
        examples[str(c)]={'states':s,'rank_order_zero_based':o,'scalar_stable':sorted(range(len(s)),key=lambda i:s[i][0])}
    result={'cases':tests,'orders_different_from_scalar_stable':changed,'pairwise_comparisons':count[0],'coefficient_checks':count[:3],'index_checks':count[3],'jet_product_checks':algebra,'examples':examples,'scope':'finite integer quadratic polynomials, conditions -1,0,1; no hardware or speed benchmark'}
    print(json.dumps(result,indent=2)); Path(__file__).with_name('results.json').write_text(json.dumps(result,indent=2)+'\n')
if __name__=='__main__':run()
