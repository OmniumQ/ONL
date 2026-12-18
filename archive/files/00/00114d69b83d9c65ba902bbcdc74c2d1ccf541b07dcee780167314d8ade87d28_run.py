from math import gcd,prod
from fractions import Fraction
from collections import Counter
from itertools import product
from pathlib import Path
import csv,json,hashlib
from sympy import isprime
P=Path(__file__).parent
W=30030
KS=(3,5,7,9,11,13)
# Exact OONL Hermitian Pauli determinant at v=(a-k,2,0) and (a-k,1,1).
def bounds(lo,hi,k,offset):
    # p=2ka-k^2-offset
    return (lo+k*k+offset+2*k-1)//(2*k),(hi+k*k+offset)//(2*k)
def progressions(lo,hi,k,offset,twin=False):
    low,high=bounds(lo,hi,k,offset)
    # determinant residues, not primality calls
    # a mod W is sufficient; periodicity may be smaller.
    period=W//gcd(2*k,W)
    for j in range(period):
        v=2*k*j-k*k-offset
        if gcd(v,W)!=1 or (twin and gcd(v+2,W)!=1):continue
        a=low+(j-low)%period
        while a<=high:
            yield a,2*k*a-k*k-offset
            a+=period

def generate(lo,hi):
    single={};twins={};cnt={}
    for k in KS:
        sc=tc=0
        for off in (2,4):
            for a,p in progressions(lo,hi,k,off):
                assert a*a-(a-k)**2-off==p
                single.setdefault(p,[]).append((a,k,off));sc+=1
        for a,p in progressions(lo,hi-2,k,4,True):
            assert a*a-(a-k)**2-4==p and a*a-(a-k)**2-2==p+2
            twins.setdefault(p,[]).append((a,k));tc+=1
        cnt[str(k)]={'single_states':sc,'twin_states':tc}
    return single,twins,cnt

def calc(lo,hi,label):
    S,T,C=generate(lo,hi)
    # freeze generator outputs before classical testing
    with (P/f'{label}_candidates.csv').open('w') as f:
        w=csv.writer(f);w.writerow(['type','candidate_lower','a','k','radius_extra_squared'])
        for p,states in sorted(S.items()):
            for a,k,off in states:w.writerow(['single',p,a,k,off])
        for p,states in sorted(T.items()):
            for a,k in states:w.writerow(['twin',p,a,k,4])
    # only now classical validation
    V={p for p in S if isprime(p)}; Q={p for p in T if p in V and p+2 in V}
    wheel={p for p in range(lo,hi+1) if gcd(p,W)==1}
    wt={p for p in range(lo,hi-1) if gcd(p,W)==gcd(p+2,W)==1}
    assert set(S)==wheel and set(T)==wt
    # exact independent full-range verification of coverage
    truth={p for p in range(lo,hi+1) if isprime(p)}
    assert V==truth and Q=={p for p in truth if p+2 in truth}
    with (P/f'{label}_verified.csv').open('w') as f:
        w=csv.writer(f);w.writerow(['p','twin_lower','a','k','offset','SIM_60_residue','SIM_30030_residue','ONL_hidden_irreducible_scalar','OMNL_twin_determinant'])
        for p in sorted(V):
            a,k,off=S[p][0];w.writerow([p,int(p in Q),a,k,off,p%60,p%W,p*p,p*(p+2) if p in Q else ''])
    return {'range':[lo,hi],'states_by_k':C,'single_states':sum(map(len,S.values())),'twin_states':sum(map(len,T.values())),'single_candidates':len(S),'twin_candidates':len(T),'primes':len(V),'twins':len(Q),'nonprime_candidates':len(S)-len(V),'failed_twin_candidates':len(T)-len(Q),'matched_wheel_equal':True,'largest_prime':max(V),'largest_twin':[max(Q),max(Q)+2], 'largest_twin_states':T[max(Q)], 'largest_twin_center':max(Q)+1, 'hidden_product':max(Q)*(max(Q)+2),'max_prime_states':S[max(V)],'twin_list':sorted(Q), 'prime_residue_counts':dict(Counter(p%60 for p in V)),'twin_center_residue_counts':dict(Counter((p+1)%60 for p in Q)),'candidate_sha256':hashlib.sha256((P/f'{label}_candidates.csv').read_bytes()).hexdigest()}

# ROOT-C: archived tri(v,q), v=100*(b,c,d), q in {-1,0,1}; exact integer slice.
def rootc(a,b,c,d,q):
    A,B,C=a+50*b,a+50*c,a-50*(b+c)
    x,y,z=(22+5*q)*d,15*c,(22-5*q)*b
    return A*B*C+2*x*y*z-A*z*z-B*y*y-C*x*x

def root_scan():
    candidates={};states=Counter();stats={}
    for q in (-1,0,1):
        for a in range(2,501):
            for b,c,d in product(range(-2,3),repeat=3):
                p=rootc(a,b,c,d,q);states[q]+=1
                if p>1 and (gcd(p,W)==1 or p in (2,3,5,7,11,13)):
                    candidates.setdefault(p,[]).append((a,b,c,d,q))
    with (P/'root_c_candidates.csv').open('w') as f:
        w=csv.writer(f);w.writerow(['det','a','b','c','d','q']);w.writerows((p,*x) for p,ss in sorted(candidates.items()) for x in ss)
    V={p for p in candidates if isprime(p)};T={p for p in V if p+2 in V}
    with (P/'root_c_verified.csv').open('w') as f:
        w=csv.writer(f);w.writerow(['det','a','b','c','d','q']);w.writerows((p,*x) for p in sorted(V) for x in candidates[p])
    for q in (-1,0,1):
        C={p for p,ss in candidates.items() if any(x[-1]==q for x in ss)};Pq=C&V;stats[str(q)]={'states':states[q],'unique_candidates':len(C),'unique_prime_dets':len(Pq),'prime_det_states':sum(sum(x[-1]==q for x in candidates[p]) for p in Pq),'twins_det_values':sum(p+2 in Pq for p in Pq)}
    return {'states':sum(states.values()),'candidates':len(candidates),'prime_dets':len(V),'twin_det_values':len(T),'even_det2':candidates.get(2,[]) if 2 in V else [],'largest':max(V),'largest_states':candidates[max(V)][:5],'largest_twin':max(T) if T else None,'largest_twin_states':[candidates[max(T)][:2],candidates[max(T)+2][:2]] if T else [],'q_stats':stats}

if __name__=='__main__':
    res={'large':calc(10**18,10**18+100000,'large'),'holdout':calc(10**18+10**6,10**18+10**6+100000,'holdout'),'root_c':root_scan()}
    # Small Goldbach comparison generated from same shells, restore exceptional small prime factors of W.
    S,T,C=generate(2,1000); V={p for p in S if isprime(p)}|{2,3,5,7,11,13};assert V=={p for p in range(2,1001) if isprime(p)}
    gold={n:sum(p<=n-p and n-p in V for p in V) for n in range(4,1001,2)}
    res['goldbach']={'range':[4,1000],'covered':sum(x>0 for x in gold.values()),'pairs':sum(gold.values()),'max':max(gold.items(),key=lambda x:x[1])}
    res['source_hashes']={n:hashlib.sha256((P.parent/n).read_bytes()).hexdigest() for n in ('ONL_ROOT_ABCD_R03.zip','ONL_SIM_DINAMIK_R01.zip','OONL_SUREKLI_R03.zip','ONL_SIM_ASAL_ESLESTIRME_R01.zip')}
    (P/'results.json').write_text(json.dumps(res,indent=2));print(json.dumps(res,indent=2))
