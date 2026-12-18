from pathlib import Path
import json,csv,math
from sympy import isprime,Matrix,integer_nthroot
import mpmath as mp
from run import W, rootc
P=Path(__file__).parent
r=json.loads((P/'results.json').read_text())
out={}
for label in ('large','holdout'):
    lo,hi=r[label]['range']; known={int(row['p']) for row in csv.DictReader((P/f'{label}_verified.csv').open())}
    # Independent OMNL candidate source: (a+E)(a-E)=a²-1,
    # its factors a-1,a+1. All twins >3 have center multiple of 6.
    # Direct residue progression in center (no prime list input).
    mids=[j for j in range(0,W,6) if math.gcd(j-1,W)==math.gcd(j+1,W)==1]
    midset={a for j in mids for a in range(lo+1+(j-lo-1)%W,hi,W)}
    candidates={a-1 for a in midset}
    Q={p for p in candidates if isprime(p) and isprime(p+2)}
    assert Q==set(r[label]['twin_list'])
    # ONL/ROOT-B: X=s²+E, E²=0. Irreducible iff s is a prime power (s>=2).
    # Generate square states from every admissible root index, before validating s.
    sqstates=[(s,s*s) for j in range(W) if math.gcd(j,W)==1 for s in range(lo+(j-lo)%W,hi+1,W)]
    rootpr={s for s,z in sqstates if isprime(s)}; assert rootpr==known
    pp=set(rootpr)
    for exponent in range(2,hi.bit_length()):
        lowroot,exact=integer_nthroot(lo,exponent); lowroot+=not exact
        highroot,_=integer_nthroot(hi,exponent)
        for base in range(max(2,int(lowroot)),int(highroot)+1):
            if isprime(base):pp.add(base**exponent)
    assert pp.issubset({s for s,z in sqstates})
    # OMNL prime elements lift p to ((p+1)/2,(p-1)/2); quotient is F_p.
    with (P/f'{label}_family_witnesses.csv').open('w') as f:
        w=csv.writer(f);w.writerow(['p','ONL_ROOTB_scalar_square','ONL_ROOTB_internal','OMNL_scalar','OMNL_internal','ROOT_A_realized_scalar','twin_lower'])
        for p in sorted(known):
            a,b=(p+1)//2,(p-1)//2
            assert a+b==p and a-b==1 and a*a-b*b==p
            w.writerow([p,p*p,1,a,b,p,int(p in Q)])
    p=max(Q);a,k=r[label]['largest_twin_states'][0]
    v1=(a-k,2,0);v2=(a-k,1,1)
    assert a*a-sum(x*x for x in v1)==p and a*a-sum(x*x for x in v2)==p+2
    mp.mp.dps=85
    R1=mp.sqrt(sum(x*x for x in v1));R2=mp.sqrt(sum(x*x for x in v2))
    angle1=mp.degrees(mp.atan2(R1,a));angle2=mp.degrees(mp.atan2(R2,a))
    # angle between the two vectors (not angle against scalar axis)
    cross=(v1[1]*v2[2]-v1[2]*v2[1],v1[2]*v2[0]-v1[0]*v2[2],v1[0]*v2[1]-v1[1]*v2[0])
    angle_between=mp.degrees(mp.atan2(mp.sqrt(sum(x*x for x in cross)),sum(x*y for x,y in zip(v1,v2))))
    out[label]={'omnl_midpoint_candidates':len(midset),'omnl_twins':len(Q),'dual_square_candidates':len(sqstates),'dual_proven_irreducibles':len(pp),'dual_extra_prime_power_roots':sorted(pp-rootpr),'dual_witness_scalar':p*p,'dual_witness_internal':1,'split_prime_witness':[(p+1)//2,(p-1)//2], 'split_next_prime_witness':[(p+3)//2,(p+1)//2], 'shells':[v1,v2],'r2_difference':sum(x*x for x in v1)-sum(x*x for x in v2),'radius_diff':mp.nstr(R1-R2,16),'angle_scalar_diff_deg':mp.nstr(angle1-angle2,16),'angle_internal_vectors_deg':mp.nstr(angle_between,16),'cycle60':[p%60,(p+2)%60], 'gaussian_certified_irr_count':sum(p%4==3 for p in known),'classic_even_prime_in_interval':0}
# ROOT-C exact check of largest witness
p=r['root_c']['largest'];a,b,c,d,q=r['root_c']['largest_states'][0]
M=Matrix([[a+50*b,(22+5*q)*d,15*c],[(22+5*q)*d,a+50*c,(22-5*q)*b],[15*c,(22-5*q)*b,a-50*(b+c)]])
assert M.det()==p and isprime(p)
rows=list(csv.DictReader((P/'root_c_verified.csv').open()))
composites=[row for row in rows if not isprime(int(row['a']))]
assert composites
out['root_c_hidden']={'states':len(composites),'distinct_determinants':len({int(row['det']) for row in composites}),'example':composites[-1]}
out['root_c_witness']={'matrix':[[int(x) for x in row] for row in M.tolist()],'det':p,'scalar':a,'q':q,'scalar_prime':bool(isprime(a)),'phase60':p%60}
# Even determinant and zero-projection witnesses in selected exact lattices.
out['even']={'oonl_hermitian_integer_example':{'a':2,'v':[1,1,0],'det':2,'note':'determinant prime only; 2 is not Gaussian prime'},'onl_dual_even_irreducible':[4,1],'onl_zero_projection_prime_ideal':'(E), quotient Z'}
(P/'family_comparison.json').write_text(json.dumps(out,indent=2));print(json.dumps(out,indent=2))
