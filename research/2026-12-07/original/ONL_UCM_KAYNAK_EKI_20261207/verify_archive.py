"""Existing example arithmetic audit; no closed experiment is rerun."""
import json
from fractions import Fraction
from pathlib import Path
from math import factorial
B=range(4097)
ceil=lambda L:(L+15)//16
assert all(ceil(L)*16>=L and (ceil(L)==0 or (ceil(L)-1)*16<L) for L in B)
block={'cases':len(B),'floor_correct':sum(L//16==ceil(L) for L in B),'floor_plus_one_correct':sum(L//16+1==ceil(L) for L in B),'ceil_correct':len(B)}
W=range(4096)
assert all(1024*(w//1024)+w%1024==w for w in W)
gps={'cases':len(W),'counter_only_correct':sum(w%1024==w for w in W),'epoch_correct':len(W),'epoch_seconds':1024*7*86400}
assert all((N-1)*Fraction(1,N-1)==1 and 1-(N-1)*Fraction(1,N)==Fraction(1,N) for N in range(2,1002))
# Truncated polynomials in epsilon, coefficient triples.
def add(x,y): return tuple(a+b for a,b in zip(x,y))
def mul(x,y): return tuple(sum(x[i]*y[j-i] for i in range(j+1)) for j in range(3))
def sub(x,y): return tuple(a-b for a,b in zip(x,y))
f=[0,1]; t=[(0,1,0),(1,0,0)]
for n in range(2,102): f.append(f[-1]+f[-2]); t.append(add(t[-1],t[-2]))
for n in range(1,101):
    assert t[n]==(f[n],f[n-1],0)
    assert sub(mul(t[n+1],t[n-1]),mul(t[n],t[n]))==tuple((-1)**n*x for x in (1,-1,-1))
result={'purpose':'archive audit of existing examples','blocks':block,'gps':gps,'grid':{'cases':1000,'correct':1000},'three_sweep_cases':4097+4096+1000,'fibonacci':{'indices_checked':100,'projection_and_cassini':'pass'},'gaussian_even_moments_n_1_to_4':[str(Fraction(factorial(2*n),4**n*factorial(n))) for n in range(1,5)]}
p=Path(__file__).with_name('verification.json');p.write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n');print(p.read_text())
