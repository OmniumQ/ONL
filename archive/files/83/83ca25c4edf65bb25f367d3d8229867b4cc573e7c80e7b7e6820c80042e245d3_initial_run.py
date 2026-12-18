"""D13 R01: exact source fibres; ONL dual, OMNL split, OONL integer density channels.
No XYZ. No new foundational law. Python 3 + numpy. All timings single runs.
"""
import csv, json, time, random, math, hashlib
from pathlib import Path
from fractions import Fraction
from collections import Counter
import numpy as np
P=Path(__file__).resolve().parent
# Formula: canonical syntactic residual, no semantic equivalence oracle.
def canon(cs):
    out=set()
    for c in cs:
        c=frozenset(c)
        if not c:return None
        if any(-x in c for x in c):continue
        out.add(tuple(sorted(c)))
    return tuple(sorted(out))
def restrict(f,v,b):
    lit=v if b else -v
    return canon(tuple(x for x in c if x!=-lit) for c in f if lit not in c)
# (C,W,D,Q,R,I) dual C+WE, split signed D=even-odd,
# OONL density sum [[(4C+Q)/2,R+iI],[R-iI,(4C-Q)/2]].
# Initial matrix [[3,1+i],[1-i,1]] has trace 4. X/S conjugations exact.
INIT=(1,0,1,2,1,1)
def move(z,b):
    C,W,D,Q,R,I=z
    return (C,W+C,-D,Q,I,-R) if b else (C,W,D,-Q,R,-I)
def plus(a,b):return tuple(x+y for x,y in zip(a,b))
def choose(states,remaining):
    # common ordering chosen using distinct residuals; counts units and occurrences.
    unit=Counter();occ=Counter()
    for f in states:
        for c in f:
            for l in c:occ[abs(l)]+=1
            if len(c)==1:unit[abs(c[0])]+=1
    return max(remaining,key=lambda v:(unit[v],occ[v],-v))
def source(f,n,adaptive=False,order=None,cap=100000):
    t=time.perf_counter(); s={} if f is None else {f:(INIT,0)}; rem=list(range(1,n+1)); log=[]; seq=[]; transitions=0; merges=0; peak=len(s); peak_payload=0; peak_lits=0
    for d in range(n):
        v=order[d] if order else choose(s,rem) if adaptive else rem[0];rem.remove(v);seq.append(v)
        out={}; dead=0; m=0; tally=0; b0=b1=0
        for g,(z,w) in s.items():
            for b in (0,1):
                transitions+=1; h=restrict(g,v,b)
                if h is None:dead+=1;continue
                y=move(z,b); wit=w|(b<<(v-1))
                if h in out:old,ow=out[h];out[h]=(plus(old,y),ow);m+=1
                else:out[h]=(y,wit)
                if b:b1+=z[0]
                else:b0+=z[0]
        merges+=m;s=out;peak=max(peak,len(s));total=sum(z[0] for z,w in s.values());lits=sum(len(c) for g in s for c in g); bits=sum(sum(abs(x).bit_length()+1 for x in z) for z,w in s.values());peak_payload=max(bits,peak_payload);peak_lits=max(lits,peak_lits)
        # Source-relative discrete chart. R02 origin/scale example, exact transport.
        # State-dependent chart is metadata, not an oracle or extra physics.
        o=Fraction(b1-b0,max(1,b1+b0));hscale=Fraction(1+len(s),1+len(s)+d+1);x=o+hscale*(d+1);assert (x-o)/hscale==d+1
        log.append(dict(depth=d+1,var=v,classes=len(s),live_prefixes=total,merged=m,dead=dead,source_origin=str(o),source_scale=str(hscale),payload_bits=bits,residual_literals=lits))
        if len(s)>cap:return None,seq,log,dict(status='UNKNOWN_CAP',peak=peak,transitions=transitions,merges=merges,seconds=time.perf_counter()-t,peak_payload_bits=peak_payload,peak_residual_literals=peak_lits,witness='')
    z,w=s.get((),((0,)*6,0));assert (z[0]+z[2])%2==0 and abs(z[2])<=z[0];assert z[4]**2+z[5]**2 <= 4*z[0]**2-z[3]**2//4 # PSD bound (Q even)
    if z[0]: assert all(any(bool(w&(1<<(abs(l)-1)))==(l>0) for l in c) for c in f)
    return z,seq,log,dict(status='SAT' if z[0] else 'UNSAT',peak=peak,transitions=transitions,merges=merges,seconds=time.perf_counter()-t,peak_payload_bits=peak_payload,peak_residual_literals=peak_lits,witness=w if z[0] else '')
def scalar(f,seq,cap=100000):
    t=time.perf_counter();s={} if f is None else {f:1};peak=len(s);tr=0
    for v in seq:
        out={}
        for g,z in s.items():
            for b in (0,1):
                tr+=1;h=restrict(g,v,b)
                if h is not None:out[h]=out.get(h,0)+z
        s=out;peak=max(peak,len(s))
        if len(s)>cap:return None,peak,tr,time.perf_counter()-t
    return s.get((),0),peak,tr,time.perf_counter()-t
# Independent direct enumeration: evaluate original clauses, then ordered channels on accepted assignments.
def brute(f,n,seq):
    t=time.perf_counter();C=W=D=Q=R=I=0
    if f is not None:
        for lo in range(0,1<<n,65536):
            a=np.arange(lo,min(lo+65536,1<<n),dtype=np.uint64);valid=np.ones(len(a),dtype=bool)
            for c in f:
                good=np.zeros(len(a),dtype=bool)
                for l in c:good|=((a>>(abs(l)-1))&1)==int(l>0)
                valid&=good
            a=a[valid];N=len(a);C+=N
            if not N:continue
            w=np.zeros(N,dtype=np.int64);q=np.full(N,2,dtype=np.int64);r=np.ones(N,dtype=np.int64);i=r.copy()
            for v in seq:
                b=((a>>(v-1))&1).astype(bool);w+=b;q=np.where(b,q,-q);r,i=np.where(b,i,r),np.where(b,-r,-i)
            W+=int(w.sum());D+=int(np.where(w%2,-1,1).sum());Q+=int(q.sum());R+=int(r.sum());I+=int(i.sum())
    return (C,W,D,Q,R,I),time.perf_counter()-t

def cases():
    for n in [3,4,5,6,12,16,20,32,64,128]:
        yield 'single_or',n,[(i for i in range(1,n+1))],(1<<n)-1,0
        # disjoint 3-clauses and residual free variables
        q,r=divmod(n,3);yield 'disjoint_3sat',n,[(i,i+1,i+2) for i in range(1,3*q+1,3)],7**q*2**r,0
        yield 'chain',n,[(-i,i+1) for i in range(1,n)],n+1,0
    for p in [3,6,9,10,12,14]:
        n=2*p;yield 'matching_equalities',n,[(a,b) for i in range(1,p+1) for a,b in [(-i,i+p),(i,-i-p)]],1<<p,0
    for n in [12,16,20,24]:
        for seed in [13,27,42]:
            r=random.Random(seed+n);cs=[]
            for _ in range(round(4.26*n)):cs.append(tuple(v*r.choice((-1,1)) for v in r.sample(range(1,n+1),3)))
            yield 'random_3sat',n,cs,None,seed
    for pigeons in [4,5]:
        h=pigeons-1;v=lambda i,j:i*h+j+1
        cs=[tuple(v(i,j) for j in range(h)) for i in range(pigeons)]+[(-v(i,j),-v(k,j)) for j in range(h) for i in range(pigeons) for k in range(i+1,pigeons)]
        yield 'pigeonhole',pigeons*h,cs,0,0
    yield 'source_zero_unsat',3,[(1,),(-1,)],0,0

def save(name,rows):
    if rows:
        with open(P/name,'w',newline='') as f:w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
if __name__=='__main__':
    rows=[];hist=[];inputs=[];negative=[]
    for family,n,cs,expected,seed in cases():
        f=canon(cs);ident=f'{family}_{n}_{seed}';inputs.append(dict(id=ident,n=n,clauses=f,expected=expected))
        for adaptive in (False,True):
            z,seq,logs,metrics=source(f,n,adaptive);name='adaptive' if adaptive else 'natural';c,sp,st,sec=scalar(f,seq)
            bz,bt=brute(f,n,seq) if n<=20 and z is not None else (None,None)
            if z is not None:
                assert c==z[0] and sp==metrics['peak'] and st==metrics['transitions']
                if expected is not None:assert z[0]==expected
                if bz is not None:assert bz==z,(ident,name,bz,z)
            for l in logs:hist.append(dict(id=ident,order=name,**l))
            vals=z if z is not None else ('',)*6
            rows.append(dict(id=ident,family=family,n=n,m=len(f),seed=seed,order=name,**metrics,count=vals[0],weight_sum=vals[1],even=(z[0]+z[2])//2 if z else '',odd=(z[0]-z[2])//2 if z else '',diag_diff=vals[3],coherence_re=vals[4],coherence_im=vals[5],scalar_count=c,scalar_peak=sp,scalar_transitions=st,scalar_seconds=sec,brute_seconds=bt,brute_checked=bz is not None,analytic_checked=expected is not None and z is not None,variable_order=' '.join(map(str,seq))))
        print(ident,[(r['order'],r['count'],r['peak']) for r in rows[-2:]],flush=True)
    # Counterexample: same weight but different residual (source NULL).
    f=canon([(1,2),(-1,3)])
    a=restrict(restrict(f,1,0),2,1);b=restrict(restrict(f,1,1),2,0)
    negative.append(dict(example='same_weight_different_residual',A=str(a),B=str(b),count_A=source(a,3,order=[3,1,2])[0][0]//4,count_B=source(b,3,order=[3,1,2])[0][0]//4))
    # OONL zero-coherence != UNSAT: free 2-bit average can cancel; explicit plus/minus density sum.
    save('results.csv',rows);save('history.csv',hist);save('negative.csv',negative);(P/'inputs.json').write_text(json.dumps(inputs,indent=2));print('cases',len(inputs),'runs',len(rows),'brute',sum(r['brute_checked'] for r in rows),'analytic',sum(r['analytic_checked'] for r in rows))
