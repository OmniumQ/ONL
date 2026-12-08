"""Degree-resolved positive Dyson majorant, evaluated at 80 decimal digits."""
import csv,math
from pathlib import Path
import mpmath as mp
import r2_model as m
from run import dump,dim,bound
mp.mp.dps=80
D=Path(__file__).parent

def strengths(freq):
    # degree-preserving part of the commutator goes into the block diagonal propagator
    out=[m.cb([(w,v) for w,v in m.a0+m.ac+m.as_ if len(w)==d]) for d in (1,2,3)]
    # a0/ac can occur at same degree: use separate groups and triangle (not combine norms)
    out=[sum(m.cb([(w,v) for w,v in arr if len(w)==d]) for arr in (m.a0,m.ac,m.as_)) for d in (1,2,3)]
    out[1]+=2*math.sqrt(2)*m.gamma*.20*.17
    if freq:
        for d in (1,2,3):out[d-1]+=sum(m.cb([(w,v) for w,v in arr if len(w)==d]) for arr in (m.bf,m.cf))
    return out

def majorant(T,c,k):
    a=[mp.mpf(str(T))*mp.mpf(str(v)) for v in c]; b=[mp.mpf(1)]
    for n in range(1,k+1):b.append(sum(d*a[d-1]*b[n-d] for d in range(1,min(3,n)+1))/n)
    return mp.exp(mp.mpf(str(m.L))*mp.mpf(str(T)))*(mp.exp(sum(a))-sum(b))
rows=[];ap=[]
for r in csv.DictReader((D/'degree_dynamics.csv').open()):
    T=float(r['T']);freq=int(r['freq']);k=int(r['k']);c=strengths(freq);new=float(majorant(T,c,k));old=float(r['degree_certificate']);actual=float(r['max_sample_error']);assert actual<=new+1e-9 and new<=old+1e-12
    rows.append(dict(T=T,freq=freq,k=k,c1=c[0],c2=c[1],c3=c[2],old=old,refined=new,max_sample_error=actual,improvement=old/new))
for r in csv.DictReader((D/'a_priori.csv').open()):
    T=float(r['T']);freq=int(r['freq']);eta=float(r['eta']);c=strengths(freq);k=0
    while majorant(T,c,k)>eta:k+=1
    oldk=int(r['k']);assert k<=oldk
    ap.append(dict(T=T,freq=freq,eta=eta,old_k=oldk,new_k=k,old_rank=r['rank_upper'],new_rank=str(3**(k//2)),old_dimension=r['dimension_upper'],new_dimension=str(dim(k)),new_bound=float(majorant(T,c,k))))
dump('degree_refined.csv',rows);dump('a_priori_refined.csv',ap)
print('refined',len(rows),'cases',len(ap),'a priori comparisons')
for r in ap:print(r)
