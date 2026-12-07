"""Reproduction of existing ONL core examples; no closed experiment is restarted.
Integer units of 0.1 for the residual certificate; no terminal switching charge.
"""
from pathlib import Path
from itertools import product
from fractions import Fraction
import json
ROOT=Path(__file__).resolve().parents[1]
Y=((0,4,0,0,0),(0,1,0,0,0),(0,0,1,5,0),(0,0,0,1,0))
B=4; C=3; G=1; M=4

def edge(i,k,p,s):
    return (C*s+G*abs(s-p), (1-s)*abs(Y[i][k+1]-Y[i][k])+abs(s-p)*abs(Y[i][k]))

def evaluate(seq):
    c=r=0
    for i,row in enumerate(seq):
        p=0
        for k,s in enumerate(row):
            dc,dr=edge(i,k,p,s);c+=dc;r+=dr;p=s
    return c,r

def dp():
    global_states={0:(0,())}
    for i in range(len(Y)):
        states={(0,0):(0,())}
        for k in range(M):
            new={}
            for (p,b),(cost,seq) in states.items():
                for s in (0,1):
                    dc,dr=edge(i,k,p,s);bb=b+dr
                    if bb>B:continue
                    key=(s,bb);val=(cost+dc,seq+(s,))
                    if key not in new or val<new[key]:new[key]=val
            states=new
        local={}
        for (s,b),val in states.items():
            if b not in local or val<local[b]:local[b]=val
        new={}
        for b,(c,ss) in global_states.items():
            for q,(a,row) in local.items():
                if b+q>B:continue
                v=(c+a,ss+(row,));key=b+q
                if key not in new or v<new[key]:new[key]=v
        global_states=new
    return min((c,b,ss) for b,(c,ss) in global_states.items())

def brute():
    best=None; feasible=0
    for bits in product((0,1),repeat=len(Y)*M):
        ss=tuple(bits[i*M:(i+1)*M] for i in range(len(Y)));c,b=evaluate(ss)
        if b<=B:
            feasible+=1;v=(c,b,ss)
            if best is None or v<best:best=v
    return best,feasible

def run():
    a=dp();b,count=brute();assert a==b
    static=min(evaluate(tuple((s,)*M for s in row))[0] for row in product((0,1),repeat=len(Y)) if evaluate(tuple((s,)*M for s in row))[1]<=B)
    c,b,seq=a
    max_err_sq=max(sum((1-seq[i][k])*Y[i][j]**2 for i in range(len(Y))) for k in range(M) for j in (k,k+1))
    return {'exhaustive_schedules':2**(len(Y)*M),'feasible_schedules':count,'optimal_cost':c,'certificate':str(Fraction(b,10)), 'max_error_squared':str(Fraction(max_err_sq,100)), 'schedule':seq,'static_cost':static,'full_cost':evaluate(tuple((1,)*M for _ in Y))[0], 'method':'exact integers; reconstructed from archived example; ties lexicographic after cost and certificate'}
if __name__=='__main__':
    result=run();p=ROOT/'results/core_reproduction.json';p.write_text(json.dumps(result,indent=2)+'\n');print(json.dumps(result,indent=2))
