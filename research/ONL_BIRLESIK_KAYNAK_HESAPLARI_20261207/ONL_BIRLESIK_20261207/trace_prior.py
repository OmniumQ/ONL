import csv,json,math,time
from pathlib import Path
from fractions import Fraction
from collections import Counter
import numpy as np
from prior import canon,cof,vs,DSU,components,pot
P=Path(__file__).resolve().parent

def weights(F,n):
    W={}
    for v in range(1,n+1):
        a,b=[sum((Fraction(1,2**len(c)) for c in cof(F,v,k)),Fraction(0)) for k in (0,1)]
        q=(a-b)/max(Fraction(1,8),a+b)
        j=round(512*(.5+.25*float(q)*math.cos(.65*float(q))))
        assert 128<=j<=384; W[v]=(512-j,j)
    return W

def trace(F,W,n,limit=500000,seconds=4):
    cache={}; zero=set(); stats=Counter();start=time.monotonic()
    def rec(F,W,depth=0):
        stats['states']+=1
        if stats['states']>limit or time.monotonic()-start>seconds: raise TimeoutError
        if () in F:return (0,0)
        fac=1; nc=1; active=vs(F)
        for v in W.keys()-active:fac*=sum(W[v]);nc*=2
        W={v:W[v] for v in active}
        if not F:return nc,fac
        ren={v:i+1 for i,v in enumerate(sorted(W))};key=canon(tuple(ren[abs(l)]*(1 if l>0 else -1) for l in c) for c in F); wk=(key,tuple(W[v] for v in sorted(W)))
        if key in zero:return 0,0
        if wk in cache:
            a,b=cache[wk];return a*nc,b*fac
        def solve(F,W):
            unit=next((c[0] for c in F if len(c)==1),None)
            if unit is not None:
                v=abs(unit);a,b=rec(cof(F,v,int(unit>0)),{u:w for u,w in W.items() if u!=v},depth);stats['forced']+=1
                return a,b*W[v][int(unit>0)]
            D=DSU(W); cs=set(F); merges=0
            for c in F:
                if len(c)!=2:continue
                a,b=c;opp=tuple(sorted((-a,-b)))
                if opp not in cs or c>opp:continue
                good,new=D.union(abs(a),abs(b),1^(a<0)^(b<0))
                if not good:return 0,0
                merges+=new
            if merges:
                NW={}
                for v,(a,b) in W.items():
                    r,s=D.find(v);x,y=NW.get(r,(1,1));NW[r]=(x*(b if s else a),y*(a if s else b))
                def lit(l):
                    r,b=D.find(abs(l));return -r if b^(l<0) else r
                FF=canon(tuple(lit(l) for l in c) for c in F);stats['merged']+=merges
                return rec(FF,NW,depth)
            parts=components(F)
            if len(parts)>1:
                A=B=1
                for g in parts:
                    a,b=rec(g,{v:W[v] for v in vs(g)},depth);A*=a;B*=b
                    if not A:break
                stats['split']+=1;return A,B
            cnt=Counter(abs(l) for c in F for l in c);m=max(cnt.values());cand=[]
            for v in sorted(v for v in cnt if cnt[v]==m)[:6]:
                g,h=cof(F,v,0),cof(F,v,1);c0,c1=pot(g),pot(h);q=(c0-c1)/max(1,c0+c1);theta=7*depth/max(n,1)+.65*q
                score=(c0+c1)*(1+.2*q*q)-abs(c0-c1)*abs(math.cos(theta));cand.append((score,v,g,h))
            _,v,g,h=min(cand,key=lambda z:(z[0],z[1]));NW={u:w for u,w in W.items() if u!=v};stats['joins']+=1
            a,b=rec(g,NW,depth+1);c,d=rec(h,NW,depth+1)
            return a+c,W[v][0]*b+W[v][1]*d
        a,b=solve(F,W); assert (a==0)==(b==0)
        cache[wk]=(a,b)
        if not a:zero.add(key)
        return a*nc,b*fac
    try:a,b=rec(F,W);return 'OK',a,b,dict(stats)
    except TimeoutError:return 'LIMIT',None,None,dict(stats)

def spectrum(F,W,n):
    X=np.arange(1<<n,dtype=np.uint64);H=np.zeros(len(X),dtype=np.int32)
    for c in F:
        viol=np.ones(len(X),dtype=bool)
        for l in c:viol &= (((X>>np.uint64(abs(l)-1))&1)==int(l<0))
        H+=viol
    hist=np.bincount(H,minlength=len(F)+1).tolist();wh=[0]*(len(F)+1)
    for x,e in enumerate(H):
        z=math.prod(W[i][(x>>(i-1))&1] for i in range(1,n+1));wh[int(e)]+=z
    assert sum(hist)==2**n and sum(wh)==512**n
    return hist,wh

def main():
    seen=set();out=[];spec=[]
    for filename in ('instances_76.json','instances_44.json'):
        for j,c in enumerate(json.loads((P/filename).read_text())):
            F=canon(c.get('F',c.get('clauses')));n=c['n'];ref=c.get('reference',c.get('reference_count'))
            if (n,F) in seen:continue
            seen.add((n,F));W=weights(F,n);status,a,z,stats=trace(F,W,n)
            if status=='OK':
                assert a==ref,(filename,j,a,ref)
                assert (a==0)==(z==0)
                assert a*math.prod(min(w) for w in W.values())<=z<=a*math.prod(max(w) for w in W.values())
            if n<=16:
                h,wh=spectrum(F,W,n);assert h[0]==ref
                if status=='OK':assert wh[0]==z
                spec.append(dict(group=filename,index=j,n=n,counts=h,weights=[str(t) for t in wh]))
            out.append(dict(group=filename,index=j,family=c['family'],n=n,clauses=len(F),reference=ref,status=status,count=a,source_trace=z,source_total=512**n,acceptance=float(Fraction(z,512**n)) if z is not None else None,**stats))
            print(filename,j,n,status,flush=True)
    fields=list(dict.fromkeys(k for row in out for k in row))
    with (P/'results.csv').open('w',newline='') as f:w=csv.DictWriter(f,fieldnames=fields);w.writeheader();w.writerows(out)
    (P/'spectra.json').write_text(json.dumps(spec,indent=1));print('unique',len(out),'OK',sum(r['status']=='OK' for r in out),'spectra',len(spec),flush=True)
if __name__=='__main__':main()
