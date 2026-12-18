from run import *
# Static connectivity components + dynamic unit/occurrence ranking inside each.
# No equivalence oracle. Reuses exact source transition code; variable selection is guarded.
import run
orig=run.choose
def components(f,n):
    p=list(range(n+1))
    def root(x):
        while p[x]!=x:x=p[x]
        return x
    for c in f:
        if c:
            a=abs(c[0])
            for x in c[1:]:p[root(abs(x))]=root(a)
    return {v:min(w for w in range(1,n+1) if root(w)==root(v)) for v in range(1,n+1)}
def bitcount_ref(f,n):
    size=1<<n; nbytes=size//8; full=(1<<size)-1
    masks={}
    for v in range(1,n+1):
        if v<=3: masks[v]=int.from_bytes(bytes([ (0xaa,0xcc,0xf0)[v-1]])*nbytes,'little')
        else:
            b=1<<(v-4);masks[v]=int.from_bytes((b'\0'*b+b'\xff'*b)*(nbytes//(2*b)),'little')
    valid=full
    for c in f:
        good=0
        for x in c:good|=masks[x] if x>0 else full^masks[-x]
        valid&=good
    return valid.bit_count()
rows=[];hist=[]
for case in json.loads((P/'inputs.json').read_text()):
    f=tuple(map(tuple,case['clauses']));n=case['n'];comp=components(f,n)
    def pick(states,remaining):
        m=min(comp[v] for v in remaining);return orig(states,[v for v in remaining if comp[v]==m])
    run.choose=pick
    z,seq,logs,metrics=source(f,n,True);c,sp,st,sec=scalar(f,seq)
    t=time.perf_counter();ref=bitcount_ref(f,n) if n<=24 else None;rt=time.perf_counter()-t
    if z is not None:
        assert z[0]==c
        if ref is not None:assert z[0]==ref
        if case['expected'] is not None:assert z[0]==case['expected']
    for l in logs:hist.append(dict(id=case['id'],**l))
    rows.append(dict(id=case['id'],n=n,components=len(set(comp.values())),**metrics,count=z[0] if z else '',weight_sum=z[1] if z else '',even=(z[0]+z[2])//2 if z else '',odd=(z[0]-z[2])//2 if z else '',diag_diff=z[3] if z else '',coherence_re=z[4] if z else '',coherence_im=z[5] if z else '',scalar_count=c,scalar_seconds=sec,bitset_count=ref,bitset_seconds=rt if ref is not None else '',variable_order=' '.join(map(str,seq))))
save('guarded_results.csv',rows);save('guarded_history.csv',hist)
print('guarded',len(rows),Counter(r['status'] for r in rows),'bitset',sum(r['bitset_count'] is not None for r in rows));print('times',sum(r['seconds'] for r in rows),sum(r['scalar_seconds'] for r in rows));print([(r['id'],r['peak'],r['transitions']) for r in rows if r['n']>=64 or 'matching_equalities_24' in r['id']])
