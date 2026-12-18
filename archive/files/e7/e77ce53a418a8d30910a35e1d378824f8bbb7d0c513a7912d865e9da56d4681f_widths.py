from run import *
rows=[]; inputs=[]
# Small fixed-width controls; same m=4n, not a threshold or hardness claim.
for k in [3,4,5,6]:
 for seed in [101,202]:
    n=16;r=random.Random(1000*k+seed);f=canon([tuple(v*r.choice((-1,1)) for v in r.sample(range(1,n+1),k)) for _ in range(4*n)]);inputs.append(dict(k=k,seed=seed,n=n,clauses=f))
    z,seq,logs,m=source(f,n,True); b,bt=brute(f,n,seq) if z is not None else (None,None);c,sp,st,sec=scalar(f,seq)
    if z is not None:assert z==b and z[0]==c
    rows.append(dict(k=k,seed=seed,n=n,m=len(f),**m,count=z[0] if z else '',even=(z[0]+z[2])//2 if z else '',odd=(z[0]-z[2])//2 if z else '',brute_checked=z is not None,brute_seconds=bt,scalar_count=c,scalar_seconds=sec,variable_order=' '.join(map(str,seq))))
save('widths.csv',rows);(P/'width_inputs.json').write_text(json.dumps(inputs,indent=2));print([(x['k'],x['seed'],x['status'],x['peak'],x['count']) for x in rows])
