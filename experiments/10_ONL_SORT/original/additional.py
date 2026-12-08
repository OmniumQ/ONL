import json,time,statistics,random
from pathlib import Path
from onl_sort import *
from collections import Counter
P=Path(__file__).parent
# Each pair deliberately differs first in one chosen component.
z=(0,0,0); one=(1,0,0); default=(0,0)
def S(p=z,q=z,v=default,state=0):return Source(p,q,v,state)
examples=[('scalar',[S(),S(one)],0),('jet',[S(),S((0,1,0))],1),('nonlinear',[S(),S(q=one)],2),('metric',[S(),S(v=(1,0))],3),('topology',[S(v=(0,-1)),S(v=(0,1)),S(one,v=(-1,1))],4),('quantum',[S(state=0),S(state=1)],5)]
res={}
for name,rows,k in examples:
    m=Model(rows,0);a=[m.key(0,j) for j in range(6)];b=[m.key(1,j) for j in range(6)];assert next(j for j in range(6) if a[j]!=b[j])==k
    order=Model(rows,0).sort();res[name]={'first_distinction':k,'keys_0_1':[a,b],'order':order}
assert res['topology']['order']==[1,0,2] # global component changes coordinate order
# Condition-dependent inversion, same inputs and known common condition.
rows=[S((0,1,0)),S((0,-1,0))];assert onl_sort(rows,-1)==[0,1] and onl_sort(rows,1)==[1,0]
# Full-key ties retain original identity; source balance is difference of source sums, not universal conservation law.
rows=[S()]*7;assert onl_sort(rows)==list(range(7))
# Direct comparison when ONLY scalar ranking is desired and all values are unique.
scalar=[]
for n in (128,1024,8192):
    values=list(range(n));random.Random(n).shuffle(values);rows=[S((v,0,0)) for v in values];tim={}
    for name,f in [('plain',lambda:sorted(range(n),key=values.__getitem__)),('onl',lambda:onl_sort(rows,0))]:
        ts=[]
        for _ in range(9):
            t=time.perf_counter_ns();o=f();ts.append((time.perf_counter_ns()-t)/1e6)
        assert [values[i] for i in o]==list(range(n));tim[name]=statistics.median(ts)
    scalar.append({'n':n,'plain_ms':tim['plain'],'onl_ms':tim['onl'],'onl_overhead':tim['onl']/tim['plain']})
res['scalar_only']=scalar
(P/'additional.json').write_text(json.dumps(res,indent=2)+'\n');print(json.dumps(scalar,indent=2))
