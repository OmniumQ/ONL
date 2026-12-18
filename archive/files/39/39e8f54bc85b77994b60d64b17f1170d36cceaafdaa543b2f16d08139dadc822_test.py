import itertools as it, json, math, random, csv
from pathlib import Path
P=Path(__file__).parent
# A source transition is primitive: endpoints and a local condition generate a typed event.
# Finite candidate only, not a universal source law. All events refer to one common source.
# ONL: directed relation; OMNL: layer feedback; OONL: multidirectional angular relations.
def event(a,b,c,model):
    x,l,u=a; y,m,v=b
    # symmetric distance budget; directed phase/condition selected by the source
    dist=abs(x-y)
    if model=='ONL': return dist<=c+1 and (u!=v or x==y)
    if model=='OMNL': return dist+abs(l-m)<=c+1 and (u!=v or l!=m or x==y)
    # four discrete angular directions; circular angular distance
    angle=min((u-v)%4,(v-u)%4)
    return dist+angle<=c+1

def universe(model):
    if model=='ONL': return [(x,0,u) for x in (-1,0,1) for u in (0,1)]
    if model=='OMNL': return [(x,l,u) for x in (-1,0,1) for l in (0,1) for u in (0,1)]
    return [(x,0,u) for x in (-1,0,1) for u in range(4)]

def update(E,c,model):
    # candidate reciprocal feedback: event endpoint structure changes next condition
    return (c+sum(1+abs(a[0]-b[0])+abs(a[1]-b[1])+int(a[2]!=b[2]) for a,b in E))%3

def run(model):
    U=universe(model); rng=random.Random(20261215); n=len(U)
    pairs=list(it.product(range(1<<n),repeat=2)) if n==6 else [(rng.randrange(1<<n),rng.randrange(1<<n)) for _ in range(4096)]
    stats=dict(pairs=len(pairs),conditions=3,checks=0,disjoint_nonempty_source=0,disjoint_pairs=0,source_empty_overlap=0,condition_sensitive_pairs=0,feedback_changed=0,projection_classical_difference=0,trace_checks=0,trace_failures=0,union_checks=0,empty_checks=0)
    for i,j in pairs:
        A={u for k,u in enumerate(U) if i>>k&1}; B={u for k,u in enumerate(U) if j>>k&1}; C=A&B
        es=[]
        for c in range(3):
            E={(a,b) for a in A for b in B if event(a,b,c,model)}; es.append(E)
            # independent adjacency-matrix enumeration and classical set reference
            alt={(U[k],U[q]) for k in range(n) for q in range(n) if (i>>k&1) and (j>>q&1) and event(U[k],U[q],c,model)}
            assert E==alt; stats['checks']+=1
            stats['disjoint_pairs']+=not C; stats['disjoint_nonempty_source']+=not C and bool(E)
            stats['source_empty_overlap']+=bool(C) and not E
            stats['projection_classical_difference']+=({a[0] for a,b in E}&{b[0] for a,b in E}) != ({a[0] for a in A}&{b[0] for b in B})
            c2=update(E,c,model); stats['feedback_changed']+=c2!=c
            # lossless event trace via endpoint index pairs (explicit storage)
            trace=tuple(sorted(U.index(a)*n+U.index(b) for a,b in E)); recovered={(U[z//n],U[z%n]) for z in trace}
            stats['trace_checks']+=1; stats['trace_failures']+=recovered!=E
            X={u for k,u in enumerate(U) if k%2==0}; Y=A-X
            assert E==({(a,b) for a in A&X for b in B if event(a,b,c,model)}|{(a,b) for a in Y for b in B if event(a,b,c,model)})
            stats['union_checks']+=1
            assert not {(a,b) for a in set() for b in B if event(a,b,c,model)}; stats['empty_checks']+=1
        stats['condition_sensitive_pairs']+=es[0]!=es[1] or es[1]!=es[2]
    return stats
R={m:run(m) for m in ('ONL','OMNL','OONL')}
(P/'results.json').write_text(json.dumps(R,indent=2)); print(json.dumps(R,indent=2))
