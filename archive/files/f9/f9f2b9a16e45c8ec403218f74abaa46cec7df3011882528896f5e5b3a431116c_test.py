import itertools as it, json, math, sqlite3
from pathlib import Path
P=Path(__file__).parent
U=frozenset(range(-2,3)); sets=[frozenset(x for i,x in enumerate(sorted(U)) if n>>i&1) for n in range(32)]
models=('ONL','OMNL','OONL'); dims=(1,2,3,4,5,8)
# One common origin Omega; positions are local displacements, not the source itself.
# -0 and +0 share position but have different direction tags.
def states(m,x,d,c):
    signs=(-1,1) if x==0 else ((-1,) if x<0 else (1,))
    if m=='ONL': return [(s,0,0) for s in signs]
    if m=='OMNL': return [(s,s,0) for s in signs] # upper sign distinct from value sign
    return [(s,t,i) for s in signs for t in (-1,1) for i in range(d)]
def direction(m,a,b,d,c):
    s,t,i=a; r,u,j=b
    if m=='ONL': return (1 if c!=1 else -1)*s*r
    if m=='OMNL': return s*r+(1 if c!=1 else -1)*2*t*u
    # Signed internal directions on all sampled axes; condition rotates relative alignment.
    return s*r+(2 if i==(j+c)%d else 0)*t*u
# Candidate source rule, not derived from ontology: geometry + signed interaction threshold.
# Direct local emission depends on input cardinalities and condition, even for empty input.
def table(m,d,c,neutral=False):
    out={}
    for a,b in it.product(U,repeat=2):
        g=set()
        for v,w in it.product(states(m,a,d,c),states(m,b,d,c)):
            score=0 if neutral else direction(m,v,w,d,c)
            # Manhattan local displacement along source line; signed interaction changes reach.
            if abs(a-b)<=1+c+score:
                g.update(x for x in U if min(a,b)<=x<=max(a,b))
        out[a,b]=frozenset(g)
    return out
def run(A,B,c,T,op):
    if op=='complement': B=frozenset() # unary operation
    base={'union':A|B,'intersection':A&B,'difference':A-B,'xor':A^B,'complement':U-A}[op]
    if op=='intersection':
        g=frozenset().union(*(T[a,b] for a in A for b in B))
    else:
        g=frozenset().union(*(T[a,b] for a in base for b in base))
    # conditional local source emission; source is not identified with this element
    emission=frozenset({(sum(A)+sum(B)+c)%5-2}) if (len(A)+len(B)+c)%3==0 else frozenset()
    return base,base|g|emission
ops=('union','intersection','difference','xor','complement')
res={}
for m in models:
    s={k:0 for k in ('scenarios','checks','same','different','direction_effect','empty_intersection','empty_generated','both_empty_generated','nonmonotone','feedback_changed','gain_loss','same_cardinality_changed','commutative_intersection')}
    per={o:{'same':0,'different':0,'direction_effect':0} for o in ops}; examples={}; bydim={}
    for d in dims:
        tables=[table(m,d,c) for c in range(3)]; neutral=[table(m,d,c,True) for c in range(3)]
        dd=0
        for c,A,B in it.product(range(3),sets,sets):
            s['scenarios']+=1
            for op in ops:
                base,R=run(A,B,c,tables[c],op); _,N=run(A,B,c,neutral[c],op)
                # independent bitmask baseline
                a=sum(1<<(x+2) for x in A); b=sum(1<<(x+2) for x in B)
                mask={'union':a|b,'intersection':a&b,'difference':a&~b,'xor':a^b,'complement':31&~a}[op]
                assert base==sets[mask] and base<=R<=U; s['checks']+=1
                key='same' if R==base else 'different'; s[key]+=1;per[op][key]+=1
                s['direction_effect']+=R!=N;per[op]['direction_effect']+=R!=N;dd+=R!=N
                if R!=N and 'direction' not in examples: examples['direction']=[d,c,op,sorted(A),sorted(B),sorted(R),sorted(N)]
                if op!='intersection':continue
                s['empty_intersection']+=not base;s['empty_generated']+=not base and bool(R);s['both_empty_generated']+=not A and not B and bool(R)
                # condition updates from observed result; synchronous result evaluated before update
                nc=(c+len(R)+len(R-base))%3; _,R2=run(A,B,nc,tables[nc],op)
                s['feedback_changed']+=R2!=R;s['gain_loss']+=bool(R2-R) and bool(R-R2);s['same_cardinality_changed']+=R2!=R and len(R2)==len(R)
                if R2!=R and 'feedback' not in examples: examples['feedback']=[d,c,nc,sorted(A),sorted(B),sorted(R),sorted(R2)]
                _,rev=run(B,A,c,tables[c],op);s['commutative_intersection']+=R==rev
                for x in U-A:
                    _,Z=run(A|{x},B,c,tables[c],op)
                    s['nonmonotone']+=not R<=Z
        bydim[d]=dd
    res[m]={'counts':s,'operations':per,'direction_effect_by_dimension':bydim,'examples':examples}
# Independent classical NULL semantics, conditional candidate inference based on possible values.
con=sqlite3.connect(':memory:'); sql=con.execute('select NULL=0,NULL=NULL,NULL IS NULL,0 IS NULL').fetchone();assert sql==(None,None,1,0)
assert float('nan')!=float('nan') and None!=0
# Missing value candidate set: zero comparison true iff singleton zero, false iff excludes zero, else unknown.
nullcounts={'true':0,'false':0,'unknown':0,'inconsistent':0}
for A in sets:
    k='inconsistent' if not A else 'true' if A=={0} else 'false' if 0 not in A else 'unknown';nullcounts[k]+=1
# Every finite prefix has finite-support extension by zero and infinite-support extension by ones.
prefix=0
for n in range(1,13):
 for bits in it.product((0,1),repeat=n):
    assert tuple((*bits,0,0)[:n])==tuple((*bits,1,1)[:n])==bits;prefix+=1
geometry={}
for m in models:
    g={'samples':0,'positive_metric':0,'opposite_direction_changes':0,'nonorthogonal':0}
    for d,c in it.product(dims,range(3)):
        # metric I+vv^T, v components depend on condition; source-relative signed unit vectors
        v=[(i+c)%3-1 for i in range(d)]
        for i,j in it.product(range(d),repeat=2):
            gij=int(i==j)+v[i]*v[j]
            for s,t in it.product((-1,1),repeat=2):
                # signed-zero states use directions as tangent labels, not separate positions
                if m=='ONL' and i!=j: continue
                # OMNL upper orientation changes relative coupling in condition 1
                u=t*(-1 if m=='OMNL' and c==1 else 1)
                dot=s*u*gij
                norm_i=1+v[i]**2; norm_j=1+v[j]**2
                assert norm_i>0 and norm_j>0 and dot*dot<=norm_i*norm_j
                g['samples']+=1;g['positive_metric']+=1
                g['opposite_direction_changes']+=dot!=-dot
                g['nonorthogonal']+=i!=j and dot!=0
    geometry[m]=g
out={'geometry':geometry,'models':res,'sql':sql,'null_candidate_sets':nullcounts,'prefix_witnesses':prefix,'dimensions':dims,'limitations':'Finite candidate only. 8D is not infinity. Direction rule and emission chosen by assistant. No general source law, actual physical simultaneity, or novel theorem established.'}
(P/'results.json').write_text(json.dumps(out,indent=2));print(json.dumps(out,indent=2))
