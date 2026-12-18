import itertools as it, json, math, sqlite3
from pathlib import Path
P=Path(__file__).parent
U=frozenset(range(-2,3)); S=[frozenset(x for x in U if n & 1<<(x+2)) for n in range(32)]
models=['ONL','OMNL','OONL','ONNL+']; dims=[1,2,3,4,5,8]; ops=['union','intersection','difference','xor','complement']
# Shared signed directions, including both signed zero labels at the same position.
# Radius 1/2,1,2 samples interior/surface/exterior; direction vectors include diagonals.
def kernel(m,d,c,a,b,neutral=False):
    # Same shared domain for every model; sample all signed axes and two diagonals.
    dirs=[tuple(int(i==j)*s for i in range(d)) for j in range(d) for s in [-1,1]]
    if d>1: dirs += [tuple(s/math.sqrt(d) for i in range(d)) for s in [-1,1]]
    v=[(i+c)%3-1 for i in range(d)]
    # Average over shared direction/radius pairs, not existential maximum.
    # Coupling uses signed projection, nonorthogonal metric, and radial interaction.
    total=0.; count=0
    sa=(a>0)-(a<0); sb=(b>0)-(b<0)
    for u,w in it.product(dirs,repeat=2):
      dot=sum(x*y for x,y in zip(u,w))+sum(x*y for x,y in zip(u,v))*sum(x*y for x,y in zip(w,v))/d
      for r,t in it.product((.5,1.,2.),repeat=2):
        dist2=(a-b)**2+sum((r*x-t*y)**2 for x,y in zip(u,w))+(sum((r*x-t*y)*z for x,y,z in zip(u,w,v)))**2/d
        radial=1/(1+abs(r-t)); common=sa*sb+dot
        # These model-specific readout weights are illustrative, not deduced laws.
        extra={'ONL':0.,'OMNL':(sa*u[0]+sb*w[0])*(1 if c!=1 else -1), 'OONL':dot/(1+r*t),'ONNL+':dot*(r+t)/2}[m]
        score=0 if neutral else common+extra
        total+=1/(1+dist2)* (1+.25*math.tanh(score))*radial; count+=1
    return total/count
# Each condition has same emission rule for all models; no claim of information from nothing.
def table(m,d,c,neutral=False):
 return {(a,b):frozenset(x for x in U if min(a,b)<=x<=max(a,b)) if kernel(m,d,c,a,b,neutral)>[.14,.10,.07][c] else frozenset() for a,b in it.product(U,repeat=2)}
def run(A,B,c,T,o):
 if o=='complement': B=frozenset()
 base={'union':A|B,'intersection':A&B,'difference':A-B,'xor':A^B,'complement':U-A}[o]
 X,Y=(A,B) if o=='intersection' else (base,base)
 g=frozenset().union(*(T[a,b] for a in X for b in Y))
 e=frozenset({(sum(A)+sum(B)+c)%5-2}) if (len(A)+len(B)+c)%3==0 else frozenset()
 return base,base|g|e
out={}
for m in models:
 counts=dict(checks=0,different=0,direction=0,empty=0,empty_generated=0,feedback=0,nonmonotone=0,commutative=0); bydim={}; example=None
 for d in dims:
  T=[table(m,d,c) for c in range(3)]; N=[table(m,d,c,True) for c in range(3)]; dd=0; signature=[]
  for c,A,B in it.product(range(3),S,S):
   for o in ops:
    if o=='complement' and B:continue # no repeated unary cases
    base,R=run(A,B,c,T[c],o); _,Z=run(A,B,c,N[c],o)
    a=sum(1<<(x+2) for x in A);b=sum(1<<(x+2) for x in B); mask={'union':a|b,'intersection':a&b,'difference':a&~b,'xor':a^b,'complement':31&~a}[o]
    assert base==S[mask] and base<=R<=U
    counts['checks']+=1;counts['different']+=R!=base;counts['direction']+=R!=Z;dd+=R!=Z
    signature.append(sum(1<<(x+2) for x in R))
    if R!=Z and example is None:example=[d,c,o,sorted(A),sorted(B),sorted(R),sorted(Z)]
    if o=='intersection':
     counts['empty']+=not base;counts['empty_generated']+=not base and bool(R)
     nc=(c+len(R)+len(R-base))%3; counts['feedback']+=run(A,B,nc,T[nc],o)[1]!=R
     counts['commutative']+=run(B,A,c,T[c],o)[1]==R
     counts['nonmonotone']+=sum(not R<=run(A|{x},B,c,T[c],o)[1] for x in U-A)
  import hashlib
  bydim[d]={'direction':dd,'signature':hashlib.sha256(bytes(signature)).hexdigest(),'active_pairs':[sum(bool(x) for x in t.values()) for t in T]}
 out[m]={'counts':counts,'dimensions':bydim,'example':example}
 print(m,counts,flush=True)
con=sqlite3.connect(':memory:');assert con.execute('select NULL=0,NULL=NULL,NULL IS NULL,0 IS NULL').fetchone()==(None,None,1,0)
null={k:0 for k in ['true','false','unknown','inconsistent']}
for a in S:null['inconsistent' if not a else 'true' if a=={0} else 'false' if 0 not in a else 'unknown']+=1
(P/'results.json').write_text(json.dumps({'models':out,'null':null,'limitations':'Finite quadrature, candidate weights, projected signed zero, no independent upper-state evolution or infinite geometry proof.'},indent=2))
