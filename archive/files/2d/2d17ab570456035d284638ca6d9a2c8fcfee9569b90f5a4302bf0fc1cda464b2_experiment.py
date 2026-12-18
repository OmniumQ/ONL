from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import product
import csv, json, pathlib
P=pathlib.Path(__file__).parent
# Typed exact rings: no numerical rounding, no cross-type equality.
class Ring:
    def __init__(self,name,dim,units,seed,kind='scalar',mod=None):
        self.name,self.dim,self.units,self.seed,self.kind,self.mod=name,dim,units,seed,kind,mod
    def norm(self,x): return tuple(v%self.mod for v in x) if self.mod else tuple(x)
    def add(self,x,y): return self.norm(a+b for a,b in zip(x,y))
    def mul(self,x,y):
        if self.dim==1: return self.norm((x[0]*y[0],))
        if self.dim==2:
            a,b=x;c,d=y; tau=2 if self.kind=='sqrt2' else -1
            return (a*c+tau*b*d,a*d+b*c)
        a,b,c,d=x;e,f,g,h=y
        return (a*e-b*f-c*g-d*h,a*f+b*e+c*h-d*g,a*g-b*h+c*e+d*f,a*h+b*g-c*f+d*e)
    def step(self,state,b):
        x,c=state;u=self.units[c]
        y=(self.add(x,u) if b==0 else self.mul(u,x) if b==1 else self.add(self.mul(x,x),u))
        # Feedback uses exact numerator, defined before results; not a universal law.
        nc=(c+b+1+sum(int(getattr(v,'numerator',v))%2 for v in x))%3
        return y,nc
rings=[Ring('Z',1,((1,),(2,),(-1,)),(2,)),Ring('Q',1,((F(1,2),),(F(1,3),),(F(-1,2),)),(F(1,2),)),Ring('Q(sqrt2)',2,((1,0),(0,1),(-1,0)),(1,1),'sqrt2'),Ring('Z[i]',2,((1,0),(0,1),(0,-1)),(1,1),'complex'),Ring('Quaternion_Z',4,((0,1,0,0),(0,0,1,0),(0,0,0,1)),(1,1,0,0),'quat'),Ring('F17',1,((1,),(2,),(16,)),(2,),mod=17),Ring('F31',1,((1,),(2,),(30,)),(2,),mod=31)]
def proj(d):
    z=Counter()
    for (x,c),n in d.items(): z[x]+=n
    return z
def propagate(r,d):
    z=Counter()
    for s,n in d.items():
        for b in range(3): z[r.step(s,b)]+=n
    return z
def collapse(d):
    g=defaultdict(Counter)
    for (x,c),n in d.items(): g[x][c]+=n
    return Counter({(x,min(cs,key=lambda c:(-cs[c],c))):sum(cs.values()) for x,cs in g.items()})
def tv(a,b):
    assert sum(a.values())==sum(b.values()); return F(sum(abs(a[k]-b[k]) for k in a.keys()|b.keys()),2*sum(a.values()))
rows=[]; checks=0
for r in rings:
  for c0 in range(3):
    start=(r.seed,c0); tree=[start]; exact=Counter(tree); lossy=exact.copy(); enum_ops=dp_ops=0
    for depth in range(1,8):
        enum_ops+=len(tree)*3; dp_ops+=len(exact)*3
        tree=[r.step(s,b) for s in tree for b in range(3)]
        expected=Counter(tree); exact=propagate(r,exact)
        assert expected==exact; checks+=1
        lossy=collapse(propagate(r,lossy))
        a,b=proj(exact),proj(lossy)
        assert sum(a.values())==3**depth==sum(b.values());checks+=1
        rows.append(dict(domain=r.name,initial_condition=c0,depth=depth,paths=3**depth,full_states=len(exact),values=len(a),hidden_collisions=len(exact)-len(a),enum_ops=enum_ops,merged_ops=dp_ops,tv_loss=float(tv(a,b)),missing_values=len(a.keys()-b.keys()),spurious_values=len(b.keys()-a.keys())))
# Exact closed-form illustrative checks on distinct state same value with different futures
witness=[]
for r in rings:
    a=Counter({(r.seed,0):1});b=Counter({(r.seed,1):1})
    d=tv(proj(propagate(r,a)),proj(propagate(r,b)))
    witness.append(dict(domain=r.name,same_value_different_context_tv=float(d)))
# Quaternion ordering, independently check algebra
r=rings[4]; i,j,k=r.units
assert r.mul(i,j)==k and r.mul(j,i)==tuple(-v for v in k);checks+=2
with open(P/'results.csv','w',newline='') as f:
    w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
with open(P/'witnesses.csv','w',newline='') as f:
    w=csv.DictWriter(f,fieldnames=witness[0]);w.writeheader();w.writerows(witness)
final=[v for v in rows if v['depth']==7]
summary=[]
for r in rings:
    z=[v for v in final if v['domain']==r.name];summary.append(dict(domain=r.name,paths=sum(v['paths'] for v in z),full_states=sum(v['full_states'] for v in z),values=sum(v['values'] for v in z),enum_ops=sum(v['enum_ops'] for v in z),merged_ops=sum(v['merged_ops'] for v in z),tv_mean=sum(v['tv_loss'] for v in z)/len(z),missing=sum(v['missing_values'] for v in z),spurious=sum(v['spurious_values'] for v in z)))
result=dict(checks=checks,runs=len(final),depth_rows=len(rows),summary=summary,witnesses=witness)
(P/'summary.json').write_text(json.dumps(result,indent=2))
print(json.dumps(result,indent=2))
# Shared source condition, mutually coupled local source states; synchronous update.
def coupled(r,s,b):
    x,y,c=s
    gx,_=r.step((x,c),b); gy,_=r.step((y,c),(b+1)%3)
    x1=r.add(gx,y); y1=r.add(gy,x)
    nc=(c+b+1+sum(int(getattr(v,'numerator',v))%2 for v in x+y))%3
    return x1,y1,nc
pair=[]
for r in [rings[3],rings[4],rings[5],rings[6]]:
  for c in range(3):
    s=(r.seed,r.units[(c+1)%3],c); tree=[s]; d=Counter(tree); ec=dc=0
    for depth in range(1,7):
        ec+=len(tree)*3;dc+=len(d)*3
        tree=[coupled(r,s,b) for s in tree for b in range(3)]
        z=Counter()
        for s,n in d.items():
            for b in range(3):z[coupled(r,s,b)]+=n
        assert z==Counter(tree);d=z
        joint=Counter(); a=Counter(); b=Counter()
        for (x,y,c1),n in d.items():joint[x,y]+=n;a[x]+=n;b[y]+=n
        N=sum(joint.values())
        # TV(P_XY,P_X P_Y) = 1-sum(min(P_XY,P_X P_Y)).
        tv_ind=1-F(sum(min(n*N,a[x]*b[y]) for (x,y),n in joint.items()),N*N)
        pair.append(dict(domain=r.name,initial_condition=c,depth=depth,paths=N,full_states=len(d),joint_values=len(joint),independent_support=len(a)*len(b),independence_tv=float(tv_ind),enum_ops=ec,merged_ops=dc))
with open(P/'coupled.csv','w',newline='') as f:
    w=csv.DictWriter(f,fieldnames=pair[0]);w.writeheader();w.writerows(pair)
result['coupled_checks']=len(pair);result['coupled_summary']=[]
for r in [rings[3],rings[4],rings[5],rings[6]]:
    z=[v for v in pair if v['depth']==6 and v['domain']==r.name]
    result['coupled_summary'].append(dict(domain=r.name,paths=sum(v['paths'] for v in z),independence_tv_mean=sum(v['independence_tv'] for v in z)/3,enum_ops=sum(v['enum_ops'] for v in z),merged_ops=sum(v['merged_ops'] for v in z),joint_values=sum(v['joint_values'] for v in z),independent_support=sum(v['independent_support'] for v in z)))
(P/'summary.json').write_text(json.dumps(result,indent=2))
print('COUPLED',json.dumps(result['coupled_summary'],indent=2))
print('TOTAL',sum(x['enum_ops'] for x in summary),sum(x['merged_ops'] for x in summary))
