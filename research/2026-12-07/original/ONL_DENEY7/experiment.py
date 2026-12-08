from fractions import Fraction as F
from collections import defaultdict
from itertools import product
import csv, math
from pathlib import Path
OUT=Path(__file__).resolve().parent
Z=(F(0),)*3

def add(x,y): return tuple(a+b for a,b in zip(x,y))
def mul(c,x): return tuple(c*a for a in x)
def dot(x,y): return sum(a*b for a,b in zip(x,y))
def norm(x): return sum(abs(a) for a in x)
def neg(k): return tuple(-i for i in k)
def wave(k,L): return tuple(F(i)/l for i,l in zip(k,L))
def clean(a): return {k:v for k,v in a.items() if any(v)}
def plus(*ds):
    d=defaultdict(lambda:Z)
    for a in ds:
        for k,v in a.items(): d[k]=add(d[k],v)
    return clean(d)
def scale(a,c): return clean({k:mul(c,v) for k,v in a.items()})
def B(a,b,L):
    # Fourier coefficient is i*a[k] (real odd arrays). -P(u.grad v) -> i*P sum (a_p.q)b_q
    d=defaultdict(lambda:Z)
    for p,v in a.items():
        for q,w in b.items():
            k=add(p,q)
            if k==(0,0,0): continue
            d[k]=add(d[k],mul(dot(v,wave(q,L)),w))
    out={}
    for k,v in d.items():
        q=wave(k,L); out[k]=add(v,mul(-dot(q,v)/dot(q,q),q))
    return clean(out)
def visc(a,nu,L): return clean({k:mul(-nu*dot(wave(k,L),wave(k,L)),v) for k,v in a.items()})
def moment(a,j,L): return sum(norm(v)*norm(wave(k,L))**j for k,v in a.items())
def representative(k): return next(x for x in k if x)!=abs(next(x for x in k if x)) # negative first nonzero

def init(A,L):
    # p dot v=0 by using crossed physical wave vectors; amplitudes rational
    modes=[((1,0,0),(0,1,1),A),((0,1,0),(1,0,-1),A*F(3,4)),((1,1,1),(1,-1,0),A*F(1,2)),((0,0,3),(1,1,0),A*F(1,20))]
    a={}
    for k,v,c in modes:
        q=wave(k,L); v=tuple(map(F,v)); v=add(v,mul(-dot(q,v)/dot(q,q),q)); a[k]=mul(c,v); a[neg(k)]=mul(-c,v)
    return clean(a)

def certificate(a,b,S,T,nu,L):
    bs={k:v for k,v in b.items() if k in S}
    r0=plus(bs,scale(b,-1))
    r1=plus(visc(bs,nu,L),B(a,bs,L),B(bs,a,L))
    r2=B(bs,bs,L)
    g=moment(a,1,L)+T*moment(bs,1,L)
    if T*g>=1: return None
    return (T*moment(r0,0,L)+T*T/2*moment(r1,0,L)+T**3/3*moment(r2,0,L))/(1-T*g)

def run():
    rows=[]; details=[]
    for geom,L in [('cubic',(F(1),)*3),('rectangular',(F(1),F(2),F(3,2)))]:
      for A in [F(1,100),F(1,50),F(1,25)]:
       for nu in [F(1,10),F(1,5)]:
        a=init(A,L); nonlinear=B(a,a,L); b=plus(visc(a,nu,L),nonlinear)
        assert all(dot(wave(k,L),v)==0 for d in [a,b,nonlinear] for k,v in d.items())
        base=set(a); candidates=[k for k in b if k not in base and not representative(k)]
        candidates.sort(key=lambda k:(-norm(b[k]),k))
        assert set(b)<=base|set(candidates)|{neg(k) for k in candidates}
        for T in [F(1,100),F(1,50)]:
         A0,A1=moment(a,0,L),moment(a,1,L); B0,B1,B2=[moment(b,j,L) for j in range(3)]
         # common conservative bound using full b; exact rational
         den=1-T*(A1+T*B1); assert den>0
         C=(T*T/2*(nu*B2+3*(A0*B1+B0*A1))+T**3*B0*B1)/den
         weights=[2*norm(b[k]) for k in candidates]
         total=sum(weights); 
         # two target omission fractions. identical error budgets for ONL and radial shell
         for frac in [F(1,4),F(1,10)]:
          eps=C+T*total*frac/den
          budget=total*frac
          ss=set(base); tail=total; selected=[]
          for k,w in zip(candidates,weights):
            if tail<=budget: break
            tail-=w; selected.append(k); ss|={k,neg(k)}
          cert=(T*tail)/den+C
          assert cert<=eps
          if selected: assert tail+weights[len(selected)-1]>budget
          # best isotropic frequency threshold on candidate pairs, under same certificate
          levels=sorted(set(dot(wave(k,L),wave(k,L)) for k in candidates))
          shell=[]
          for r in [F(-1)]+levels:
            shell=[k for k in candidates if dot(wave(k,L),wave(k,L))<=r]
            if total-sum(2*norm(b[k]) for k in shell)<=budget: break
          exact=certificate(a,b,ss,T,nu,L); assert exact is not None and exact<=cert
          sc=certificate(a,b,base|set(shell)|{neg(k) for k in shell},T,nu,L)
          assert sc is not None and sc<=eps
          full=certificate(a,b,set(a)|set(b),T,nu,L)
          rows.append(dict(geometry=geom,amplitude=float(A),nu=float(nu),T=float(T),omission_fraction=float(frac),initial_pairs=len(base)//2,generated_pairs=len(candidates),onl_pairs=len(selected),shell_pairs=len(shell),full_pairs=len(candidates),epsilon=float(eps),onl_uniform_certificate=float(cert),onl_sharper_certificate=float(exact),shell_sharper_certificate=float(sc),full_sharper_certificate=float(full),nonlinear_l1=float(moment(nonlinear,0,L)),epsilon_exact=str(eps),onl_certificate_exact=str(cert),sharper_exact=str(exact)))
          details.append(dict(geometry=geom,amplitude=str(A),nu=str(nu),T=str(T),fraction=str(frac),selected=repr(selected),shell=repr(shell)))
    for name,data in [('results.csv',rows),('selection.csv',details)]:
        with (OUT/name).open('w',newline='') as f:
            w=csv.DictWriter(f,fieldnames=data[0]);w.writeheader();w.writerows(data)
    print('cases',len(rows),'onl/shell/full new pairs',*[sum(r[x] for r in rows) for x in ['onl_pairs','shell_pairs','full_pairs']]); print('wins/ties',sum(r['onl_pairs']<r['shell_pairs'] for r in rows),sum(r['onl_pairs']==r['shell_pairs'] for r in rows)); print('max cert/eps',max(r['onl_sharper_certificate']/r['epsilon'] for r in rows)); print('example',rows[0]);print('all',[(r['geometry'],r['onl_pairs'],r['shell_pairs'],r['full_pairs']) for r in rows[::4]])
    # genuinely curved S2(R) x S1: Killing flow, Hodge viscosity vs deformation viscosity
    curved=[]
    for R,nu,t in product([1,2],[.1,.2],[1,2,5]):
        curved.append(dict(radius=R,nu=nu,t=t,sectional_curvature=1/R**2,hodge_energy_ratio=math.exp(-4*nu*t/R**2),deformation_energy_ratio=1.0))
    with (OUT/'curved.csv').open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=curved[0]);w.writeheader();w.writerows(curved)
if __name__=='__main__': run()
