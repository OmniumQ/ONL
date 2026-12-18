from integrate import *
import pandas as pd
from fractions import Fraction as F
from itertools import product
# finite-dimensional conservative Lipschitz estimate in physical coordinates, fixed recorded source schedule
# see original certificate.py; use a looser full vector-field Lipschitz bound rather than one-sided constant.
def bounds(S,Rmax=2.):
    dp=(2*np.pi/R.T)*.1*np.sinh(.75)/2;dmax=(2*np.pi/R.T)*(np.cosh(.75)-1)/2+.12
    H=S.ar*(dmax+1.2);LH=S.ar*2*(dp+.2+1.2*.65);Ht=S.ar*7*1.2
    if S.af:
        A,Ac,As,B,C=[np.linalg.norm(v.toarray(),2) for v in S.f.ops]
        H+=S.af*(max(S.f.en)+1.2*A+Ac+As+B+C+dmax+.18);LH+=S.af*2*(.2*A+.65*(Ac+As+.18)+dp);Ht+=S.af*(7*(Ac+As+.18)+S.om*(B+C))
    H+=.25+abs(S.g)*np.linalg.norm(R.E+R.R,2)+abs(S.lam);LH+=.5
    deg=np.zeros(S.nodes)
    for u,v in S.edges:deg[u]+=1;deg[v]+=1
    d2=2*max(deg,default=0.);H+=S.k*(1+abs(S.g))*d2*(1+.5*Rmax**2)
    # 2R factor is deliberately loose: edge difference norm <=sqrt(2)R, derivative <=sqrt(2).
    LH+=S.k*(1+abs(S.g))*d2*Rmax
    return H,H+Rmax*LH,Ht
rows=[]
for row in pd.read_csv(P/'results.csv').query("mode=='R02_coupled'").itertuples():
    S=System(row.p,row.K,row.k,.12 if row.p else 0.,.2 if row.p else 0.,af=int(row.p>0),lam=.35);x=S.init(row.eps,extended=row.p>0)
    data=np.load(P/f'SR_K{row.K}_p{row.p}_eps{row.eps}_R02_coupled.npz',allow_pickle=False);ledger=data['ledger'];schedule=data['source_schedule'];h=R.T/len(ledger);H,L,Ht=bounds(S);D=J=0.
    for j,((b,a1,a2),s) in enumerate(zip(ledger,schedule)):
        S.s=s;z=b+a1+a2;assert max(norm(x),norm(z),norm(b))<2;v=(z-x)/h;mid=(z+x)/2;res=norm(v-S.rhs((j+.5)*h,mid));D+=h*res+h*h/4*(L*norm(v)+2*Ht);J+=norm(a1)+norm(a2);x=b
    bound=np.exp(L*R.T)*(D+J);assert row.error_vs_reference<=bound+1e-9;rows.append(dict(K=row.K,p=row.p,eps=row.eps,H=H,L=L,Ht=Ht,defect_upper=D,jumps=J,bound=bound,measured=row.error_vs_reference,pass_tol=int(bound<=.001)))
write('certificate_conditional.csv',rows)
# Exact chart transport and R02 labels in the original UCM Clifford algebra.
I=R.I.astype(complex);one,X,Z,nu=I[0],I[1],I[2],I[4];Y=1j*I[3]
ns=[-3,-2,-1,0,0,0,1,2,3];bs=[-1,-1,-1,-1,1,1,1,1,1];dirs=[-X,-Z,-Z,-Z,Y,Z,Z,Z,X]
models={'standard':[n*one for n in ns],'quantum':[n*one+e if n else 0*one for n,e in zip(ns,dirs)],'ONL_dual':[n*one+b*nu for n,b in zip(ns,bs)],'OMNL_split':[n*one+b*Z for n,b in zip(ns,bs)],'OONL':[n*one+e for n,e in zip(ns,dirs)],'quantum_matched':[n*one+e for n,e in zip(ns,dirs)],'ONL_tau_minus1':[n*one+b*I[3] for n,b in zip(ns,bs)]}
# Three exact rational source charts; distinct labels at the same centre retained independently.
for o,h in [(F(10),F(2)),(F(-7,3),F(3,5)),(F(1,7),F(9,8))]:
    for n in ns:assert (o+h*n-o)/h==n
rows=[];cells=[]
for name,arr in models.items():
    inv=[]
    for b in arr:
        B=R.left(b);inv.append(np.linalg.solve(B,one) if np.linalg.matrix_rank(B)==8 else None)
    res=0.;defined=undefined=noncomm=0
    for i,j in product(range(9),repeat=2):
        a,b=arr[i],arr[j];ab=R.mul(a,b);noncomm+=int(norm(ab-R.mul(b,a))>1e-12)
        for op,z in [('add',a+b),('subtract',a-b),('multiply',ab),('divide',None if inv[j] is None else R.mul(a,inv[j]))]:
            if z is None:undefined+=1;resid=None
            else:
                defined+=1
                if op=='add':resid=norm(z-b-a)
                elif op=='subtract':resid=norm(z+b-a)
                elif op=='multiply':resid=norm(R.left(a)@b-z)
                else:resid=norm(R.mul(z,b)-a)
                res=max(res,resid)
            cells.append(dict(model=name,i=i,j=j,op=op,defined=int(z is not None),residual=resid,coefficients='' if z is None else ';'.join(str(v) for v in z)))
    rows.append(dict(model=name,defined=defined,undefined=undefined,noncommuting_pairs=noncomm,max_residual=res))
write('algebra_checks.csv',rows);write('algebra_cells.csv',cells)
print(pd.DataFrame(rows).to_string(index=False));print(pd.read_csv(P/'certificate_conditional.csv').to_string(index=False))
