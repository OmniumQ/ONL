import math,csv,time,itertools,json
from pathlib import Path
import numpy as np
from scipy.integrate import solve_ivp
from scipy.linalg import svdvals
from scipy.special import gammainc
import networkx as nx
import r2_model as m
D=Path(__file__).parent; N=3; b=3; L=m.L

def dump(name,rows):
    with (D/name).open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
def tail(a,j):return math.exp(a)*float(gammainc(j,a)) if j else math.exp(a)
def bound(k,T,c):return math.exp(L*T)*tail(c*T,k//b+1)
def dim(k):return (N**(k+1)-1)//(N-1)
def integrate(k,T,freq):
    guard=m.basis('full',N,k+2); I=m.ids(guard,N,k); w=[guard[i] for i in I]
    A,Ac,As,B,C=[m.sub(a,I) for a in m.ops('full',guard)]
    en=np.array([sum(i+1 for i in q) for q in w]); v=np.zeros(len(w),complex);v[0]=1.
    def fun(t,z):
        d=en*z+A@z+np.cos(m.omega*t)*(Ac@z)+np.sin(m.omega*t)*(As@z)+m.g*abs(z)**2/(1+np.abs(z)**2)*z
        if freq:d+=np.cos(freq*t)*(B@z)+np.sin(freq*t)*(C@z)
        return -1j*d
    sol=solve_ivp(fun,(0,T),v,t_eval=np.linspace(0,T,9),rtol=2e-11,atol=2e-13,method='DOP853',max_step=min(.025,.7/freq) if freq else .025)
    assert sol.success
    return sol.y,sol.nfev

def tt_round_dense(v,p,eta):
    if p<2:return v.copy(),1,len(v),0.
    a=[];r=1;z=v.copy();er2=0.;local=eta**2/(p-1)
    for i in range(p-1):
        u,s,vh=np.linalg.svd(z.reshape(r*N,-1),full_matrices=False)
        tails=np.r_[np.cumsum(s[::-1]**2)[::-1],0.]
        q=next(j for j in range(1,len(s)+1) if tails[j]<=local)
        er2+=tails[q];a.append(u[:,:q].reshape(r,N,q));r=q;z=s[:q,None]*vh[:q]
    a.append(z.reshape(r,N,1));re=a[0][0,:,:]
    for core in a[1:]:re=np.tensordot(re,core,axes=1)
    return re.reshape(-1),max(core.shape[2] for core in a),sum(core.size for core in a),math.sqrt(er2)

def main_dynamics():
    rows=[];ranks=[];ap=[]
    for T,freq in ((.4,0),(.4,320),(1.2,0)):
        c=m.C0+(m.M1 if freq else 0.); ref,fe=integrate(8,T,freq)
        for k in range(0,8):
            y,ye=integrate(k,T,freq); pad=np.pad(y,((0,len(ref)-len(y)),(0,0)))
            errs=np.linalg.norm(ref-pad,axis=0); tails=np.linalg.norm(ref[dim(k):],axis=0)
            bd=bound(k,T,c); maxerr=float(max(errs)); maxnorm=float(max(abs(np.linalg.norm(y,axis=0)-1)))
            assert maxerr<=bd+1e-9 and max(tails)<=tail(c*T,k//b+1)+1e-9
            rows.append(dict(T=T,freq=freq,k=k,dimension=dim(k),coupling_bound=c,integrated_strength=c*T,dyson_order=k//b+1,final_error=float(errs[-1]),max_sample_error=maxerr,tail_final=float(tails[-1]),degree_certificate=bd,norm_error=maxnorm,nfev=ye,reference_nfev=fe))
        for ti in (2,4,8):
            for eta in (1e-3,1e-5,1e-7):
                peak=1;storage=0;err2=0.;cert2=0.;sector=[]
                for p in range(9):
                    v=ref[(dim(p-1) if p else 0):dim(p),ti]
                    re,r,s,e=tt_round_dense(v,p,eta/3)
                    peak=max(peak,r);storage+=s;err2+=np.linalg.norm(re-v)**2;cert2+=e**2;sector.append(r)
                err=math.sqrt(err2);cert=math.sqrt(cert2)
                assert err<=eta+1e-10 and err<=cert+1e-10
                ranks.append(dict(T=T,freq=freq,t=T*ti/8,eta=eta,rank=peak,storage=storage,dense_dimension=dim(8),error=err,certificate=cert,sector_ranks=';'.join(map(str,sector))))
        for eta in (1e-2,1e-4,1e-6,1e-9,1e-12):
            j=1
            while math.exp(L*T)*tail(c*T,j)>eta:j+=1
            k=b*(j-1)
            ap.append(dict(T=T,freq=freq,eta=eta,m=j,k=k,rank_upper=str(N**(k//2)),dimension_upper=str(dim(k)),certificate=bound(k,T,c)))
        print('dynamics',T,freq,'c',c,'end k2..7',[(r['k'],r['final_error'],r['degree_certificate']) for r in rows[-6:]],flush=True)
    dump('degree_dynamics.csv',rows);dump('tt_rank.csv',ranks);dump('a_priori.csv',ap)
    return rows,ranks,ap

def binary_rank(rows):
    piv={}
    for x in rows:
        while x:
            j=x.bit_length()-1
            if j in piv:x^=piv[j]
            else:piv[j]=x;break
    return len(piv)
def cutrank(G,A):
    A=set(A);B=set(G)-A;mask=sum(1<<j for j in B)
    return binary_rank([sum(1<<j for j in G[i])&mask for i in A])
def graphstate_svd(G,A):
    A=sorted(A);B=sorted(set(G)-set(A));n=len(G)
    z=np.arange(1<<n,dtype=np.uint64);par=np.zeros(len(z),dtype=np.uint64)
    for i,j in G.edges:par^=((z>>i)&1)*((z>>j)&1)
    v=(1-2*par.astype(float))/math.sqrt(1<<n);mat=v.reshape([2]*n).transpose([n-1-i for i in A+B]).reshape(1<<len(A),-1)
    s=svdvals(mat);r=cutrank(G,A);theo=2**r
    e=float(max(abs(s[:theo]-1/math.sqrt(theo))));assert e<1e-11 and np.linalg.norm(s[theo:])<1e-11
    return theo,e

def main_graphs():
    out=[];cuts=[];tests=[];edges=[]
    for n in (8,12,16,18):
        G=nx.random_regular_graph(3,n,seed=20261206+n);G=nx.convert_node_labels_to_integers(G,ordering='sorted')
        for u,v in sorted(G.edges()):edges.append(dict(n=n,u=u,v=v))
        hist={};mn=n;mx=-1;best=None;worst=None;min_cross=99999
        for A in itertools.combinations(range(n),n//2):
            r=cutrank(G,A);hist[r]=hist.get(r,0)+1
            min_cross=min(min_cross,nx.cut_size(G,A))
            if r<mn:mn=r;best=A
            if r>mx:mx=r;worst=A
        for r,c in sorted(hist.items()):cuts.append(dict(n=n,binary_rank=r,schmidt_rank=2**r,count=c))
        if n<=12:
            for label,A in [('min',best),('max',worst),('natural',tuple(range(n//2)))]:
                r,e=graphstate_svd(G,A);tests.append(dict(n=n,cut=label,rank=r,singular_error=e))
        out.append(dict(n=n,edges=G.number_of_edges(),balanced_cuts=sum(hist.values()),min_binary_rank=mn,max_binary_rank=mx,min_TT_middle_rank=2**mn,max_TT_middle_rank=2**mx,min_cross_edges=min_cross,best_cut=';'.join(map(str,best)),worst_cut=';'.join(map(str,worst))))
    dump('graph_cuts.csv',out);dump('graph_histogram.csv',cuts);dump('graph_svd_checks.csv',tests);dump('graph_edges.csv',edges)
    print('graph cuts',out,flush=True)
    bell=[]
    for q in (2,4,8,16,32,64):
        bell.append(dict(q=q,degree=2*q,blocked_rank=str(2**q),interleaved_max_rank=2,min_block_rank_at_eta_0_1=str((99*2**q+99)//100)))
    dump('bell_order.csv',bell)
    return out,tests
if __name__=='__main__':
    start=time.perf_counter();rows,ranks,a=main_dynamics();graphs,tests=main_graphs()
    summary=dict(degree_tests=len(rows),tt_tests=len(ranks),a_priori_examples=len(a),balanced_cuts=sum(x['balanced_cuts'] for x in graphs),graph_svd_checks=len(tests),elapsed_s=time.perf_counter()-start)
    (D/'summary.json').write_text(json.dumps(summary,indent=2));print(summary,flush=True)
