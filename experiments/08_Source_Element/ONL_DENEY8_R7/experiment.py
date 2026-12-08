import itertools as it, json, csv
from pathlib import Path
import numpy as np
from scipy.linalg import eigh
D=Path(__file__).parent
# Effective neutral atomic/antiatomic labels; no binding dynamics. Dimensionless test units.
e=np.array([0,2,5,8]); bary=np.array([0,1,4,7]); lep=np.array([0,1,2,3]); neutron=bary-lep

def build(E):
    labels=[(E-int(e[n]+e[a]+h+g),n,a,h,g) for n,a,h,g in it.product(range(4),range(4),range(2),range(3)) if e[n]+e[a]+h+g<=E and (n+a==0 or g>0)]
    arr=np.array(labels); s,n,a,h,g=arr.T; B=bary[n]-bary[a]; L=lep[n]-lep[a]; Q=np.zeros_like(B)
    # X proposes all single- or double-label changes from no matter. Mask exact charges.
    N=len(labels); X0=np.zeros((N,N),dtype=np.int64); Y=X0.copy(); J=X0.copy()
    for i,j in it.combinations(range(N),2):
        si,ni,ai,hi,gi=labels[i]; sj,nj,aj,hj,gj=labels[j]
        if hi==hj and ((gi==gj and gi>0) or {gi,gj}=={0,1}) and ((ni==ai==0) != (nj==aj==0)): X0[i,j]=X0[j,i]=1
        if ni==nj and ai==aj and gi==gj and hi!=hj:Y[i,j]=Y[j,i]=1
        if ni==nj and ai==aj and hi==hj and abs(gi-gj)==1:J[i,j]=J[j,i]=1
    mask=(B[:,None]==B)&(L[:,None]==L)&(Q[:,None]==Q)
    X=X0*mask
    portal=X@X@np.diag(h) # X preserves h; symmetric
    assert np.array_equal(portal,portal.T)
    observables={'source':s,'matter':e[n]+e[a],'field':h,'geometry_energy':g,'B':B,'L':L,'charge':Q,'protons':lep[n],'neutrons':neutron[n],'electrons':lep[n],'antiprotons':lep[a],'antineutrons':neutron[a],'positrons':lep[a],'geometry_present':(g>0).astype(int),'matter_present':(n+a>0).astype(int),'vacuum_geometry':((n+a==0)&(g>0)).astype(int),'K4':(g==2).astype(int),'zero':(arr==0).all(1).astype(int),'source_only':((s>0)&(n+a+h+g==0)).astype(int)}
    assert np.all(s+e[n]+e[a]+h+g==E)
    return labels,observables,X0,X,Y,J,portal

def reachable(A,i):
    S={i}; todo=[i]
    while todo:
        j=todo.pop()
        for k in np.flatnonzero(A[j]):
            if k not in S:S.add(int(k));todo.append(int(k))
    return np.array(sorted(S))

def save(name,rows):
    with open(D/name,'w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)

rows=[]; trace=[]; exact_checks=0; excluded=[]
t=np.linspace(0,12,121)
for E in [0,4,5,10,11,16,17,20]:
    labels,o,X0,X,Y,J,P=build(E); N=len(labels); i=labels.index((E,0,0,0,0)); x=np.eye(N)[:,i]
    excluded.append(dict(E=E,dimension=N,proposed_edges=int(np.count_nonzero(X0)//2),allowed_edges=int(np.count_nonzero(X)//2),source_allowed_targets=int(np.count_nonzero(X[i])),source_forbidden_targets=int(np.count_nonzero(X0[i]-X[i]))))
    for eta,lam in it.product([0,1],[0,2]):
        # Fully linear Hermitian quantum dynamics, operator-product portal; no nonlinear fundamental state law.
        K=X+eta*(Y+J)+lam*P
        scale=1+int(np.max(np.abs(K).sum(axis=1)))
        Hnum=E*scale*np.eye(N,dtype=np.int64)+K # H=Hnum/scale
        for a in [Hnum-Hnum.T,*[Hnum*o[k][None,:]-o[k][:,None]*Hnum for k in ['B','L','charge']]]:
            assert not np.any(a); exact_checks+=1
        if E==0:assert not np.any(Hnum)
        else:assert E*scale>np.max(np.abs(K).sum(axis=1)) # positive by row bound
        exact_checks+=1
        R=reachable(K,i); mask=np.ones(N,dtype=bool);mask[R]=False
        assert not np.any(Hnum[np.ix_(R,np.flatnonzero(mask))]);exact_checks+=1
        H=Hnum/scale; ev,V=eigh(H); evr,Vr=eigh(H[np.ix_(R,R)]); xr=x[R]; c=Vr.T@xr
        # Compare full and reachability-reduced dynamics, no eigenvector assumption about degeneracy.
        full=V@((V.T@x)[:,None]*np.exp(-1j*ev[:,None]*t)); red=Vr@(c[:,None]*np.exp(-1j*evr[:,None]*t)); F=np.zeros_like(full);F[R]=red
        p=abs(full)**2; exp={k:v@p for k,v in o.items()}; eng=np.einsum('it,ij,jt->t',full.conj(),H,full).real
        # Dynamic source selection with exact spectral tail identity; group repeated eigenvalues.
        groups=[]
        for j,v in enumerate(evr):
            if not groups or abs(v-evr[groups[-1][0]])>1e-10:groups.append([j])
            else:groups[-1].append(j)
        w=np.array([sum(abs(c[g])**2) for g in groups]); order=np.argsort(-w); keep=[]; tail=1.
        for j in order:
            if tail<=.02**2:break
            keep.extend(groups[j]);tail-=w[j]
        ca=np.zeros_like(c);ca[keep]=c[keep]; delta=np.linalg.norm(c-ca);ca/=np.linalg.norm(ca)
        appr=Vr@(ca[:,None]*np.exp(-1j*evr[:,None]*t)); pa=abs(appr)**2
        q=exp['geometry_present']; k=exp['K4']; qa=o['geometry_present'][R]@pa; ka=o['K4'][R]@pa
        valid=q>1e-10; va=qa>1e-10; joint=valid&va
        f=np.divide(k,q,out=np.full_like(q,np.nan),where=valid); fa=np.divide(ka,qa,out=np.full_like(qa,np.nan),where=va)
        lo=np.maximum(0,fa-np.divide(delta,qa,out=np.full_like(qa,np.inf),where=va)); hi=np.minimum(1,fa+np.divide(delta,qa,out=np.full_like(qa,np.inf),where=va));
        assert np.all(abs(f[joint]-fa[joint])<=delta/qa[joint]+1e-10)
        cert=joint&((hi<1/np.sqrt(2))|(lo>=1/np.sqrt(2)))
        assert np.all((f[cert]>=1/np.sqrt(2))==(fa[cert]>=1/np.sqrt(2)))
        # conditional geometry/field covariance and quantum commutator (integer matrix).
        comm=K*o['K4'][None,:]-o['K4'][:,None]*K
        cov=(o['K4']*o['field'])@p-k*exp['field']
        # formal ONL first-order algebra (dual numbers): Duhamel exact derivative via block exponential.
        from scipy.linalg import expm
        Hr=H[np.ix_(R,R)]; dHr=P[np.ix_(R,R)]/scale # derivative with fixed normalization scale, not discrete scale changes
        z=np.zeros_like(Hr); bmat=np.block([[Hr,dHr],[z,Hr]]); tau=1.; U=expm(-1j*tau*bmat); deriv=U[:len(R),len(R):]@xr
        eps=1e-5; fd=(expm(-1j*tau*(Hr+eps*dHr))@xr-expm(-1j*tau*(Hr-eps*dHr))@xr)/(2*eps)
        sens=np.linalg.norm(deriv-fd)
        row=dict(E=E,eta=eta,portal=lam,full=N,reachable=len(R),spectral_groups=len(groups),selected=len(set(j for j,gp in enumerate(groups) if any(k in keep for k in gp))),tail=delta,max_reduction_error=np.max(np.linalg.norm(full-F,axis=0)),norm_error=np.max(abs(p.sum(0)-1)),energy_error=np.max(abs(eng-E)),budget_error=np.max(abs(exp['source']+exp['matter']+exp['field']+exp['geometry_energy']-E)),charge_error=max(np.max(abs(exp[k])) for k in ['B','L','charge']),zero_probability_max=exp['zero'].max(),matter_probability_max=exp['matter_present'].max(),vacuum_geometry_max=exp['vacuum_geometry'].max(),K4_max=k.max(),field_range=np.ptp(exp['field']),cov_max=np.max(abs(cov)),geometry_commutator_frobenius=np.linalg.norm(comm)/scale,valid_geometry=int(valid.sum()),certified_geometry=int(cert.sum()),non_euclidean=int(np.sum(f[valid]<1/np.sqrt(2))),sensitivity_error=sens,sensitivity_norm=np.linalg.norm(deriv),max_p1=p[[j for j,l in enumerate(labels) if l[1]==l[2]==1]].sum(0).max(),max_p2=p[[j for j,l in enumerate(labels) if l[1]==l[2]==2]].sum(0).max(),max_p3=p[[j for j,l in enumerate(labels) if l[1]==l[2]==3]].sum(0).max())
        assert row['max_reduction_error']<1e-10 and row['energy_error']<1e-10 and row['budget_error']<1e-10 and row['norm_error']<1e-10 and delta<=.02+1e-10 and sens<1e-7
        if E>0:assert row['zero_probability_max']==0
        else:assert row['zero_probability_max']>1-1e-12 and row['matter_probability_max']==0
        rows.append(row)
        for j,tt in enumerate(t):trace.append(dict(E=E,eta=eta,portal=lam,s=tt,**{k:float(v[j]) for k,v in exp.items()},p_geometry=float(f[j]),p_approx=float(fa[j]),geometry_certified=int(cert[j]),covariance=float(cov[j])))
save('results.csv',rows);save('traces.csv',trace);save('conservation_masks.csv',excluded)
summary=dict(cases=len(rows),samples=len(trace),exact_checks=exact_checks,full_total=sum(r['full'] for r in rows),reachable_total=sum(r['reachable'] for r in rows),spectral_total=sum(r['spectral_groups'] for r in rows),selected_total=sum(r['selected'] for r in rows),geometry_valid=sum(r['valid_geometry'] for r in rows),geometry_certified=sum(r['certified_geometry'] for r in rows),non_euclidean=sum(r['non_euclidean'] for r in rows),**{k:max(r[k] for r in rows) for k in ['max_reduction_error','norm_error','energy_error','budget_error','charge_error','tail','sensitivity_error','sensitivity_norm','matter_probability_max','vacuum_geometry_max','K4_max','cov_max','max_p1','max_p2','max_p3']})
(D/'summary.json').write_text(json.dumps(summary,indent=2,default=lambda x:x.item()));print((D/'summary.json').read_text());print(excluded)
