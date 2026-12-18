import numpy as np, json, time, csv
from pathlib import Path
P=Path(__file__).parent
MODES=['classical','orbit','directed_dual','directed_split','directed_complex','directed_pauli']
SIG=np.array([[[0,1],[1,0]],[[0,-1j],[1j,0]],[[1,0],[0,-1]]],complex)
I=np.eye(2)
def dirs(N):
    j=np.arange(N)+.5; z=1-2*j/N; p=j*np.pi*(3-np.sqrt(5)); r=np.sqrt(1-z*z)
    return np.stack([r*np.cos(p),r*np.sin(p),z],-1)
def rot(d,theta):
    c,s=np.cos(theta),np.sin(theta)
    return np.stack([c*d[:,0]-s*d[:,1],s*d[:,0]+c*d[:,1],d[:,2]],-1)
def inputs(d,t,q,f):
    u=rot(d,2*np.pi*f*t+.3*q); w=rot(d[:,[2,0,1]],2*np.pi*(f+8)*t-.2*q)
    chi=.12*np.sin(2*np.pi*t+.3*q)+.04*u[:,2]
    a=2+.25*u[:,0]+.08*q; b=3+.30*w[:,1]+.06*q
    v=(.65+.1*np.cos(2*np.pi*t))*u; z=(.75+.08*np.sin(2*np.pi*t))*w
    return a,b,v,z,chi
# Return scalar and vector coefficients of the four conditional operations.
# T_chi(A)=A+chi*I, apply operation, T_chi^-1 result.
def calc(mode,a,b,v,w,chi):
    if mode=='classical':
        a=np.full_like(a,2);b=np.full_like(b,3);chi=np.zeros_like(chi)
    x=a+chi;y=b+chi
    if mode in ('classical','orbit'):
        return np.stack([x+y-chi,x-y-chi,x*y-chi,x/y-chi],1)[...,None].astype(complex)
    if mode=='directed_pauli':
        dot=np.sum(v*w,axis=1); cross=1j*np.cross(v,w); den=y*y-np.sum(w*w,axis=1)
        s=np.stack([x+y-chi,x-y-chi,x*y+dot-chi,(x*y-dot)/den-chi],1)
        p=np.stack([v+w,v-w,y[:,None]*v+x[:,None]*w+cross,(y[:,None]*v-x[:,None]*w-cross)/den[:,None]],1)
        return np.concatenate([s[...,None],p],axis=2)
    tau={'directed_dual':0,'directed_split':1,'directed_complex':-1}[mode]
    # signed continuous projection, not two fixed +/- states
    u=v[:,0];z=w[:,0];den=y*y-tau*z*z
    return np.stack([np.stack([x+y-chi,u+z],1),np.stack([x-y-chi,u-z],1),np.stack([x*y+tau*u*z-chi,y*u+x*z],1),np.stack([(x*y-tau*u*z)/den-chi,(y*u-x*z)/den],1)],1).astype(complex)
def matrix(mode,R):
    if mode=='directed_pauli':return R[...,0,None,None]*I+np.einsum('...k,kij->...ij',R[...,1:],SIG)
    if mode.startswith('directed'):
        tau={'directed_dual':0,'directed_split':1,'directed_complex':-1}[mode]; E=np.array([[0,tau],[1,0]])
        return R[...,0,None,None]*I+R[...,1,None,None]*E
    return R[...,0,None,None]*I

def check(mode,a,b,v,w,chi,R):
    if mode=='classical':a=np.full_like(a,2);b=np.full_like(b,3);chi=np.zeros_like(chi)
    if mode=='directed_pauli':A=np.column_stack([a+chi,v]);B=np.column_stack([b+chi,w])
    elif mode.startswith('directed'):A=np.column_stack([a+chi,v[:,0]]);B=np.column_stack([b+chi,w[:,0]])
    else:A=(a+chi)[:,None];B=(b+chi)[:,None]
    A=matrix(mode,A);B=matrix(mode,B);C=chi[:,None,None]*I
    exact=np.stack([A+B-C,A-B-C,A@B-C,A@np.linalg.inv(B)-C],1)
    return float(np.max(np.abs(matrix(mode,R)-exact)))

def run(mode,N,T,f,feedback):
    d=dirs(N);q=0.; acc=np.zeros(4); norms=np.zeros(4);err=0.;changes=0;last=None; history=[]; start=time.perf_counter()
    for k in range(T):
        t=(k+.5)/T;a,b,v,w,chi=inputs(d,t,q,f)
        R=calc(mode,a,b,v,w,chi); m=R[...,0].real.mean(0);acc+=m
        if R.shape[-1]>1:norms+=np.linalg.norm(R[...,1:],axis=-1).mean(0)
        if k%max(1,T//16)==0:err=max(err,check(mode,a,b,v,w,chi,R))
        # same update law; independent trajectories if enabled
        alpha=np.exp(-40/T)
        q=alpha*q+(1-alpha)*np.tanh(m[3]-.67) if feedback else 0.
        sign=np.sign(v[:,0]);changes+=int(np.sum(sign!=last)) if last is not None else 0;last=sign
        history.append([mode,N,T,f,int(feedback),k,q,*m])
    return dict(mode=mode,N=N,T=T,f=f,feedback=feedback,mean=(acc/T).tolist(),internal_norm=(norms/T).tolist(),matrix_error=err,final_q=float(q),direction_changes=changes if mode.startswith('directed') else None,elapsed_s=time.perf_counter()-start),history

def zero_cases():
    # independent centre: realized value q is explicitly supplied by context, not computed from 0 alone
    n=np.array([-3.,-2.,-1.,-.5,0,.5,1,2,3,np.pi,np.sqrt(2)])
    # reference at origin; orbit geometry determines position, not arithmetic identity
    d=dirs(len(n));r=np.abs(n);x=r[:,None]*d
    recovered=np.sign(n)*np.linalg.norm(x,axis=1)
    # inactive zero, activated scalar zero with q=1/2, directed inactive scalar with internal component .5
    examples={}
    for m in MODES[1:]:
        for name,b0,w0 in [('inactive',0.,0.),('activated',.5,0.),('zero_projection',0.,.5)]:
            v=np.array([[.4,0,0]]);w=np.array([[w0,0,0]]);a=np.array([2.]);b=np.array([b0]);chi=np.zeros(1)
            if m=='orbit':den=b0
            elif m=='directed_pauli':den=b0*b0-w0*w0
            else:den=b0*b0-{'directed_dual':0,'directed_split':1,'directed_complex':-1}[m]*w0*w0
            with np.errstate(divide='ignore',invalid='ignore'):
                R=calc(m,a,b,v,w,chi)[0]
            examples[m+'_'+name]={'first_three':[[[float(z.real),float(z.imag)] for z in row] for row in R[:3]],'division':[[float(z.real),float(z.imag)] for z in R[3]] if abs(den)>1e-12 else None}
    return dict(activation_examples=n.tolist(),orbit_recovery_error=float(np.max(np.abs(n-recovered))),examples=examples)

def root_dynamic():
    # 0-labelled root has explicit context-selected scalar value; no free computation from zero.
    d=dirs(128); stats={}
    for m in MODES[1:]:
        total=zero=defined=safe=zdefined=0; sums=np.zeros(4); err=0.; count=0
        for k in range(256):
            t=(k+.5)/256; u=rot(d,2*np.pi*23*t); w=rot(d[:,[2,0,1]],2*np.pi*31*t)
            a=2+.25*u[:,0];v=.65*u
            b=.75*np.sin(2*np.pi*23*t+np.arctan2(w[:,1],w[:,0])); b[:]=0 if k%8==0 else b
            z=.5*w; chi=np.zeros_like(a)
            if m=='orbit':den=b
            elif m=='directed_pauli':den=b*b-np.sum(z*z,axis=1)
            else:den=b*b-{'directed_dual':0,'directed_split':1,'directed_complex':-1}[m]*z[:,0]**2
            ok=np.abs(den)>1e-12; stable=np.abs(den)>=.05; iszero=(b==0)
            total+=len(a);zero+=int(iszero.sum());defined+=int(ok.sum());safe+=int(stable.sum());zdefined+=int((ok&iszero).sum())
            with np.errstate(divide='ignore',invalid='ignore'): R=calc(m,a,b,v,z,chi)
            sums[:3]+=R[:,:3,0].real.sum(0);sums[3]+=R[stable,3,0].real.sum();count+=int(stable.sum())
            if k%16==0 and stable.any():err=max(err,check(m,a[stable],b[stable],v[stable],z[stable],chi[stable],R[stable]))
        stats[m]={'samples':total,'zero_projection':zero,'defined_division_at_threshold_1e-12':defined,'stable_division_at_den_threshold_0.05':safe,'defined_zero_projection_division':zdefined,'mean_first_three':(sums[:3]/total).tolist(),'mean_division_safe_subset':float(sums[3]/count),'max_matrix_error_safe_sample':err}
    return stats

def main():
    results=[]; hist=[]
    for N,T,f,fb in [(128,256,23,False),(128,256,23,True),(128,256,46,True),(256,512,23,True)]:
        for m in MODES:
            r,h=run(m,N,T,f,fb);results.append(r);hist+=h
    # comparable bulk CPU arithmetic only, exclude input generation and validation
    d=dirs(65536);a,b,v,w,c=inputs(d,.347,.02,23);bench={}
    for m in MODES:
        calc(m,a,b,v,w,c);times=[]
        for _ in range(9):
            st=time.perf_counter();R=calc(m,a,b,v,w,c);times.append((time.perf_counter()-st)*1000)
        bench[m]={'median_ms':float(np.median(times)),'result_bytes':R.nbytes}
    out={'runs':results,'zero':zero_cases(),'root_dynamic':root_dynamic(),'benchmark':bench,'total_node_evaluations':sum(x['N']*x['T'] for x in results),'total_four_ops':4*sum(x['N']*x['T'] for x in results)}
    (P/'results.json').write_text(json.dumps(out,indent=2,allow_nan=False))
    with (P/'history.csv').open('w') as fh:
        wr=csv.writer(fh);wr.writerow(['model','N','T','frequency','feedback','step','q','add','sub','mul','div']);wr.writerows(hist)
    for r in results:print(r['mode'],r['N'],r['T'],r['f'],r['feedback'],[round(x,8) for x in r['mean']],r['matrix_error'],r['final_q'])
    print('TOTAL',out['total_node_evaluations'],out['total_four_ops']);print('BENCH',bench);print('ZERO',out['zero']['orbit_recovery_error'])
if __name__=='__main__':main()
