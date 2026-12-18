# Import runs primary audit; all inputs reproducible locally.
from run import *
audit={}; witnesses={}
for m in M:
 r={k:0 for k in ['strong_mp_checks','strong_mp_fail','transitivity_checks','transitivity_fail','circuit_cases','circuit_feedback_diff','circuit_fixed_classical_synthesis_diff','information_lost_pairs','source_recovery_checks','source_recovery_fail','geometry_intersection_counter']}; first={}
 for c in range(3):
  adj=dist(m,c,64)<=1.05;x=transport(states,adj);a=x[:,None];b=x[None,:]
  # Alternative implication: truth-order residual for positive evidence, counterevidence only at violations.
  strong=lambda p,q:np.stack((~p[...,0,:]|q[...,0,:],p[...,0,:]&~q[...,0,:]),axis=-2)
  r['strong_mp_checks']+=64*64*8;r['strong_mp_fail']+=count(a[...,0,:]&strong(a,b)[...,0,:]&~b[...,0,:])
  en=entail(a,b);r['transitivity_checks']+=64**3;r['transitivity_fail']+=count(en[:,:,None]&en[None,:,:]&~en[:,None,:])
  r['information_lost_pairs']+=count(eq(a,b)&~eq(states[:,None],states[None,:]))
  # Exact source trace retains input as side information; transport alone may be noninjective.
  for i in range(64):
   r['source_recovery_checks']+=1; trace=(x[i],i);r['source_recovery_fail']+=int(not np.array_equal(states[trace[1]],states[i]))
  # Two-stage circuit, half-adder: carry AND, sum XOR. feedback changes common geometric context.
  carry=AND(a,b);sm=XOR(a,b); nc=(c+carry.sum((-2,-1))+sm.sum((-2,-1)))%3
  xx=np.array([transport(states,dist(m,k,64)<=1.05) for k in range(3)]);i,j=np.indices((64,64)); aa=xx[nc,i];bb=xx[nc,j];out=OR(AND(aa,bb),XOR(aa,bb));fixed=OR(carry,sm)
  r['circuit_cases']+=4096;r['circuit_feedback_diff']+=count(~eq(out,fixed));r['circuit_fixed_classical_synthesis_diff']+=count(~eq(fixed,OR(a,b)))
  # Explicit material implication counterexample at an event.
  v=np.argwhere(a[...,0,:]&IMP(a,b)[...,0,:]&~b[...,0,:]);
  if len(v) and 'mp' not in first:
   i,j,k=map(int,v[0]); first['mp']={'context':c,'a':i,'b':j,'event':k,'a_evidence':x[i,:,k].astype(int).tolist(),'b_evidence':x[j,:,k].astype(int).tolist()}
  w=np.argwhere(~eq(AND(a,b),transport(AND(states[:,None],states[None,:]),adj)))
  r['geometry_intersection_counter']+=len(w)
  if len(w) and 'transport' not in first:first['transport']={'context':c,'inputs':w[0].tolist()}
 audit[m]=r;witnesses[m]=first
# Full threshold partition, compare output on 64x64 propositions for OONL and ONNL+ where adjacency differs.
thresholds={}
for c in range(3):
 d,e=[dist(m,c,64) for m in ('OONL','ONNL+')];cuts=sorted(set(np.r_[d.ravel(),e.ravel()])); ts=cuts+[(a+b)/2 for a,b in zip(cuts,cuts[1:])];n=0;maxdiff=0;win=None
 for t in ts:
  a,b=[transport(states,D<=t) for D in (d,e)];diff=count(~eq(AND(a[:,None],a[None,:]),AND(b[:,None],b[None,:])));n+=diff>0
  if diff>maxdiff:maxdiff=diff;win=float(t)
 thresholds[c]={'thresholds':len(ts),'different_AND':int(n),'max_pair_diff':maxdiff,'witness_threshold':win}
Path('audit.json').write_text(json.dumps({'models':audit,'witnesses':witnesses,'threshold_scan':thresholds},indent=2));print(json.dumps({'models':audit,'witnesses':witnesses,'threshold_scan':thresholds},indent=2))
