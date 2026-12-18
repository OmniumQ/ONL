# Supplemental audit in the same R3 realization. Import executes original sweep if needed;
# execute definitions only to avoid rewriting original result file during audit.
from pathlib import Path
P=Path(__file__).parent
exec((P/'test.py').read_text().split('out={}; all_signatures={}')[0])
import hashlib
r=json.loads((P/'results.json').read_text()); extra={}
# Separate independent scalar reference for ordinary integers, not labeled zeros.
ordinary=[{i-2 for i in range(5) if a>>i&1} for a in range(32)]; scalar_checks=0
for a,b in it.product(range(32),repeat=2):
 for op,s in zip(ops[:4],[ordinary[a]|ordinary[b],ordinary[a]&ordinary[b],ordinary[a]-ordinary[b],ordinary[a]^ordinary[b]]):
  z={'union':a|b,'intersection':a&b,'difference':a&~b,'xor':a^b}[op];assert z==sum(1<<(i+2) for i in s);scalar_checks+=1
for a in range(32):assert (31^a)==sum(1<<(i+2) for i in set(range(-2,3))-ordinary[a]);scalar_checks+=1
shadow=np.array([sum(1<<j for j in {scalar[i]+2 for i in range(7) if w>>i&1}) for w in masks]);
# Orthogonal ablation: leave latent activation enabled, remove transport only.
# This separates effects of transport from effects of reservoir activation.
coords=np.array(nodes); theta=coords[:,4]*np.pi/4; radius=np.array([.5,1.,2.])[coords[:,3]]; direction=2*coords[:,2]-1; upper=2*coords[:,1]-1
# Source-origin angular kernel on the circle embedded in l2. Common across all models.
# Use same finite event nodes, but impose a continuous-angle/radius dependent visibility condition.
# These weights/thresholds are candidate choices, not deduced from ontology.
T_all={m:[tables(m,c) for c in range(3)] for m in models}
for m in models:
 e=dict(scalar_same=0,scalar_different=0,transport_only_sensitive=0,geometry_sensitive=0,geometry_cases=0,upper_flip_internal=0,upper_flip_visible=0,geometry_limit_checks=0,geometry_by_cutoff={},hidden_source_equality_cases=0)
 for d in [1,2,4,8,16,32]:e['geometry_by_cutoff'][str(d)]={'different_from_limit':0,'total':0,'uncertain_event_masks':0}
 for c in range(3):
  T=T_all[m][c];neutral=np.broadcast_to(L,(3,)+L.shape).copy();
  if c==2:neutral|=latent
  for op in ops:
   a,b=(A,B) if op!='complement' else (masks,np.zeros(128,int)); v,z=evaluate(T,c,op,a,b);w,_=evaluate(neutral,c,op,a,b);e['transport_only_sensitive']+=int(np.sum(v!=w));sa,sb=shadow[a],shadow[b];sc={'union':sa|sb,'intersection':sa&sb,'difference':sa&~sb,'xor':sa^sb,'complement':31^sa}[op];e['scalar_same']+=int(np.sum(shadow[v]==sc));e['scalar_different']+=int(np.sum(shadow[v]!=sc))
   if op!='intersection':continue
   # Upper direction independent: flip input upper coordinate and transport under identical conditions.
   pu=np.array([idx[a,u^1,s,r,t] for a,u,s,r,t in nodes]); alt=[]
   for k in range(3):
    p=perm(m,c,k);x=transport(transport(L,pu),p)
    if c==2:x|=transport(transport(latent,pu),p)
    alt.append(x)
   uv,uz=evaluate(np.array(alt),c,op,a,b);e['upper_flip_internal']+=int(np.sum(np.any(z!=uz,axis=-1)));e['upper_flip_visible']+=int(np.sum(v!=uv));e['hidden_source_equality_cases']+=int(np.sum((v==uv)&np.any(z!=uz,axis=-1)))
   # Continuous angular law: K(delta)=sum 2^-j cos(j delta), radial factor q(r)=r/(1+r).
   delta=theta-c*np.pi/7; K=(2*np.cos(delta)-1)/(5-4*np.cos(delta));scale=radius/(1+radius); F=direction*scale*K+upper/10; threshold=.07; keep=F>threshold
   exact=project(z&keep);e['geometry_sensitive']+=int(np.sum(exact!=v));e['geometry_cases']+=len(v)
   for d in [1,2,4,8,16,32]:
    j=np.arange(1,d+1);kd=np.cos(delta[:,None]*j)@2.**(-j);fd=direction*scale*kd+upper/10;approx=project(z&(fd>threshold));q=e['geometry_by_cutoff'][str(d)];q['different_from_limit']+=int(np.sum(approx!=exact));q['total']+=len(v);uncertain=abs(fd-threshold)<=scale*2.**(-d)+1e-12;q['uncertain_event_masks']+=int(uncertain.sum());assert np.all(((fd>threshold)==keep)|uncertain)
   e['geometry_limit_checks']+=len(v)
 extra[m]=e
# Independent exact internal-state comparison for OMNL vs OONL across all source operations.
internal_diff=0;visible_diff=0;total=0
for c in range(3):
 for op in ops:
  a,b=(A,B) if op!='complement' else (masks,np.zeros(128,int));v,x=evaluate(T_all['OMNL'][c],c,op,a,b);w,y=evaluate(T_all['OONL'][c],c,op,a,b);internal_diff+=int(np.sum(np.any(x!=y,axis=-1)));visible_diff+=int(np.sum(v!=w));total+=len(v)
r['audit']={'ordinary_scalar_reference_checks':scalar_checks,'models':extra,'OMNL_OONL_internal_comparison':{'total':total,'different_internal':internal_diff,'different_visible':visible_diff},'notes':'Geometric filter is a candidate extra readout on intersections in all four models; continuum formula and uniform tail valid for all angles, numerical set checks only sampled event nodes. Transport-only ablation retains latent activation. Upper flip changes initial upper coordinate in all models, not just OMNL.'}
(P/'results.json').write_text(json.dumps(r,ensure_ascii=False,indent=2));print(json.dumps(r['audit'],ensure_ascii=False,indent=2))
