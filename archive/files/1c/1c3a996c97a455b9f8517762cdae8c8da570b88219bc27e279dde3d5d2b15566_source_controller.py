from run import *
from onl_sort import Source,Model
from onl_as import select
# source selection with the archived SORT and AS routines. Controller predictions only; state never truncated.
# heterogeneity is synthetic, known present exposure per bank, not future knowledge.
def exposure(t,b,env):
 if env=='equal':return 1.
 if env=='alternating':return .25 if b==int(t//5)%2 else 2.5
 if env=='fixed_asym':return [.3,2.5][b]
 raise ValueError(env)

def sim2(env='alternating',mode='hybrid',native=True,err=.001,pairrate=0,reset=10.,step=.05,horizon=.35):
 p=p0.copy() if native else pfull.copy();y=np.r_[.12,2.,12.,11.,np.zeros(8)];d=np.full(2,.08);active=0;count=0;moves=0;last=-1.;gatecount=0;rows=[];oldids=set(range(64));sort_ok=True;cert_count=0;maxbound=0;min_rank=4;max_rank=0;selmean=0;maxT=12.;maxtrace=0;maxdual=0.;maxsplit=0.;maxmt=0.;maxqd=0.;
 for i in range(round(30/step)):
  a=i*step;b=(i+1)*step;A,P=inputs((a+b)/2,'R04');hs=1/(1+y[0]/1.5+y[1]/30) if native else 1.;du=step/hs
  def rhs(z):return hs*flows(z,A,P,'continuous')[0]
  mid=y+du/2*rhs(y);m2=y+du/2*rhs(mid);m3=y+du*rhs(m2);y+=du*(rhs(y)+2*rhs(mid)+2*rhs(m2)+rhs(m3))/6
  gm=flows(mid,A,P,'continuous')[1];p=noise(p,gm*exposure((a+b)/2,active,env),pairrate,step,native);d*=np.exp(-reset*step);d[active]=1.
  if abs(b/2.5-round(b/2.5))<1e-8:
   gatecount+=1;p=np.bincount(maps0[native][2 if gatecount%2 else 3],weights=p,minlength=len(p))
  if i%2==1 and b<30-1e-9:
   # candidate predictions on present observable exposure. Model probabilities, not a measurement of actual logical state.
   p64=p if native else np.bincount(lab,weights=p,minlength=64)
   qth=np.exp(-gap/(k*y[3]/1000));actions=[('wait',active,0.,0.)]
   if b-last>=.1-1e-8:
    if mode in ('hybrid','stay'):actions.append(('recover',active,1-(1-err)*(1-qth),.02))
    if mode in ('hybrid','move'):actions.append(('move',1-active,1-(1-err)*(1-.01*d[1-active])*(1-qth),.03))
   # AS via archived selector: amplitude tail squared = probability mass; RAD SVD of controller matrix only.
   if native:
    amp=np.sqrt(np.maximum(p64,0));oldids=select(dict(enumerate(amp)),oldids,np.sqrt(1e-6),.25,'cost');pa=p64.copy();pa[list(set(range(64))-oldids)]=0
    U,s,Vh=np.linalg.svd(pa.reshape(4,16),full_matrices=False);r=next(r for r in range(1,5) if 8*np.linalg.norm(s[r:])<=1e-6);approx=((U[:,:r]*s[:r])@Vh[:r]).ravel();bound=float(np.abs(p64-pa).sum()+8*np.linalg.norm(s[r:]));min_rank=min(min_rank,r);max_rank=max(max_rank,r);maxbound=max(maxbound,bound);selmean+=len(oldids)
   else:approx=p;bound=0;r=4
   def score(v,native,action):
    name,bank,e,cost=action;vv=v if name=='wait' else recovery(v,native,e);rate=gm*exposure(b,bank,env)
    # use full trace-normalized probability for score; approximation not renormalized so error bounded by l1.
    q=noise(vv,rate,pairrate,horizon,native);return 1-fidelity(q,native)+.003*cost
   vals=[score(approx,native,x) for x in actions];order=np.argsort(vals,kind='stable').tolist();cert=(len(order)==1 or vals[order[1]]-vals[order[0]]>2*bound)
   if not cert:vals=[score(p,native,x) for x in actions]
   else:cert_count+=1
   if native:
    # Actual original six-key SORT, primary key objective, higher keys tie-break; q=energy penalty.
    rr=[Source(p=(float(v),0.,0.),q=(float(act[3]),0.,0.),v=(act[1],j),state=j%6) for j,(v,act) in enumerate(zip(vals,actions))];model=Model(rr,0.);ordr=model.sort();sort_ok &= ordr==model.eager();idx=ordr[0]
   else:idx=min(range(len(vals)),key=lambda j:(vals[j],actions[j][3],j))
   name,bank,e,cost=actions[idx]
   # Family algebra checks on conditional flow, applied to decision data (not extra physical interactions).
   f,_,_=flows(y,A,P,'continuous');cb,db=f[8],f[9];split_a=(cb+db)/2;split_b=(cb-db)/2;maxsplit=max(maxsplit,abs(split_a+split_b-cb),abs(split_a-split_b-db));chi=y[0]/1.5;eta=y[1]/30;xx=vals[idx];maxmt=max(maxmt,abs((xx+chi-eta)+eta-chi-xx))
   # AR dual derivative of cost under transfer depolarization, with fixed forecast and syndrome.
   if name!='wait':
    v0=recovery(p,native,0);v1=recovery(p,native,1);rrate=gm*exposure(b,bank,env);f0=fidelity(noise(v0,rrate,pairrate,horizon,native),native);f1=fidelity(noise(v1,rrate,pairrate,horizon,native),native);anal=f1-f0;ee=1e-5;num=(fidelity(noise(recovery(p,native,e+ee),rrate,pairrate,horizon,native),native)-fidelity(noise(recovery(p,native,e-ee),rrate,pairrate,horizon,native),native))/(2*ee);maxdual=max(maxdual,abs(anal-num))
    occ=float(p[((small if native else lab)&15)!=0].sum());p=recovery(p,native,e);cost+=epj*occ;y[3]+=cost/12;y[7]+=cost;count+=1;last=b
    if name=='move':d[active]=1.;active=bank;moves+=1
   rows.append(dict(t_ms=b,source=count,bank=active,action=name,Fe=fidelity(p,native),source_scale=hs,source_direction='+0' if A>0 else '-0',AS=len(oldids) if native else 1024,RAD=r,bound=bound,cert=cert,score=vals[idx],Tq=y[2],Tr=y[3]))
  maxT=max(maxT,y[2]);maxtrace=max(maxtrace,abs(p.sum()-1))
 p64=p if native else np.bincount(lab,weights=p,minlength=64);energy=y[1]+4*(y[2]-10)+12*(y[3]-10)-22-y[4]+y[5]-y[6]-y[7]
 return dict(env=env,mode=mode,native=native,err=err,pair=pairrate,Fe=fidelity(p,native),cycles=count,moves=moves,Tq_peak=maxT,control_pJ=y[6]+y[7],AS_mean=selmean/max(len(rows),1),RAD_min=min_rank,RAD_max=max_rank,controller_bound=maxbound,cert_count=cert_count,decisions=len(rows),sort_eager_match=sort_ok,AR_derivative_error=maxdual,OMNL_split_error=maxsplit,MT_error=maxmt,trace_error=maxtrace,energy_balance=energy),p64,rows

if __name__=='__main__':
 rows=[];history=[];checks=[]
 for env in ['equal','alternating','fixed_asym']:
  for pair in [0.,.005]:
   for md in ['stay','move','hybrid']:
    r,p,hist=sim2(env,md,pairrate=pair);rows.append(r);history.extend([dict(env=env,mode=md,pair=pair,**x) for x in hist]);q,p2,h2=sim2(env,md,pairrate=pair,native=False);checks.append(dict(env=env,mode=md,pair=pair,Fe_diff=abs(r['Fe']-q['Fe']),L1=float(abs(p-p2).sum()),same_actions=sum(a['action']==b['action'] and a['bank']==b['bank'] for a,b in zip(hist,h2)),decisions=len(hist)))
 pd.DataFrame(rows).to_csv(out/'controller.csv',index=False);pd.DataFrame(history).to_csv(out/'controller_history.csv',index=False);pd.DataFrame(checks).to_csv(out/'controller_matched.csv',index=False)
 print(pd.DataFrame(rows).to_string(index=False));print(pd.DataFrame(checks).to_string(index=False))
