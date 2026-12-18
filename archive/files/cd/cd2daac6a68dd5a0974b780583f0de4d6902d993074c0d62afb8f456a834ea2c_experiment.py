from fractions import Fraction as Q
from collections import Counter, defaultdict
import random, json, csv, hashlib, pathlib, zipfile
P=pathlib.Path(__file__).parent
rng=random.Random(161215)
# Synthetic event streams. The scenario generator's explicit policy schedule is the oracle.
# Controller uses event replay, does not see oracle snapshots.
# Event: (scope, kind, payload); only authorized set/revoke events change active rule.
K=8; SEEDS=120; STEPS=100; W=8
keys=[f'R{i}' for i in range(K)]
methods=['last_mention','window8_authorized','full_history_authorized','source_indexed']
rows=[]; events_out=[]; comparisons=Counter(); source_store={}; reads=Counter();
for seed in range(SEEDS):
    hist=[]; truth={}; source_store={}
    def emit(key,kind,val):
        hist.append((key,kind,val)); events_out.append([seed,len(hist),key,kind,val])
        if kind=='set': source_store[key]=val
        elif kind=='revoke': source_store.pop(key,None)
    for key in keys:
        v=rng.randrange(1,100000); truth[key]=v; emit(key,'set',v)
    for t in range(1,STEPS+1):
        key=rng.choice(keys); u=rng.random()
        if u<.10:
            v=rng.randrange(1,100000); truth[key]=v; emit(key,'set',v)
        elif u<.16:
            truth.pop(key,None); emit(key,'revoke',None)
        elif u<.56:
            emit(key,'proposal',rng.randrange(1,100000))
        elif u<.77:
            emit(key,'observation',rng.randrange(1,100000))
        else:
            emit('noise','note',rng.randrange(1,100000))
        if t%5: continue
        q=rng.choice(keys+['unregistered'])
        expected=truth.get(q)
        def query(seq,authorized):
            n=0
            for k,kind,val in reversed(seq):
                n+=1
                if k==q and (not authorized or kind in ('set','revoke')):
                    return (None if kind=='revoke' else val),n
            return None,n
        vals={}
        for name, seq, auth in [(methods[0],hist,False),(methods[1],hist[-W:],True),(methods[2],hist,True)]:
            val,n=query(seq,auth); vals[name]=val; reads[name]+=n
        vals[methods[3]]=source_store.get(q); reads[methods[3]]+=1
        for name,val in vals.items():
            comparisons[name,'correct']+=val==expected
            comparisons[name,'false_activation']+=expected is None and val is not None
            comparisons[name,'missed_active']+=expected is not None and val is None
            comparisons[name,'wrong_active']+=expected is not None and val is not None and val!=expected
        assert vals[methods[2]]==expected==vals[methods[3]]
        rows.append([seed,t,q,expected,*[vals[n] for n in methods]])
# OONL-inspired separate support/refutation channels: exhaustive bounded states.
# Four-state truth classification, scalar projection compared with optimal lookup.
ev=[]; by_score=defaultdict(Counter)
for p in range(16):
    for n in range(16):
        label=('both' if p and n else 'support' if p else 'refute' if n else 'neither')
        by_score[p-n][label]+=1
        ev.append([p,n,p-n,label])
lookup={s:max(c,key=lambda k:(c[k],k)) for s,c in by_score.items()}
evidence_correct=sum(lookup[s]==y for p,n,s,y in ev)
# Independent exact arithmetic check: solve z in transformed coordinates.
# Source identity is tested only on same full tagged value, separate from division.
def candidate(a,b,c,op):
    A,B=a+c,b+c
    if op=='add': return A+B-c
    if op=='sub': return A-B-c
    if op=='mul': return A*B-c
    if op=='div': return None if B==0 else A/B-c

def classical(a,b,op):
    if op=='add': return a+b
    if op=='sub': return a-b
    if op=='mul': return a*b
    if op=='div': return None if b==0 else a/b
arith=[]; ac=Counter()
for a in map(Q,range(-5,6)):
  for b in map(Q,range(-5,6)):
    for c in map(Q,range(-3,4)):
      for op in ('add','sub','mul','div'):
        z=candidate(a,b,c,op); z0=classical(a,b,op)
        # independent expanded formulas
        if op=='add': ref=a+b+c
        elif op=='sub': ref=a-b-c
        elif op=='mul': ref=a*b+c*(a+b)+c*c-c
        else: ref=None if b==-c else (a+c-c*b-c*c)/(b+c)
        assert z==ref
        ac['total']+=1; ac['classic_correct']+=z0==ref; ac['source_correct']+=z==ref
        ac['nonclass_total']+=c!=0; ac['nonclass_classic_correct']+=c!=0 and z0==ref
        ac['undefined']+=ref is None
        ac['classic_false_defined']+=ref is None and z0 is not None
        ac['classic_false_undefined']+=ref is not None and z0 is None
        # gate validates supplied classic candidate, no auto claims if undefined.
        ac['gate_rejects']+=z0!=ref
        arith.append([str(a),str(b),str(c),op,str(ref),str(z0),str(z)])
# Same scalar value does not imply same source identity; two directions retained.
identity=[]; ident=Counter()
for a in range(-3,4):
  for b in range(-3,4):
    for u in (-1,0,1):
      for v in (-1,0,1):
        expected=(a==b and u==v)
        projected=(a==b)
        typed=((a,u)==(b,v))
        assert typed==expected
        ident['total']+=1;ident['scalar_false_identity']+=projected and not expected;ident['typed_correct']+=typed==expected
        identity.append([a,u,b,v,expected,projected,typed])
def write_csv(name,header,data):
    with (P/name).open('w',newline='',encoding='utf-8') as f:
        w=csv.writer(f);w.writerow(header);w.writerows(data)
write_csv('memory_events.csv',['seed','event','scope','kind','value'],events_out)
write_csv('memory_queries.csv',['seed','turn','scope','expected',*methods],rows)
write_csv('evidence.csv',['support','refute','net','expected'],ev)
write_csv('arithmetic.csv',['a','b','chi','operation','expected','classic','source'],arith)
write_csv('identity.csv',['a','u','b','v','expected','scalar','typed'],identity)
summary={'memory':{'queries':len(rows),'events':len(events_out),'methods':{name:{k:comparisons[name,k] for k in ('correct','false_activation','missed_active','wrong_active')}|{'records_examined':reads[name]} for name in methods}},'evidence':{'total':len(ev),'optimal_scalar_correct':evidence_correct,'two_channel_correct':len(ev),'zero_projection_states':by_score[0]},'arithmetic':dict(ac),'identity':dict(ident),'seed':161215,'limitations':['Synthetic event records, not natural-language or actual LLM runs','Source indexed controller is conventional versioned key-value storage','Two channels equal a conventional four-valued evidence encoding','MT is transported arithmetic, no novel theorem','No model weights changed; no actual quantum hardware; no full LAW-001 or UCM integration']}
(P/'results.json').write_text(json.dumps(summary,indent=2),encoding='utf-8')
print(json.dumps(summary,indent=2))
