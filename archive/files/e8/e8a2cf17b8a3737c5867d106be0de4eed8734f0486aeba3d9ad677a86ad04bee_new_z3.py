import pathlib,csv,json,time,collections,statistics
P=pathlib.Path(__file__).parent
# Import only definitions from independent audit, not historical batch.
exec((P/'audit.py').read_text().split('cases={')[0])
rows=[];xs=json.load(open(P/'sweep_inputs.json'));refs={r['id']:r for r in csv.DictReader(open(P/'sweep_all.csv')) if r['method']=='guarded'}
for x in xs:
 f=x['clauses'];n=x['n'];t=time.perf_counter();q=sat(f,n);ms=(time.perf_counter()-t)*1000;r=refs[x['id']]
 expected=int(float(r['ref_count']))>0 if r['ref_status']=='EXACT' else (int(float(r['bdd_count']))>0 if r['bdd_status']=='EXACT' else None)
 if expected is not None:assert (q==1)==expected and q!=0
 rows.append(dict(id=x['id'],family=x['family'],n=n,ratio=x['ratio'],seed=x['seed'],z3_status={1:'SAT',-1:'UNSAT',0:'UNKNOWN'}[q],z3_ms=ms,exact_reference_available=expected is not None,decision_match=(q==1)==expected if expected is not None else ''))
write('sweep_z3.csv',rows)
print(len(rows),collections.Counter(r['z3_status'] for r in rows),collections.Counter(str(r['decision_match']) for r in rows))
