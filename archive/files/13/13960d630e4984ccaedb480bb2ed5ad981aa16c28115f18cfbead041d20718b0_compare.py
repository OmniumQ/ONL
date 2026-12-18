from r10 import *
rows=[]
for case in json.loads((P/'inputs.json').read_text()):
 name,n,C=case['name'],case['n'],case['clauses']
 h,s,_=solve(n,C);b,t,_=solve(n,C,scalar=True)
 g=Counter()
 for (e,i),v in h.items():g[e,0]+=v
 assert dict(g)==b
 rows.append(dict(name=name,n=n,scalar_products=t['products'],onl_products=s['products'],scalar_peak=t['peak'],onl_peak=s['peak'],scalar_seconds=t['seconds'],onl_seconds=s['seconds']))
write('scalar_comparison.csv',rows)
# For any negative integer tau=-k, k>=1: select k weight-one assignments and one weight-three assignment, when n>=max(3,k).
# Small 3-variable test for tau=-2. Exact CNF excludes each non-solution.
S={(1,0,0),(0,1,0),(1,1,1)};C=[tuple((i+1)*(1 if bit==0 else -1) for i,bit in enumerate(x)) for x in I.product((0,1),repeat=3) if x not in S]
a=[]
for t in (-2,-1,0,1,2):
 h,_,_=solve(3,C,t=t);a.append(dict(tau=t,A=h.get((0,0),0),B=h.get((0,1),0)))
assert a[0]['A']==a[0]['B']==0 and a[3]['B']==3
(P/'negative_tau_counterexample.json').write_text(json.dumps(dict(clauses=C,solutions=sorted(S),results=a),indent=2))
print('scalar products',sum(x['scalar_products'] for x in rows),'ONL',sum(x['onl_products'] for x in rows));print('counterexample',a)
print('median product ratio',np.median([x['onl_products']/x['scalar_products'] for x in rows]));print('median runtime ratio',np.median([x['onl_seconds']/x['scalar_seconds'] for x in rows]));print('median peak ratio',np.median([x['onl_peak']/x['scalar_peak'] for x in rows]))
