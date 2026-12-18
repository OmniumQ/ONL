import json,subprocess,csv,pathlib,statistics
P=pathlib.Path(__file__).parent
xs=json.load(open(P/'sweep_inputs.json'));rows=[]
for x in xs:
 if not (x['seed']==0 and ((x['family']=='random3' and x['n'] in [20,30,40,50] and x['ratio'] in [3,4.26,6]) or (x['family']!='random3' and x['n']==40))):continue
 data=f"{x['n']} {len(x['clauses'])}\n"+''.join(' '.join(map(str,[len(c),*c]))+'\n' for c in x['clauses'])
 for method in ['guarded','dpll','bdd']:
  out=[subprocess.check_output([str(P/'memory'),method],input=data,text=True).strip().split(',') for _ in range(3)]
  assert len({tuple(z[:2]) for z in out})==1
  rows.append(dict(id=x['id'],family=x['family'],n=x['n'],ratio=x['ratio'],method=method,status='EXACT' if out[0][0]=='1' else 'UNKNOWN_CAP',count=out[0][1],median_ms=statistics.median(float(z[2]) for z in out),median_rss_KiB=statistics.median(int(z[3]) for z in out),rss_reps=' '.join(z[3] for z in out)))
with (P/'isolated_memory.csv').open('w',newline='') as f:w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
print(len(rows))
