import pathlib, shutil, subprocess, os, json, concurrent.futures, csv
root=pathlib.Path(__file__).parent; base=root/'inputs' if (root/'inputs').exists() else pathlib.Path('/mnt/data'); dst=root/'replay'; dst.mkdir(exist_ok=True)
jobs={'ONL_DENEY1':['experiment.py','combined.py'],'ONL_DENEY1_R2':['compute.py','extended.py'],'ONL_DENEY1_R3':['test.py'],'ONL_D1_R5':['calculate.py'],'ONL_D1_R6':['calc.py'],'ONL_D1_R7':['calc.py','check.py'],'ONL_D1_R9':['test.py'],'ONL_D1_R10':['test.py'],'ONL_DENEY1/math100':['check.py'],'ONL_DENEY1/gr200':['compute.py','audit.py'],'ONL_DENEY1/qft200':['calculate.py']}
def run(item):
 name,scripts=item; src=base/name; target=dst/name.replace('/','_'); shutil.copytree(src,target,dirs_exist_ok=True)
 for f in target.glob('*.py'):
  t=f.read_text(); f.write_text(t.replace(str(src),str(target)).replace(str(pathlib.Path("/mnt/data")/name),str(target)))
 rows=[]
 for s in scripts:
  try:
   p=subprocess.run(['python',s],cwd=target,env={**os.environ,'OPENBLAS_NUM_THREADS':'1','OMP_NUM_THREADS':'1'},stdout=subprocess.PIPE,stderr=subprocess.STDOUT,timeout=80)
   (target/(s+'.replay.log')).write_bytes(p.stdout); rows.append(dict(group=name,script=s,exit=p.returncode))
  except subprocess.TimeoutExpired: rows.append(dict(group=name,script=s,exit='timeout'))
 for f in sorted(src.glob('*.csv')):
  g=target/f.name
  if g.exists():
   rows.append(dict(group=name,file=f.name,identical=f.read_bytes()==g.read_bytes(),original_rows=sum(1 for _ in f.open())-1,replay_rows=sum(1 for _ in g.open())-1))
 return rows
with concurrent.futures.ThreadPoolExecutor(max_workers=4) as ex: rows=[r for rr in ex.map(run,jobs.items()) for r in rr]
(root/'replay_summary.json').write_text(json.dumps(rows,indent=2));print(json.dumps([r for r in rows if 'script'in r],indent=2)); print('CSV',sum('file'in r for r in rows),'identical',sum(r.get('identical',False) for r in rows))
