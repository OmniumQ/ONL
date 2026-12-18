"""Reconstruct archived ZIP members (safe data-copy only; no execution)."""
import argparse,csv,pathlib,shutil,hashlib
root=pathlib.Path(__file__).resolve().parents[1]
rows=list(csv.DictReader((root/'archive/manifest.csv').open(encoding='utf-8-sig')))
p=argparse.ArgumentParser();p.add_argument('archive',nargs='?');p.add_argument('destination',nargs='?');p.add_argument('--list',action='store_true');a=p.parse_args()
if a.list or not a.archive:
    print('\n'.join(sorted({r['archive'] for r in rows})));raise SystemExit
if not a.destination: p.error('destination required')
name=a.archive
aliases={r['archive']:r['retained_path'] for r in rows if r['status']=='archive_alias'}
while name in aliases:name=aliases[name]
target=pathlib.Path(a.destination).resolve();target.mkdir(parents=True,exist_ok=True)
selected=[r for r in rows if r['archive']==name and r['status'] in ('retained','duplicate')]
if not selected: raise SystemExit('No matching archive. Use --list.')
for r in selected:
    dest=(target/r['member']).resolve()
    if not dest.is_relative_to(target):raise ValueError('unsafe path')
    src=root/r['retained_path']
    if hashlib.sha256(src.read_bytes()).hexdigest()!=r['sha256']:raise ValueError('hash mismatch')
    dest.parent.mkdir(parents=True,exist_ok=True);shutil.copy2(src,dest)
print('Restored',len(selected),'files from',name)
