"""Verify the losslessly restored MASTER files. Optional restoration of all source paths."""
from pathlib import Path
import argparse, hashlib, json, shutil
ROOT=Path(__file__).resolve().parents[1]
def verify(restore=None):
    rows=[json.loads(s) for s in (ROOT/'archives/source_manifest.jsonl').read_text(encoding='utf8').splitlines()]
    seen={}
    for row in rows:
        p=(ROOT/row['stored_at']).resolve()
        assert ROOT in p.parents and p.is_file(),p
        if p not in seen:
            with p.open('rb') as f: seen[p]=(p.stat().st_size,hashlib.file_digest(f,'sha256').hexdigest())
        assert seen[p]==(row['bytes'],row['sha256']),row
        if restore is not None:
            r=Path(restore).resolve(); q=(r/row['source']/row['path']).resolve()
            assert r in q.parents
            q.parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(p,q)
    assert len(rows)==1218 and len(seen)==557
    return len(rows),len(seen)
if __name__=='__main__':
    a=argparse.ArgumentParser();a.add_argument('--restore');args=a.parse_args()
    print('Verified source records / unique payloads:',*verify(args.restore))
