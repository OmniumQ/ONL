from pathlib import Path
import hashlib,json
base=Path(__file__).resolve().parent
out=base.parent.parent.parent/'reconstructed'; out.mkdir(exist_ok=True)
for item in json.loads((base/'manifest.json').read_text()):
 h=hashlib.sha256(); target=out/item['name']
 with target.open('wb') as f:
  for i in range(1,item['parts']+1):
   b=(base/item['name']/f'part-{i:03d}').read_bytes(); h.update(b); f.write(b)
 assert h.hexdigest()==item['sha256'] and target.stat().st_size==item['bytes'], target
 print(target, 'OK')
