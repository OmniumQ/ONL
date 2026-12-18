"""Arşiv manifesti doğrulaması. Bilimsel hesapları çalıştırmaz."""
from pathlib import Path
import hashlib,sys
root=Path(__file__).resolve().parent.parent
manifest=root/'SHA256SUMS.txt'
failed=[]; count=0
for line in manifest.read_text(encoding='utf-8').splitlines():
    expected,rel=line.split('  ',1)
    p=root/rel
    actual=hashlib.sha256(p.read_bytes()).hexdigest() if p.is_file() else 'MISSING'
    count+=1
    if expected!=actual:failed.append(rel);print('FAIL',rel)
print(f'{count-len(failed)}/{count} OK')
sys.exit(bool(failed))
