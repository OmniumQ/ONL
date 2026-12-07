from pathlib import Path
import json,csv
P=Path(__file__).parent
rows=[]
for x in json.loads((P/'spectra.json').read_text()):
    W=list(map(int,x['weights'])); B=512**x['n']+1; m=len(W)-1
    Z=0
    for a in reversed(W):Z=Z*B+a
    assert Z%B==W[0]
    assert Z<B**(m+1)
    rows.append(dict(group=x['group'],index=x['index'],n=x['n'],m=m,packed_bits=Z.bit_length(),zero_energy_weight=W[0]))
with (P/'spectral_check.csv').open('w',newline='') as f:
    w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
print(len(rows),'exact digit checks')
