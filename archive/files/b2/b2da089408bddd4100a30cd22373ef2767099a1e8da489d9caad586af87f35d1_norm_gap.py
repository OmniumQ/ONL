from fractions import Fraction as Q
from pathlib import Path
import csv
rows=[]
# use even n so the minimum nonzero norm is rational and comparisons exact
for n in (8,16,32,64,128,256,512):
    g=Q(1,2**(n//2))
    for label,true,approx,delta in [('zero_precise',Q(0),Q(0),g/4),('unique_precise',g,3*g/4,g/4),('unique_discarded',g,Q(0),g),('zero_coarse',Q(0),Q(0),g),('unique_exact',g,g,Q(0))]:
        assert abs(true-approx)<=delta
        result='SAT' if approx>delta else 'UNSAT' if approx+delta<g else 'UNKNOWN'
        assert result=='UNKNOWN' or (result=='SAT')==(true>0)
        rows.append((n,label,str(g),str(approx),str(delta),result))
with (Path(__file__).parent/'norm_gap.csv').open('w',newline='') as f:
    w=csv.writer(f);w.writerow(['n','case','minimum_nonzero_norm','approx_norm','error_bound','result']);w.writerows(rows)
print(len(rows),'exact rational norm-gap checks')
