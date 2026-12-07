import math,json
from pathlib import Path
T1=89.83940290581512; T2=80.; corr=.0025; local=1/T2-1/(2*T1)-corr
# Source 17-qubit code: fixed 7 excitations, blockwise collective Z scalar, all single-Pauli errors correctable.
# Independent zero-temperature amplitude damping, independent Markov Z flips, and common Z dephasing.
# Common phase acts trivially on the original code; covariance allows moving it before damping and local Z.
# With at most one damping jump OR one local Z fault (or optional independent Pauli control fault), perfect recovery is exact.
# This gives a conservative upper bound on 1-Fe, not the actual logical error.
def lower(t,gate):
 a=-math.expm1(-t/T1); p=-math.expm1(-local*t)/2
 p0=(1-a)**7*(1-p)**17*(1-gate)**17
 p1=p0*(7*a/(1-a)+17*p/(1-p)+17*gate/(1-gate))
 return p0+p1,a,p
rows=[]
for t in [.1,.2,.5,1.1,1.57,3.14,6.28,10]:
 bare=1-(1+math.exp(-t/T1)+2*math.exp(-t/T2))/4
 for gate in [0.,.0002,.002]:
  f,a,p=lower(t,gate)
  r=dict(t_us=t,gate_per_data=gate,a=a,pz_local=p,bare_error=bare,upper_bound_ideal=1-f,certified_ideal_break_even=1-f<bare,syndrome_bit_max_sufficient_bound=1-((1-bare)/f)**(1/6) if f>1-bare else 0)
  for q in [.0,.0001,.001,.01]:r[f'upper_bound_q{q}']=1-f*(1-q)**6
  rows.append(r)
  print(t,gate,'bare',round(bare,8),'upper',round(1-f,8),'qmax',round(r['syndrome_bit_max_sufficient_bound'],8))
Path(__file__).with_name('kod17_sinir_sonuclari.json').write_text(json.dumps(rows,indent=2))
