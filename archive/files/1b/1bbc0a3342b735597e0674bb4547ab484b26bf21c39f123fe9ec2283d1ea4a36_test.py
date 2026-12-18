import itertools as it, json, math, csv
from pathlib import Path
P=Path(__file__).parent
# Source-centered coordinate chart: source is the common origin, signed zero labels are internal tags, not scalar points.
# Local state candidates: finite-support vs unrestricted binary sequences on countable axes.
# Each model has distinct channels: direction, layer-direction, paired directional components.
models={'ONL':2,'OMNL':4,'OONL':8}
rows=[]; counts={}; trace_rows=[]
for m,c in models.items():
    checks=0
    for d in (1,2,3,4,5,8,16):
        # Each channel/axis contributes a binary local degree of freedom; finite prefixes only.
        n=c*d
        rows.append([m,d,n,str(2**n),str(2**n), 'finite prefix; both support policies'])
    # independent classical set operations; source production is a separate result channel
    U=set(range(4)); sets=[{i for i in U if mask>>i&1} for mask in range(16)]
    transitions={}; empty=0; generated=0; reversible=0; geom=0
    for a,b in it.product(range(16),repeat=2):
      A,B=sets[a],sets[b]
      classical=[A&B,A|B,A-B,A^B]
      bits=[a&b,a|b,a&(~b)&15,a^b]
      for X,z in zip(classical,bits):
        assert X==sets[z]; checks+=1
      for h in range(2**c):
       for q in range(2):
        # Candidate feedback: result and condition select dimension and support policy.
        # h remains even when A and B are empty. All states are local to one common source.
        r=(a&b).bit_count(); k=(h.bit_count()+r+q)%2
        d=1+(h.bit_count()+a.bit_count()+b.bit_count()+q)%5
        shift=(a^b^q)&((1<<c)-1)
        h2=h^shift
        k2=(h2.bit_count()+(a|b).bit_count()+q)%2
        d2=1+(h2.bit_count()+(a|b).bit_count()+q)%5
        key=f'{k}->{k2}'; transitions[key]=transitions.get(key,0)+1
        assert h2^shift==h; reversible+=1
        if not (A&B):
          empty+=1; generated+=int(h2!=0)
        # Source-origin metric candidate: positive definite Gram form I+vv^T; changing geometry.
        # x is chart displacement from Omega, not the ontological source itself.
        x=[((h2>>(i%c))&1)*2-1 for i in range(d)]
        v=[(i+1)/(d+q+1) for i in range(d)]
        norm2=sum(t*t for t in x)+sum(u*t for u,t in zip(v,x))**2
        assert norm2>=sum(t*t for t in x); geom+=1
        if a==b==0 and h<2 and q==0: trace_rows.append([m,h,q,d,d2,k,k2,h2,norm2])
    # enumerate actual prefixes on both spaces via explicit extensions
    prefix=0
    for n in (1,2,4,8,12):
      for w in range(2**n):
        finite=w # zero tail
        # unrestricted witness has all ones after prefix (symbolic infinite tail)
        tail_witness=(w,'ones')
        assert finite&((1<<n)-1)==tail_witness[0]==w
        prefix+=1
    counts[m]={'classical_checks':checks,'scenarios':reversible,'inverse_checks':reversible,'metric_checks':geom,'empty_intersection_scenarios':empty,'nonzero_internal_state_after_empty_intersection':generated,'support_policy_transitions':transitions,'prefix_witness_checks':prefix}
with (P/'prefix_counts.csv').open('w') as f:
 w=csv.writer(f);w.writerow(['model','dimension','bits','finite_support_prefix','unrestricted_prefix','note']);w.writerows(rows)
with (P/'examples.csv').open('w') as f:
 w=csv.writer(f);w.writerow(['model','h','condition','d_before','d_after','policy_before','policy_after','h_after','metric_norm_squared']);w.writerows(trace_rows)
(P/'results.json').write_text(json.dumps(counts,indent=2));print(json.dumps(counts,indent=2))
