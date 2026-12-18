import numpy as np, csv, json
import matplotlib.pyplot as plt
from pathlib import Path
out=Path(__file__).parent
# Deney 10 jet farkı ve kuplajı: p=a+bx+cx², q=d+ex+fx², t=0
rows=[]
for b in range(-10,11):
 for c in range(-10,11):
  if b==c==0: continue
  # N=(0,b,c), q=(2,1,0); Nq=(0,2b,b+2c)
  r=np.hypot(b,c); theta=np.arctan2(c,b)
  for h in [-.2,-.1,.1,.2]:
   exact=b*h+c*h*h; recon=r*np.cos(theta)*h+r*np.sin(theta)*h*h
   rows.append([b,c,h,r,theta,exact,recon,abs(exact-recon),2*b,b+2*c])
with open(out/'results.csv','w') as f:
 w=csv.writer(f); w.writerow(['b','c','h','radius','angle_rad','shock_response','polar_response','error','coupled_b','coupled_c']);w.writerows(rows)
# Quadratic AR null: N=bE, N²=b²tau I; exact integer check
checks=0
for b in range(-10,11):
 if b==0:continue
 for tau in range(-10,11):
  assert (b*b*tau)==b*(b*tau);checks+=1
# polar response null rays h=.1
fig,ax=plt.subplots(subplot_kw={'projection':'polar'},figsize=(7,7)); a=np.array(rows)[::4]; ax.scatter(a[:,4],a[:,3],c=a[:,0]*.1+a[:,1]*.01,cmap='coolwarm',s=15); ang=np.arctan2(-1,.1) # b=-h*c, vector (b,c) perpendicular to (1,h)
ang=np.arctan2(1,-.1)
for t in [ang,ang+np.pi]: ax.plot([t,t],[0,15],color='black',ls='--')
ax.set_title('ONL-FM: sıfır izdüşümlü jetler; renk: %10 şok tepkisi'); ax.text(0,0,'Ω₀',ha='center');fig.savefig(out/'radial.png',dpi=160,bbox_inches='tight');plt.close(fig)
summary={'jet_cases':len(rows),'max_error':max(r[7] for r in rows),'quadratic_checks':checks,'nonzero_jets':440,'coupling_determinant':4}
(out/'summary.json').write_text(json.dumps(summary,indent=2));print(summary)
