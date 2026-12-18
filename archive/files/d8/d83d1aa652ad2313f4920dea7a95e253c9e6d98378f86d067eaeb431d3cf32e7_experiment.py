import numpy as np, matplotlib.pyplot as plt, csv, json
from pathlib import Path
p=Path(__file__).parent
rows=[]
for b in [1,2,4,8]:
 for q in np.linspace(0,2,401):
  s=q/(4*b); tau=1-q; w=np.sqrt(complex(tau)); z=(1-w)/(2*b)
  E=np.array([[0.,tau],[1.,0.]])
  Z=(np.eye(2)-E)/(2*b)
  err=np.max(abs(b*Z@Z-Z+s*np.eye(2)))
  u=max(0,s-1/(4*b)); zr=(1-np.sqrt(max(0,tau)))/(2*b)
  rows.append([b,q,s,tau,w.real,w.imag,z.real,z.imag,np.linalg.norm(E,'fro'),err,u,zr])
with open(p/'results.csv','w') as f:
 w=csv.writer(f);w.writerow('beta q s tau root_real root_imag z_real z_imag E_norm residual u z_reel'.split());w.writerows(rows)
fig,ax=plt.subplots(subplot_kw={'projection':'polar'},figsize=(8,8))
for a,label,c in [(0,'Reel +', 'tab:blue'),(np.pi,'Reel −','tab:blue'),(np.pi/2,'Kompleks +','tab:orange'),(3*np.pi/2,'Kompleks −','tab:orange')]:
 ax.plot(np.full(101,a),np.sqrt(np.linspace(0,1,101)),color=c,lw=3,label=label)
 ax.scatter([a],[1],color=c,s=35)
ax.scatter([0],[0],c='black',s=60,zorder=10);ax.annotate('Ω₀: τ=0\nE²=0, E≠0',xy=(0,0),xytext=(.52,.36),textcoords='axes fraction',bbox=dict(fc='white',alpha=.9))
ax.set_rticks([.25,.5,.75,1]);ax.set_title('ONL-FM: merkezlenmiş kök kaynağı w = 1 − 2βz\nYarıçap = √|τ|; açı = arg(w)',pad=25);ax.legend(loc='lower center',bbox_to_anchor=(.5,-.14),ncol=2);fig.savefig(p/'ONL_kok_geometrisi.png',dpi=180,bbox_inches='tight');plt.close(fig)
fig,ax=plt.subplots(subplot_kw={'projection':'polar'},figsize=(8,8)); t=np.linspace(0,np.pi/2,201,endpoint=False); r=np.ones_like(t);ax.plot(t,r,lw=3);ax.scatter([0,np.pi/2],[1,1]);ax.set_rticks([.5,1]);ax.set_ylim(0,1.25);ax.set_title('ONL-FM: projektif dinamik açı\nθ(t)=√(βδ)t, başlangıç y=0',pad=20);ax.annotate('Sonlu reel durum',xy=(0,1),xytext=(.58,.27),textcoords='axes fraction');ax.annotate('Projektif sonsuzluk',xy=(np.pi/2,1),xytext=(.15,.9),textcoords='axes fraction');fig.savefig(p/'ONL_dinamik_aci.png',dpi=180,bbox_inches='tight');plt.close(fig)
summary={'cases':len(rows),'max_residual':max(r[9] for r in rows),'critical_cases':sum(r[3]==0 for r in rows),'min_E_norm':min(r[8] for r in rows),'beta4_s0.1':{'delta':.0375,'blowup_time_y0':np.pi/(2*np.sqrt(.15)),'angular_velocity':np.sqrt(.15)}}
(p/'summary.json').write_text(json.dumps(summary,indent=2,default=lambda x:x.item()));print(summary)
