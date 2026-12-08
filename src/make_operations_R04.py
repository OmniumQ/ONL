from pathlib import Path
from fractions import Fraction as F
import csv, math, sys
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Wedge, Circle
from matplotlib.lines import Line2D
ROOT=Path(__file__).resolve().parents[1]; OUT=ROOT/'figures'/'operations_R04';OUT.mkdir(exist_ok=True)
plt.rcParams.update({'font.family':'DejaVu Sans','svg.fonttype':'path','font.size':11})
INK='#18364e'; TEAL='#087e83'; ORANGE='#b95c36'; GRAY='#dce4e9'; PURPLE='#78538a'
def save(fig,name):
 for ext in ('png','svg'):fig.savefig(OUT/(name+'.'+ext),dpi=180,bbox_inches='tight',facecolor='white')
 plt.close(fig)
def core(ax,sub):
 ax.add_patch(Circle((0,0),.31,fc=INK,ec=TEAL,lw=1.5,zorder=5));ax.text(0,.07,r'$\Omega_0$',ha='center',va='center',fontsize=20,color='white',zorder=6);ax.text(0,-.07,'−0  |  +0',ha='center',color='white',fontsize=9,zorder=6);ax.text(0,-.19,sub,ha='center',color='white',fontsize=9,zorder=6)
def calc(op,a,b,c):
 if op=='addition':return F(a+b+c)
 if op=='subtraction':return F(a-b-c)
 if op=='multiplication':return F((a+c)*(b+c)-c)
 return F(a+c,b+c)-c if b+c else None
ops={'addition':('Toplama','Addition','a+b+χ'),'subtraction':('Çıkarma','Subtraction','a−b−χ'),'multiplication':('Dinamik çarpım','Dynamic multiplication','(a+χ)(b+χ)−χ'),'division':('Koşullu bölüm','Conditional division','(a+χ)/(b+χ)−χ')}
with (OUT/'exact_operations.csv').open('w',newline='') as f:
 w=csv.writer(f);w.writerow(['operation','chi','A','B','result','status'])
 for op in ops:
  for c in (-1,0,1,2):
   for a in range(-2,11):
    for b in range(-2,11):
     v=calc(op,a,b,c);w.writerow([op,c,a,b,str(v) if v is not None else '', 'defined' if v is not None else 'singular'])
for lang in ('tr','en'):
 tr=lang=='tr'
 for op,(tt,en,formula) in ops.items():
  fig,axes=plt.subplots(1,3,figsize=(17,6.8));fig.suptitle('ONL-AR / ONL-MT — '+(tt if tr else en),fontsize=20,color=INK,weight='bold',y=.97)
  for ax,c in zip(axes,(-1,1,2)):
   ax.set_aspect('equal');ax.axis('off');ax.set_xlim(-1.28,1.28);ax.set_ylim(-1.28,1.28); ax.set_title(f'χ = {c}',fontsize=14,color=INK)
   # 7 signed operands, angular sectors are B, rings A, exact rational labels.
   for i,a in enumerate(range(-1,6)):
    for j,b in enumerate(range(-1,6)):
     th=90-j*360/7;step=360/7; lo=.34+i*.115;hi=lo+.115; v=calc(op,a,b,c);col=PURPLE if v is None else GRAY if v==0 else TEAL if v>0 else ORANGE
     ax.add_patch(Wedge((0,0),hi,th-step/2,th+step/2,width=.114,fc=col,alpha=.30 if v is not None and v!=0 else .65,ec='white',lw=.7));r=(lo+hi)/2;theta=math.radians(th);ax.text(r*math.cos(theta),r*math.sin(theta),str(v) if v is not None else '×',ha='center',va='center',fontsize=8.2,color=INK,weight='medium')
   for j,b in enumerate(range(-1,6)):
    theta=math.radians(90-j*360/7);ax.text(1.21*math.cos(theta),1.21*math.sin(theta),f'B={b}',ha='center',va='center',fontsize=10,color=INK)
   core(ax,f'χ={c}')
   ax.text(0,-1.24,'A: −1 → 5 '+('içten dışa' if tr else 'inside out'),ha='center',fontsize=10,color=INK)
  fig.text(.5,.11,formula,ha='center',fontsize=15,color=INK)
  fig.text(.5,.06,('Radyal halkalar A, açısal sektörler B; × = tanımsız. Açılar ve yarıçaplar görsel indekslerdir.' if tr else 'Rings encode A, sectors encode B; × = undefined. Angles and radii are visual indices.'),ha='center',fontsize=11,color=INK)
  fig.legend(handles=[Line2D([0],[0],marker='s',color='white',markerfacecolor=c,label=l,markersize=12) for c,l in [(TEAL,'Pozitif' if tr else 'Positive'),(ORANGE,'Negatif' if tr else 'Negative'),(GRAY,'Sıfır' if tr else 'Zero'),(PURPLE,'Tekil' if tr else 'Singular')]],loc='lower center',ncol=4,frameon=False,bbox_to_anchor=(.5,.005))
  fig.subplots_adjust(top=.87,bottom=.17,wspace=.04);save(fig,op+'_'+lang)
 # source sorting example taken directly from original README
 sys.path.insert(0,str(ROOT/'experiments/10_ONL_SORT/original'));from onl_sort import Source,Model,onl_sort
 records=[Source((0,2,0),(0,0,0),(0,0),0),Source((0,-1,3),(0,0,0),(0,0),1)]
 m=Model(records,0); assert onl_sort(records,condition=0)==[1,0]
 fig,ax=plt.subplots(figsize=(9,8));ax.set_aspect('equal');ax.axis('off');ax.set_xlim(-1.55,1.55);ax.set_ylim(-1.43,1.43);ax.set_title('ONL-SORT — '+('Kaynakların sıralanması' if tr else 'Ordering source records'),fontsize=19,weight='bold',color=INK,pad=15)
 for r in (.57,.96,1.28):ax.add_patch(Circle((0,0),r,fill=False,ec='#c5d1d9',ls='--'))
 for j,(theta,label) in enumerate([(150,'A: (0, 2, 0)'),(30,'B: (0, −1, 3)')]):
  t=math.radians(theta);x,y=.96*math.cos(t),.96*math.sin(t);ax.plot([0,x],[0,y],color=TEAL,lw=2);ax.text(x,y,label,ha='center',bbox=dict(boxstyle='round,pad=.5',fc='white',ec=TEAL),color=INK,fontsize=13)
 ax.text(0,.58,'p(0) = 0; 0',ha='center',bbox=dict(fc='white',ec='none'),color=INK,fontsize=12)
 ax.text(0,-.62,'(−1, 3) < (2, 0)',ha='center',bbox=dict(fc='white',ec='none'),fontsize=14,color=INK)
 for x,label in [(-.62,'1 · B'),(.62,'2 · A')]:
  ax.plot([0,x],[0,-.98],color=TEAL,lw=2);ax.text(x,-.98,label,ha='center',bbox=dict(boxstyle='round,pad=.6',fc='#e5f4f1',ec=TEAL),fontsize=15,color=INK)
 core(ax,'t = 0');fig.text(.5,.035,('Eşit görünür değer → türev anahtarı → B, A. Kalan kaynak anahtarları etkinleşmez.' if tr else 'Equal visible values → derivative key → B, A. Remaining source keys need not activate.'),ha='center',fontsize=11,color=INK);save(fig,'sorting_trace_'+lang)
 # aggregate actual six stages from benchmark, radial bars with explicit counts
 rows=list(csv.DictReader((ROOT/'experiments/10_ONL_SORT/original/benchmark.csv').open()));counts=[sum(int(r[f'R_stage_{i}']) for r in rows) for i in range(6)]; assert sum(counts)==sum(int(r['sort_keys']) for r in rows)
 fig,ax=plt.subplots(figsize=(9,8));ax.set_aspect('equal');ax.axis('off');ax.set_xlim(-1.65,1.65);ax.set_ylim(-1.45,1.45);ax.set_title('ONL-SORT — '+('Kaynak anahtarı aktivasyonu' if tr else 'Source key activation'),fontsize=18,weight='bold',color=INK,pad=16)
 names=['Skaler','Jet','Etkileşim','Metrik','Topoloji','Kuantum'] if tr else ['Scalar','Jet','Interaction','Metric','Topology','Quantum']
 for i,(n,v) in enumerate(zip(names,counts)):
  t=math.radians(90-i*60);length=.37+.77*v/max(counts);ax.plot([.35*math.cos(t),length*math.cos(t)],[.35*math.sin(t),length*math.sin(t)],color=TEAL,lw=10,solid_capstyle='round');ax.text(1.3*math.cos(t),1.3*math.sin(t),f'{i+1}. {n}\n{v:,}',ha='center',va='center',color=INK,fontsize=11)
 core(ax,'72');fig.text(.5,.035,('72 kayıtlı benchmark senaryosu; toplam etkin anahtar çağrısı: ' if tr else '72 archived benchmark scenarios; total active key calls: ')+f'{sum(counts):,}',ha='center',fontsize=11,color=INK);save(fig,'sorting_stages_'+lang)
with (OUT/'sorting_stages.csv').open('w',newline='') as f:
 w=csv.writer(f);w.writerow(['stage','calls']);w.writerows(enumerate(counts))
