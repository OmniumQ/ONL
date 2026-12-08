from pathlib import Path
from collections import defaultdict
from itertools import product
from fractions import Fraction
import csv
import numpy as np
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch, Circle
R=Path(__file__).resolve().parents[2]
S=R/'research/2026-12-07/original'
L=R/'research/2026-12-08/original'
mods=[('SOURCE_NUMBER', 'Kaynak Sayı', 'Source Number'), ('ONL_LAW_001', 'Kurucu işlem yasası', 'Foundational operation law'), ('ONL_AR', 'Aritmetik', 'Arithmetic'), ('ONL_NULL', 'Kaynak durumları', 'Source states'), ('ONL_MT', 'Dinamik çarpım', 'Dynamic multiplication'), ('ONL_SR', 'Bilgi geri kazanımı', 'Source recovery'), ('ONL_QD', 'Kuantumsal bölüm', 'Quantum division'), ('ONL_SIM', 'Kaynak indeksleme', 'Source indexing'), ('ONL_AS', 'Adaptif kaynak', 'Adaptive sources'), ('ONL_RAD', 'Dinamik rank', 'Dynamic rank'), ('ONL_SORT', 'Kaynak sıralaması', 'Source sorting')]
# scientific plot assets, all axes are source components, source conditions or actual ONL output data; original plots retained.
D=R/'figures'/'ucm';D.mkdir(exist_ok=True)
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'axes.spines.top':False,'axes.spines.right':False,'figure.facecolor':'white','axes.facecolor':'white'})
C='#146A78'; DARK='#17354D'; GOLD='#C48232'; GRAY='#526778'
def save(fig,name,lang):
 for ext in ['png','svg']:fig.savefig(D/f'{name}_{lang.lower()}.{ext}',dpi=180,bbox_inches='tight',facecolor='white')
 plt.close(fig)
def box(ax,x,y,ww,hh,s,fc='#edf5f7',fs=10):
 ax.add_patch(FancyBboxPatch((x,y),ww,hh,boxstyle='round,pad=0.012',fc=fc,ec=C,lw=1.1));ax.text(x+ww/2,y+hh/2,s,ha='center',va='center',fontsize=fs,color=DARK)
def arr(ax,a,b,style='-|>'):
 ax.add_patch(FancyArrowPatch(a,b,arrowstyle=style,mutation_scale=12,lw=1.1,color=GRAY))
def diagram(title):
 fig,ax=plt.subplots(figsize=(10,7));ax.set(xlim=(0,1),ylim=(0,1));ax.axis('off');ax.set_title(title,fontsize=19,color=DARK,pad=15);return fig,ax
for lang in ['TR','EN']:
 tr=lang=='TR'; f,a=diagram('ONL-UCM · Birleşik kaynak mimarisi' if tr else 'ONL-UCM · Unified source architecture')
 box(a,.31,.86,.38,.09,'Ω₀  ·  '+('Kaynak Sayı' if tr else 'Source Number'));box(a,.31,.72,.38,.08,'ONL-LAW-001');arr(a,(.5,.86),(.5,.80))
 for i,(k,t,e) in enumerate(mods[2:10]):
  x=.035+(i%4)*.24;y=.54-(i//4)*.13;box(a,x,y,.21,.10,k.replace('_','-')+'\n'+(t if tr else e),fs=9)
 arr(a,(.5,.72),(.5,.65));box(a,.22,.24,.56,.10,'ONL-UCM\n'+('Birleşik Hesaplamalı Matematik' if tr else 'Unified Computational Mathematics'));arr(a,(.5,.41),(.5,.34));box(a,.05,.08,.41,.09,'ONL-UCM-P\n'+('Olumlu sonuçlar' if tr else 'Positive results'));box(a,.54,.08,.41,.09,'ONL-UCM-N\n'+('Olumsuz sonuçlar ve sınırlar' if tr else 'Negative results and limits'));arr(a,(.35,.24),(.25,.17));arr(a,(.65,.24),(.75,.17));a.text(.5,.012,'↺ '+('Dinamik geri besleme' if tr else 'Dynamic feedback'),ha='center',color=C,fontsize=12);save(f,'01_architecture',lang)
 f,a=diagram('ONL · Tek merkez, yönler ve kaynak durumları' if tr else 'ONL · One centre, directions and source states');a.set_aspect('equal');a.add_patch(Circle((.5,.5),.28,fill=False,ls='--',ec=GRAY));a.add_patch(Circle((.5,.5),.07,fc='#edf5f7',ec=C,lw=2));a.text(.5,.5,'Ω₀',ha='center',va='center',fontsize=19,color=DARK)
 for i,label in enumerate(['ℝ','ℂ','ℤ','ℚ','ℕ','ℍ','ℋ','𝒯']):
  t=2*np.pi*i/8;x=.5+.28*np.cos(t);y=.5+.28*np.sin(t);arr(a,(.5+.075*np.cos(t),.5+.075*np.sin(t)),(x,y));a.text(.5+.35*np.cos(t),.5+.35*np.sin(t),label,ha='center',va='center',fontsize=15,color=C)
 a.text(.46,.57,'−0',ha='center');a.text(.54,.57,'+0',ha='center');a.text(.5,.05,'İçsel yönler aynı merkeze aittir.' if tr else 'Directional states share one centre.',ha='center');save(f,'02_source',lang)
 f,a=plt.subplots(figsize=(8,6));v=np.array([[(i+1)*(j+1)-1 for j in range(6)] for i in range(6)]);im=a.imshow(v,cmap='Blues');a.set(xticks=range(6),yticks=range(6),xlabel='B',ylabel='A',title='ONL-MT · χ=1 · '+('Koşullu çarpım' if tr else 'Contextual multiplication'))
 for i,j in product(range(6),repeat=2):a.text(j,i,str(v[i,j]),ha='center',va='center',color='white' if v[i,j]>20 else DARK)
 save(f,'03_multiplication',lang)
 f,a=plt.subplots(figsize=(8,6));v=np.array([[float(Fraction(i+1,j+1)-1) for j in range(6)] for i in range(6)]);a.imshow(v,cmap='RdBu_r');a.set(xticks=range(6),yticks=range(6),xlabel='B',ylabel='A',title='ONL-AR · χ=1 · '+('Koşullu bölüm' if tr else 'Contextual division'))
 for i,j in product(range(6),repeat=2):a.text(j,i,str(Fraction(i+1,j+1)-1),ha='center',va='center',color=DARK if abs(v[i,j])<3 else 'white')
 save(f,'04_division',lang)
 f,a=diagram('ONL-NULL · '+('Sıfır izdüşümü, korunmuş kaynak' if tr else 'Zero projection, retained source'));box(a,.25,.74,.50,.13,'N = 3E, E² = 2I');box(a,.05,.47,.41,.12,'π(N)=0');box(a,.54,.47,.41,.12,'N≠0,  E-component = 3');arr(a,(.42,.74),(.25,.59));arr(a,(.58,.74),(.75,.59));box(a,.25,.22,.50,.13,'N²=18I,  N⁻¹=E/6');arr(a,(.75,.47),(.60,.35));a.text(.5,.08,'6/N=E  ·  EN=6I',ha='center',fontsize=15,color=C);save(f,'05_null',lang)
 f,a=diagram('ONL-SR · '+('İki kanallı kaynak korunumu' if tr else 'Two-channel source retention'));box(a,.25,.78,.50,.10,'ψ');box(a,.05,.50,.41,.12,'Fψ');box(a,.54,.50,.41,.12,'Dψ');arr(a,(.4,.78),(.25,.62));arr(a,(.6,.78),(.75,.62));box(a,.25,.22,.50,.13,'J†Jψ = F†Fψ + D†Dψ = ψ');arr(a,(.25,.50),(.4,.35));arr(a,(.75,.50),(.6,.35));a.text(.5,.08,'D = √(I − F†F)  ·  ||F|| ≤ 1',ha='center',fontsize=13,color=C);save(f,'06_recovery',lang)
 f,a=plt.subplots(figsize=(8,4.5));alpha=np.linspace(0,1,101)
 for ll in [1,3,6,12]:a.plot(alpha,ll*(2*alpha-1),label=f'L={ll}',lw=2)
 a.axhline(0,color=GRAY,lw=.7);a.set(xlabel='α · '+('kaynak durumu' if tr else 'source state'),ylabel='⟨AB⁻¹⟩',title='ONL-QD · ⟨A⟩=⟨B⟩=0');a.legend();a.grid(alpha=.2);save(f,'07_quantum_division',lang)
 f,a=plt.subplots(figsize=(8,4));rr=list(csv.DictReader((L/'ONL_UCM_UYGULAMA_R1/qft.csv').open()))
 for n in [8,16,32,64]:
  q=[r for r in rr if int(r['n'])==n and float(r['m'])==.5];a.plot([int(r['separation']) for r in q],[float(r['sign_division']) for r in q],'o-',label=f'N={n}')
 a.set(xlabel='r · '+('kaynak ayrımı' if tr else 'source separation'),ylabel='⟨NᵢNⱼ⁻¹⟩',title='ONL-QD · '+('Serbest alan örgüsü (m=0.5)' if tr else 'Free field lattice (m=0.5)'));a.legend();a.grid(alpha=.2);save(f,'08_qft',lang)
 f,a=plt.subplots(figsize=(9,3));a.set(xlim=(-.3,3.3),ylim=(-.7,1.2));a.axis('off');a.set_title('ONL-SIM · '+('Sıra ve tamamlanan miktar' if tr else 'Ordinal and completed quantity'),color=DARK,fontsize=16)
 for i in range(4):a.scatter(i,0,s=180,color=C);a.text(i,-.30,f'n={i}',ha='center');a.text(i,.28,f'r={i+1}',ha='center')
 for i in range(3):arr(a,(i+.1,0),(i+.9,0));a.text(i+.5,.68,'h',ha='center',color=GRAY)
 a.text(0,-.57,'Ω₀ / o',ha='center',color=C);save(f,'09_indexing',lang)
 f,a=diagram('ONL-SORT · '+('Kaynak ön ek sınıflarının rafinesi' if tr else 'Source-prefix class refinement'));box(a,.15,.78,.70,.12,'Ω₀ · J₀(A)=(0,2,0), J₀(B)=(0,−1,3)');box(a,.25,.55,.50,.10,'π(A)=π(B)=0');arr(a,(.5,.78),(.5,.65));box(a,.06,.31,.40,.12,'J₀(B)=(0,−1,3)');box(a,.54,.31,.40,.12,'J₀(A)=(0,2,0)');arr(a,(.42,.55),(.26,.43));arr(a,(.58,.55),(.74,.43));box(a,.25,.08,.50,.12,'B ≺ A');arr(a,(.26,.31),(.4,.20));arr(a,(.74,.31),(.6,.20));save(f,'10_sort_refinement',lang)
 f,a=plt.subplots(figsize=(8,4.5));rr=list(csv.DictReader((S/'ONL_DENEY10_FINAL/benchmark.csv').open()));vals=[sum(int(r[f'R_stage_{i}']) for r in rr) for i in range(6)];a.bar(range(6),vals,color=[C]*6);a.set(xticks=range(6),xlabel='ONL '+('kaynak aşaması' if tr else 'source stage'),ylabel=('Etkin kayıt sayısı' if tr else 'Active record count'),title='ONL-SORT · '+('72 senaryoda adaptif anahtar etkinliği' if tr else 'Adaptive key activity across 72 scenarios'));a.ticklabel_format(axis='y',style='plain');a.grid(axis='y',alpha=.2);save(f,'11_sort_activity',lang)
 f,a=plt.subplots(figsize=(8,4));x=[3,2,1];a.bar(['S₁','S₂','S₃'],x,color=[C,C,'#b5c5cf']);a.set(ylabel='||yᵢ||',title='ONL-AS · ε=1 · '+('Etkin kaynak örneği' if tr else 'Active source example'));a.text(2,1.1,'passive / pasif',ha='center');a.grid(axis='y',alpha=.2);save(f,'12_adaptive',lang)
 f,a=plt.subplots(figsize=(8,4.5));rr=list(csv.DictReader((L/'ONL_RAD_R1/rank_trace.csv').open()));seen=defaultdict(list)
 for r in rr:seen[r['method']].append(r)
 for name,rs in seen.items():
  if 'RAD' in name.upper():a.step([float(r['t']) for r in rs],[float(r['rank']) for r in rs],where='post',label=name,lw=2,color=C)
 a.set(xlabel='t',ylabel='r(t)',title='ONL-RAD · '+('Kayıtlı kaynak rankı' if tr else 'Recorded source rank'));a.grid(alpha=.2);a.legend();save(f,'13_rank',lang)
 f,a=plt.subplots(figsize=(8,4.5));rr=list(csv.DictReader((L/'ONL_RAD_R2/defect.csv').open()));
 for k in sorted({int(r['k']) for r in rr}):
  q=[r for r in rr if int(r['k'])==k];a.plot([int(r['n']) for r in q],[float(r['factor_seconds']) for r in q],'o-',label=f'k={k}')
 a.set(xlabel='n · '+('kaynak boyutu' if tr else 'source dimension'),ylabel='s',yscale='log',title='ONL-RAD · '+('Faktörlü normal kusur çekirdeği' if tr else 'Factored normal defect kernel'));a.grid(alpha=.2);a.legend();save(f,'14_defect',lang)
 f,a=diagram('ONL-UCM · '+('Tersine mühendislik ve geri besleme' if tr else 'Reverse engineering and feedback'))
 labels=['Mevcut problem','Tersine mühendislik','Ω₀ · ONL-UCM','Analitik / sayısal denetim'] if tr else ['Existing problem','Reverse engineering','Ω₀ · ONL-UCM','Analytical / numerical checks']
 for i,t in enumerate(labels):
  y=.83-i*.15;box(a,.25,y,.50,.10,t)
  if i:arr(a,(.5,y+.15),(.5,y+.10))
 box(a,.06,.17,.40,.10,'ONL-UCM-P');box(a,.54,.17,.40,.10,'ONL-UCM-N');arr(a,(.4,.38),(.26,.27));arr(a,(.6,.38),(.74,.27));box(a,.25,.01,.50,.10,'Ω₀ · '+('Dinamik geri besleme' if tr else 'Dynamic feedback'));arr(a,(.26,.17),(.4,.11));arr(a,(.74,.17),(.6,.11));save(f,'15_feedback',lang)
