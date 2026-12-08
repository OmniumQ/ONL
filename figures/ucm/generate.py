from pathlib import Path
import zipfile, shutil, csv, json, hashlib, math, re
from fractions import Fraction
import numpy as np
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Circle, Wedge
R=Path(__file__).resolve().parents[2]
D=R/'figures/ucm'; S=R/'research/2026-12-07/original'; L=R/'research/2026-12-08/original'
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'svg.fonttype':'path'})
INK='#17354d';TEAL='#157d80';GOLD='#b66c41';GRAY='#8797a5'; PALE='#eaf1f5'; PURPLE='#78538a'
def rows(p):return list(csv.DictReader(Path(p).open()))
def base(title, note, size=(8.7,8.4)):
 f,a=plt.subplots(figsize=size);f.patch.set_facecolor('white');a.set_aspect('equal');a.set_xlim(-1.5,1.5);a.set_ylim(-1.46,1.46);a.axis('off');a.set_title(title,fontsize=15,weight='bold',color=INK,pad=12);f.text(.5,.035,note,ha='center',va='bottom',fontsize=9,color=INK,wrap=True)
 for r in [.39,.68,.98,1.20]:a.add_patch(Circle((0,0),r,fill=False,ec='#cad5de',lw=.7,ls='--'))
 return f,a
def center(a,sub=''):
 a.add_patch(Circle((0,0),.235,fc=INK,ec=TEAL,lw=2,zorder=8));a.text(0,.055,'$\\Omega_0$',ha='center',va='center',fontsize=24,color='white',zorder=9);a.text(0,-.085,'−0   |   +0',ha='center',va='center',fontsize=10,color='white',zorder=9)
 if sub:a.text(0,-.30,sub,ha='center',va='top',fontsize=9,color=INK,zorder=10,bbox=dict(fc='white',ec='none',pad=1))
def save(f,path):
 for ext in ['png','svg']:f.savefig(str(path)+'.'+ext,dpi=175,bbox_inches='tight',pad_inches=.23,facecolor='white')
 plt.close(f)
def nodes(title,note,labels,sub='',colors=None):
 f,a=base(title,note);n=len(labels)
 for i,s in enumerate(labels):
  t=np.pi/2-2*np.pi*i/n;x,y=1.00*np.cos(t),1.00*np.sin(t);c=colors[i] if colors else TEAL
  a.plot([0,x],[0,y],color=c,lw=1.2,alpha=.65);a.scatter([x],[y],s=50,color=c,zorder=4);a.text(x*1.13,y*1.13,s,ha='center',va='center',fontsize=10 if n<10 else 8.5,color=INK,bbox=dict(boxstyle='round,pad=.35',fc='white',ec=c,lw=.8),zorder=5)
 center(a,sub);return f
# Radial values: exact labels, angle is an index, length scaled separately within each graphic.
def radial(title,note,labels,series,sub='', log=False):
 f,a=base(title,note);N=len(labels);flat=[float(v) for _,vs in series for v in vs];scale=max([abs(v) for v in flat]+[1e-30]);colors=[TEAL,GOLD,PURPLE,GRAY]
 for i,label in enumerate(labels):
  t=np.pi/2-2*np.pi*i/N;a.plot([.27*np.cos(t),1.18*np.cos(t)],[.27*np.sin(t),1.18*np.sin(t)],color='#d5dee5',lw=.7)
  for j,(name,vs) in enumerate(series):
   v=float(vs[i]); tt=t+(j-(len(series)-1)/2)*min(.13,1.2/N);rr=.34+.72*(math.log1p(abs(v)/scale*1000)/math.log1p(1000) if log else abs(v)/scale);col=colors[j%len(colors)];a.plot([.31*np.cos(tt),rr*np.cos(tt)],[.31*np.sin(tt),rr*np.sin(tt)],lw=max(1,4-0.3*len(series)),color=col,ls='--' if v<0 else '-');a.scatter(rr*np.cos(tt),rr*np.sin(tt),s=18,color=col)
  a.text(1.29*np.cos(t),1.29*np.sin(t),label if N<=20 or i%math.ceil(N/16)==0 else '',ha='center',va='center',fontsize=8 if N>12 else 9,color=INK)
 center(a,sub);f.legend([plt.Line2D([0],[0],color=colors[j%len(colors)],lw=3) for j in range(len(series))],[name for name,_ in series],loc='lower center',bbox_to_anchor=(.5,.065),ncol=min(4,len(series)),frameon=False,fontsize=9)
 # exact underlying values stored for every radial dataset
 return f
def values_file(path,labels,series):
 with path.with_suffix('.csv').open('w') as f:
  w=csv.writer(f);w.writerow(['source_index']+[s[0] for s in series]);w.writerows([[l]+[v[i] for _,v in series] for i,l in enumerate(labels)])
def draw_data(path,title,note,labels,series,sub='',log=False):
 values_file(path,labels,series);save(radial(title,note,labels,series,sub,log),path)
def table(path,op,lang):
 tr=lang=='tr';f,a=base('ONL-MT · χ=1 · '+(('Koşullu çarpım' if op=='mul' else 'Koşullu bölüm') if tr else ('Contextual multiplication' if op=='mul' else 'Contextual division')), 'Halkalar A=0…5 (içten dışa), sektörler B=0…5; açı/yarıçap yalnızca kodlama.' if tr else 'Rings A=0…5 (inside out), sectors B=0…5; angles/radii are display coordinates.')
 for i in range(6):
  for j in range(6):
   v=Fraction((i+1)*(j+1)-1) if op=='mul' else Fraction(i+1,j+1)-1
   r1=.29+i*.15;r2=r1+.145;t1=90-j*60-30;t2=t1+60;c=TEAL if v>0 else GOLD if v<0 else GRAY
   a.add_patch(Wedge((0,0),r2,t1,t2,width=r2-r1,facecolor=c,alpha=.22+.40*min(abs(float(v))/(35 if op=='mul' else 5),1),edgecolor='white',lw=1));t=math.radians((t1+t2)/2);r=(r1+r2)/2;a.text(r*np.cos(t),r*np.sin(t),str(v),ha='center',va='center',color=INK,fontsize=10)
 for j in range(6):
  t=math.radians(90-j*60);a.text(1.34*np.cos(t),1.34*np.sin(t),f'B={j}',ha='center',va='center',weight='bold',color=INK)
 center(a);f.text(.5,.075,'χ = 1   |   '+('Yeşil: pozitif · Turuncu: negatif · Gri: sıfır' if tr else 'Teal: positive · Orange: negative · Grey: zero'),ha='center',fontsize=9,color=INK);save(f,path)
 values_file(path,[f'A={i}' for i in range(6)],[(f'B={j}',[str(Fraction((i+1)*(j+1)-1) if op=='mul' else Fraction(i+1,j+1)-1) for i in range(6)]) for j in range(6)])
for lang in ['tr','en']:
 tr=lang=='tr';t=lambda x,y:x if tr else y
 note=t('Tek merkezli şematik kaynak temsili; açılar fiziksel koordinat değildir.','Single-centre schematic source representation; angles are not physical coordinates.')
 data_note=t('Özgün değerler eşlik eden CSV’de; radyal uzunluk normalize, açı indeks, kesikli çizgi negatif.','Exact values in companion CSV; radius normalized, angle indexes sources, dashed marks negative.')
 def nd(name,title,labels,sub='',colors=None):save(nodes(title,note,labels,sub,colors),D/f'{name}_{lang}')
 def rd(name,title,labels,series,sub='',log=False):draw_data(D/f'{name}_{lang}',title,data_note,labels,series,sub,log)
 nd('01_architecture','ONL-UCM · '+t('Birleşik kaynak mimarisi','Unified source architecture'),['ONL-LAW-001','ONL-AR','ONL-NULL','ONL-MT','ONL-SR','ONL-QD','ONL-SIM','ONL-AS','ONL-RAD','ONL-SORT','UCM-P','UCM-N'],'ONL-UCM')
 nd('02_source','ONL · '+t('Sonsuz kaynak ailesi','Infinite source family'),['ℕ','ℤ','ℚ','ℝ','ℂ','ℍ','Hilbert','Tensor'],t('Tek merkez','One centre'))
 table(D/f'03_multiplication_{lang}','mul',lang);table(D/f'04_division_{lang}','div',lang)
 nd('05_null','ONL-NULL · '+t('Kaynak ve sıfır izdüşümü','Source and zero projection'),['N = 3E','E² = 2I','π(N) = 0','N ≠ 0','N² = 18I','N⁻¹ = E/6','6/N = E'],'N = 3E')
 nd('06_recovery','ONL-SR · '+t('Tamamlayıcı kanallar','Complementary channels'),['ψ','Fψ','Dψ','D = √(I−F†F)','J†J = I','F†Fψ + D†Dψ = ψ'],'||F|| ≤ 1')
 al=np.linspace(0,1,13);rd('07_quantum_division','ONL-QD · ⟨A⟩=⟨B⟩=0',[f'α={x:.2f}' for x in al],[(f'L={l}',list(l*(2*al-1))) for l in [1,3,6,12]],'L(2α−1)')
 rr=rows(L/'ONL_UCM_UYGULAMA_R1/qft.csv');q=[r for r in rr if float(r['m'])==.5];lab=[f"N={r['n']}, r={r['separation']}" for r in q];rd('08_qft','ONL-QD · '+t('Serbest alan örgüsü','Free field lattice'),lab,[('⟨NᵢNⱼ⁻¹⟩',[float(r['sign_division']) for r in q])],'m=0.5')
 nd('09_indexing','ONL-SIM · '+t('Kaynak indeksleme','Source indexing'),[f'n={i}\nr={i+1}' for i in range(4)],'o, h · r=n+1')
 nd('10_sort_refinement','ONL-SORT · '+t('Kaynak sınıfları','Source classes'),['π(A)=π(B)=0','J₀(A)=(0,2,0)','J₀(B)=(0,−1,3)','B ≺ A'],t('Tam anahtar','Full key'))
 rr=rows(S/'ONL_DENEY10_FINAL/benchmark.csv');rd('11_sort_activity','ONL-SORT · '+t('72 senaryo','72 scenarios'),[f'R{i}' for i in range(6)],[(t('Etkin kayıt','Active records'),[sum(int(r[f'R_stage_{i}']) for r in rr) for i in range(6)])])
 rd('12_adaptive','ONL-AS · ε=1',['S₁ '+t('etkin','active'),'S₂ '+t('etkin','active'),'S₃ '+t('pasif','passive')],[('||yᵢ||',[3,2,1])])
 rr=[r for r in rows(L/'ONL_RAD_R1/rank_trace.csv') if 'RAD' in r['method'].upper()];# all records, label sparsely on chart but preserve all in CSV
 lab=[f"t={r['t']}" if i%max(1,len(rr)//12)==0 else '' for i,r in enumerate(rr)];rd('13_rank','ONL-RAD · '+t('Dinamik rank','Dynamic rank'),lab,[('r(t)',[int(r['rank']) for r in rr])]);values_file(D/f'13_rank_{lang}',[r['t'] for r in rr],[('r(t)',[r['rank'] for r in rr])])
 rr=rows(L/'ONL_RAD_R2/defect.csv');rd('14_defect','ONL-RAD · '+t('Normal kusur maliyeti','Normal defect cost'),[f"n={r['n']}, k={r['k']}" for r in rr],[('seconds',[float(r['factor_seconds']) for r in rr])],log=True)
 nd('15_feedback','ONL-UCM · '+t('Dinamik geri besleme','Dynamic feedback'),[t('Mevcut problem','Existing problem'),t('Tersine mühendislik','Reverse engineering'),t('Matematiksel model','Mathematical model'),t('Doğrulama','Verification'),'UCM-P','UCM-N'],t('Geri besleme','Feedback'))
 nd('16_omnium_zero','ONL · '+t('Omnium sıfırı hipotezi','Omnium zero hypothesis'),['π(N)=0','N ≠ 0',t('İçsel kaynak','Internal source'),t('Koşul χ','Context χ'),t('Terslenebilirlik testi','Invertibility test'),t('Gerçek 0 ayrı','Actual zero distinct')],t('Hipotez','Hypothesis'))
# old root charts: regenerate using original numerical sources, bilingual labels (all exact values CSV)
basep=R/'research/ONL_BIRLESIK_KAYNAK_HESAPLARI_20261207/ONL_BIRLESIK_20261207'; F=R/'figures'
for lang in ['tr','en']:
 tr=lang=='tr';t=lambda x,y:x if tr else y; note=t('Radyal kodlama; kaynak değerleri CSV’de.','Radial encoding; source values in CSV.')
 def root(name,title,labels,series,log=False):draw_data(F/f'{name}_{lang}',title,note,labels,series,log=log)
 save(nodes('ONL · '+t('Tek kaynak merkezi','Single source centre'),note,[f'S{i+1}' for i in range(16)],colors=[TEAL if i in (1,5,9,13) else GRAY for i in range(16)]),F/f'01_source_architecture_{lang}')
 theta=np.linspace(0,np.pi/2,13);root('02_triple_interaction','ONL · '+t('Üçlü kaynak etkileşimi','Triple source interaction'),[f'{x/np.pi:.2f}π' for x in theta],[('|000⟩',np.cos(theta)**2),('|111⟩',np.sin(theta)**2),('Purity',np.cos(theta)**4+np.sin(theta)**4)])
 r=json.loads((R/'results/core_reproduction.json').read_text());root('03_core_cost','ONL · '+t('Model maliyeti','Model cost'),['Full','Static','Dynamic'],[('Cost',[r['full_cost'],r['static_cost'],r['optimal_cost']])]);root('04_core_schedule','ONL · '+t('Etkin kaynak çizelgesi','Active source schedule'),[f'T{i+1}' for i in range(4)],[(f'S{j+1}',[r['schedule'][j][i] for i in range(4)]) for j in range(4)])
 rr=rows(basep/'feedback_dynamic.csv');root('05_dynamic_certificate','ONL · '+t('Hata sertifikası','Error certificate'),[str(i) for i in range(len(rr))],[('Error',[float(a['error']) for a in rr]),('Bound',[float(a['bound']) for a in rr])],True)
 rr=[a for a in rows(R/'experiments/01_GR_QFT/archive/D1-F/ONL_D1_YENI/positive_spectral_completion.csv') if float(a['m_over_M'])==.01 and float(a['g'])==.1];rr.sort(key=lambda a:float(a['p_over_M']));root('06_D1_spectral','D1 · '+t('Spektral aday (tarihsel)','Spectral candidate (historical)'),[a['p_over_M'] for a in rr],[('Old',[float(a['old']) for a in rr]),('New',[float(a['new']) for a in rr])],True)
 rr=rows(R/'experiments/02_ONL_AS/archive/D2-03a/ONL_D2_R3/adaptive_projection.csv');tol=sorted({float(a['tol']) for a in rr},reverse=True);groups=[sorted([a for a in rr if float(a['tol'])==v],key=lambda a:int(a['n'])) for v in tol];root('07_D2_adaptive','D2 · '+t('Adaptif kaynak','Adaptive source'),[a['n'] for a in groups[0]],[(f'δ={v:g}',[int(a['selected']) for a in g]) for v,g in zip(tol,groups)])
 rr=rows(basep/'sat_geometry.csv');ks=sorted({int(a['K']) for a in rr});root('08_D3_sat','D3 · SAT / UNSAT',[f'K={k}' for k in ks],[('SAT',[sum(int(a['K'])==k and int(a['reference'])>0 for a in rr) for k in ks]),('UNSAT',[sum(int(a['K'])==k and int(a['reference'])==0 for a in rr) for k in ks])])
 rr=rows(R/'experiments/04_Langlands/reported_hecke.csv');root('09_D4_hecke','D4 · Hecke '+t('(bildirilen tablo)','(reported table)'),[a['p'] for a in rr],[(k,[int(a[k]) for a in rr]) for k in ['210.a','210.b','210.d','210.e']]);root('10_D4_deformation','D4 · '+t('Örnek deformasyon','Toy deformation'),[f'd={i}' for i in range(4)],[('R',[1,2,2,1]),('T',[1,2,1,0])])
for p in F.glob('*_en.png'):
 for ext in ['png','svg']:
  q=p.with_suffix('.'+ext);shutil.copy2(q,F/(q.name.replace('_en.','.')))
# retained atlas already centre based; preserve exact projections, add explicit documentation.
