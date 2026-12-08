"""Generate figures from archived data and theorems; not new scientific experiments."""
from pathlib import Path
import json,csv
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Circle, FancyBboxPatch
ROOT=Path(__file__).resolve().parents[1];OUT=ROOT/'figures';OUT.mkdir(exist_ok=True)
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'axes.spines.top':False,'axes.spines.right':False,'figure.dpi':140,'axes.grid':True,'grid.alpha':.2})
BLUE='#245987'; TEAL='#178278'; ORANGE='#d38a39'; GREY='#8e9ca9'; INK='#23374d'
def save(fig,name,subtitle):
    fig.text(.015,.012,subtitle,fontsize=8,color=INK);fig.tight_layout(rect=(0,.05,1,1))
    for ext in ('png','svg'):fig.savefig(OUT/f'{name}.{ext}',bbox_inches='tight',dpi=170)
    plt.close(fig)
def rows(p):
    with (ROOT/p).open(encoding='utf8') as f:return list(csv.DictReader(f))
fig,ax=plt.subplots(figsize=(8,5.6));ax.set_aspect('equal');ax.set_xlim(-3.9,3.9);ax.set_ylim(-2.7,2.7);ax.axis('off')
for radius in (1.2,2.25):ax.add_patch(Circle((0,0),radius,fill=False,ls='--',color=GREY,alpha=.65))
for i,t in enumerate(np.linspace(0,2*np.pi,16,endpoint=False)):
    x,y=2.25*np.cos(t),2.25*np.sin(t); active=i in (1,5,9,13)
    if active:ax.plot([0,x],[0,y],color=TEAL,lw=2)
    ax.scatter([x],[y],s=160 if active else 65,c=TEAL if active else GREY,zorder=4)
    if active:ax.text(x*1.16,y*1.14,f'S{i+1}',ha='center',va='center',color=INK)
ax.add_patch(Circle((0,0),.54,color=BLUE,zorder=5));ax.text(0,.09,r'$\Omega_0$',color='white',ha='center',fontsize=20,zorder=6);ax.text(0,-.22,'−0 | +0',color='white',ha='center',zorder=6)
ax.text(-3.75,2.48,'ONL · Single centre / Tek merkez',fontsize=15,weight='bold',color=INK)
ax.text(-3.65,-2.45,'● Active / Etkin',color=TEAL);ax.text(1.5,-2.45,'● Passive / Pasif',color=GREY)
save(fig,'01_source_architecture','Şematik model; kaynak bileşenleri ayrı geometrik merkezler değildir.')
fig,ax=plt.subplots(figsize=(7.8,4.2));theta=np.linspace(0,np.pi/2,300);ax.plot(theta,np.cos(theta)**2,label='|000⟩',color=BLUE,lw=2);ax.plot(theta,np.sin(theta)**2,label='|111⟩',color=TEAL,lw=2);ax.plot(theta,np.cos(theta)**4+np.sin(theta)**4,label='Tek kaynak saflığı',color=ORANGE,ls='--');ax.axvline(np.pi/4,color=GREY,ls=':');ax.set_xticks([0,np.pi/4,np.pi/2],['0','π/4','π/2']);ax.set(xlabel='θ = Jt/ℏ',ylabel='Olasılık / saflık',title='Üçlü kuantumsal kaynak etkileşimi');ax.legend();save(fig,'02_triple_interaction','Analitik T05 / T11 örneği; QPU sonucu değildir.')
r=json.loads((ROOT/'results/core_reproduction.json').read_text());fig,ax=plt.subplots(figsize=(7.8,4.2));labels=['Tam kaynak','Sabit optimum','Dinamik optimum'];vals=[r['full_cost'],r['static_cost'],r['optimal_cost']];bars=ax.bar(labels,vals,color=[GREY,BLUE,TEAL]);ax.bar_label(bars);ax.set(ylabel='Model maliyeti',title='Kesin kaynak çizelgesi: 65.536 seçenek');save(fig,'03_core_cost','T03–T04: kesin tamsayı yeniden üretimi; gerçek işlem süresi değil.')
fig,ax=plt.subplots(figsize=(7.8,3.6));ax.imshow(r['schedule'],cmap=matplotlib.colors.ListedColormap(['#e6ebf1',TEAL]),vmin=0,vmax=1,aspect='auto');ax.set_xticks(range(4),['Aralık 1','Aralık 2','Aralık 3','Aralık 4']);ax.set_yticks(range(4),[f'Kaynak {i+1}' for i in range(4)]);ax.set_title('Optimal etkin/pasif kaynak çizelgesi');ax.grid(False)
for i,row in enumerate(r['schedule']):
 for k,s in enumerate(row):ax.text(k,i,'Etkin' if s else 'Pasif',ha='center',va='center',color='white' if s else INK)
save(fig,'04_core_schedule','Sertifika: 0,4; gerçek maksimum norm hatası: 0,1.')
base='research/ONL_BIRLESIK_KAYNAK_HESAPLARI_20261207/ONL_BIRLESIK_20261207/'
rr=rows(base+'feedback_dynamic.csv');fig,ax=plt.subplots(figsize=(8.2,4.5));x=np.arange(len(rr));ax.semilogy(x,[float(a['error']) for a in rr],'o-',color=TEAL,label='Referans farkı');ax.semilogy(x,[float(a['bound']) for a in rr],'s--',color=ORANGE,label='Hesaplanan hata üst sınırı');ax.set(xlabel='Geri beslemeli durum indeksi',ylabel='Norm',title='Dinamik ONL: hata ve sertifika');ax.legend();save(fig,'05_dynamic_certificate','Özgün feedback_dynamic.csv; kayan nokta değerlendirmesi, interval sertifikası değil.')
rr=rows('experiments/01_GR_QFT/archive/D1-F/ONL_D1_YENI/positive_spectral_completion.csv');rr=[a for a in rr if float(a['m_over_M'])==.01 and float(a['g'])==.1];rr.sort(key=lambda a:float(a['p_over_M']));fig,ax=plt.subplots(figsize=(8,4.5));ax.loglog([float(a['p_over_M']) for a in rr],[float(a['old']) for a in rr],'o-',label='Eski propagatör',color=BLUE);ax.loglog([float(a['p_over_M']) for a in rr],[float(a['new']) for a in rr],'s--',label='Pozitif aday',color=TEAL);ax.set(xlabel='p/M',ylabel='Propagatör',title='Deney 1 · Pozitif spektral aday');ax.legend();save(fig,'06_D1_spectral','Tarihsel positive_spectral_completion.csv; GR–QFT birleşimi ispatı değil.')
rr=rows('experiments/02_ONL_AS/archive/D2-03a/ONL_D2_R3/adaptive_projection.csv');fig,ax=plt.subplots(figsize=(8,4.5));
for tol in sorted({float(a['tol']) for a in rr},reverse=True):
 z=sorted([a for a in rr if float(a['tol'])==tol],key=lambda a:int(a['n']));ax.plot([int(a['n']) for a in z],[int(a['selected']) for a in z],'o-',label=f'δ={tol:g}')
ax.set(xlabel='Tam boyut n',ylabel='Seçilen kaynak sayısı',title='Deney 2 · Adaptif kaynak seçimi');ax.legend();save(fig,'07_D2_adaptive','Özgün adaptive_projection.csv; belirli deney sınıfı.')
rr=rows(base+'sat_geometry.csv');fig,ax=plt.subplots(figsize=(7.8,4.2));ks=sorted({int(a['K']) for a in rr});sat=[sum(int(a['K'])==k and int(a['reference'])>0 for a in rr) for k in ks];unsat=[sum(int(a['K'])==k and int(a['reference'])==0 for a in rr) for k in ks];ax.bar([str(k) for k in ks],sat,label='SAT',color=TEAL);ax.bar([str(k) for k in ks],unsat,bottom=sat,label='UNSAT',color=GREY);ax.set(xlabel='Eğrilik K',ylabel='Formül sayısı',title='Deney 3 · Ağırlıklı kaynak izi');ax.legend();save(fig,'08_D3_sat','Özgün sat_geometry.csv: pozitif ağırlıklar çözüm desteğini değiştirmez.')
rr=rows('experiments/04_Langlands/reported_hecke.csv');fig,ax=plt.subplots(figsize=(8,4.7));
for key in ['210.a','210.b','210.d','210.e']:ax.plot([int(a['p']) for a in rr],[int(a[key]) for a in rr],'o-',label=key,alpha=.8)
ax.axvline(19,ls=':',color=INK);ax.set(xlabel='Asal p',ylabel='Bildirilen aₚ',title='Deney 4 · Hecke kaynak ayrıştırması');ax.legend(ncol=2);save(fig,'09_D4_hecke','R: sohbet tablosu; özgün LMFDB ham verisi mevcut değil.')
fig,ax=plt.subplots(figsize=(7.8,4.2));x=np.arange(4);ax.bar(x-.18,[1,2,2,1],.36,label='R',color=BLUE);ax.bar(x+.18,[1,2,1,0],.36,label='T',color=TEAL);ax.set(xticks=x,xlabel='Monom mertebesi',ylabel='Boyut',title='Deney 4 · Oyuncak deformasyon halkaları');ax.legend();save(fig,'10_D4_deformation','Analitik monom bazları; gerçek aritmetik R=T kanıtı değil.')
