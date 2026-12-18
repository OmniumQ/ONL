from pathlib import Path
import numpy as np, pandas as pd, math, json, time
from scipy.linalg import eigh_tridiagonal, expm
from scipy.integrate import quad
from scipy.optimize import brentq
from scipy.special import logsumexp
from fractions import Fraction
from collections import defaultdict
import mpmath as mp
D=Path(__file__).resolve().parent
ROOT=D / "baseline" if (D / "baseline").is_dir() else D.parent
rows=[]; mapping=defaultdict(list)
def test(id, desc, a, b, topics=(), tol=1e-9, note=''):
    a,b=np.asarray(a),np.asarray(b)
    err=float(np.max(np.abs(a-b))) if a.size else 0.
    scale=max(1.,float(np.max(np.abs(b))) if b.size else 0.)
    passed=err/scale<=tol
    rows.append(dict(test=id,description=desc,actual=str(a.tolist()),reference=str(b.tolist()),scaled_error=err/scale,pass_=passed,limitation=note))
    for topic in topics: mapping[topic].append(id)
    return passed
M=lambda *ids:[('MAT',i) for i in ids]
G=lambda *ids:[('GR',i) for i in ids]
Q=lambda *ids:[('QFT',i) for i in ids]
# Point labels and quotient algebra. Kernel of two trace differences = pullbacks.
A=np.array([[-1,1,0],[-1,0,1]])
test('T01','Üç merkez değerinin projeksiyon kusuru: rank ve nullity', [np.linalg.matrix_rank(A),3-np.linalg.matrix_rank(A)],[2,1],M(31,32,65,71,72,94))
test('T02','Yönlü sign fonksiyonu; sıfır öncesi ve sonrası ayrı sınır',np.sign([-1e-12,1e-12]),[-1,1],M(38,39,48),note='Standart dışı analiz için yalnızca klasik limit karşılaştırması')
# Incidence matrix Betti numbers over R; finite cell models
for name,n,edges,ref,topics in [('split',5,[(0,1),(3,4)],[3,0],M(33,35,78)),('circle',6,[(i,(i+1)%6) for i in range(6)],[1,1],M(33,35,37,78)+Q(161))]:
    B=np.zeros((n,len(edges)))
    for j,(u,v) in enumerate(edges): B[u,j]=-1;B[v,j]=1
    r=np.linalg.matrix_rank(B); test('T03_'+name,'Hücresel homoloji: b0,b1',[n-r,len(edges)-r],ref,topics)
# projective atlas and metric
for x in [.01,.2,1.,4.,100.]:
    theta=2*np.arctan(x); y=1/x
    test('P01_'+str(x),'Projektif kart geçişi, çember metriği', [x*y,4/(1+x*x)**2, math.cos(theta)**2+math.sin(theta)**2],[1,(2/(1+y*y)*(-1/x**2))**2,1], M(20,21,22,24,30,34,37)+G(21,22,32,34))
# projective cross ratio invariance exact
r=list(map(Fraction,[-2,-1,1,3]));cr=lambda v:(v[0]-v[2])*(v[1]-v[3])/((v[0]-v[3])*(v[1]-v[2])); test('P02','Möbius çapraz oranı',float(cr(r)),float(cr([(2*x+1)/(x+5) for x in r])),M(24))
# no canonical field: nontrivial idempotents in continuous pointwise algebra
P=np.diag([1,0,0]); test('A01','Sektör idempotenti ve sıfır bölen', [np.linalg.norm(P@P-P),np.linalg.norm(P@(np.eye(3)-P))],[0,0],M(3,6,10,11,14,15,41,67),note='Fonksiyon cebiri cisim değildir; genel ONL sayı işlemleri tanımlanmamış')
# Hilbert with atomic measure + independent boundary traces
for mu in [.01,1,100]:
    z=.6; ref=quad(lambda x:math.exp(2*x),-np.inf,0)[0]+quad(lambda x:math.exp(-2*x),0,np.inf)[0]+mu*z*z
    test('H01_'+str(mu),'Atomlu ölçü: norm ve integral ayrışımı',ref,1+mu*z*z,M(41,46,47,82)+Q(12,16))
# exact information loss, entropy of two distinct distributions after projection
p=np.array([.2,.3,.5]); test('H02','Merkez olasılıkları: projeksiyon entropi kaybı',-np.sum(p*np.log2(p)),1.4854752972273344,M(84,85,94)+Q(189),note='Klasik dağılım; genel kuantum entropisi değil')
# Three-sector unitary graph, different ratios, Schur and order defect
for i,(a,b,d) in enumerate([(1,1,0),(.2,1,.4),(2,.3,-.7),(0,1,0)]):
    H=np.array([[0,a,0],[a,d,b],[0,b,0.]],complex); U=expm(-1j*H*1.3); psi=U[:,2]; P0=np.diag([1,0,1]); vals=np.linalg.eigvalsh(H)
    test('U01_'+str(i),'Öz-eşleniklik, üniterlik, toplam olasılık ve enerji', [np.linalg.norm(H-H.conj().T),np.linalg.norm(U.conj().T@U-np.eye(3)),np.sum(abs(psi)**2),np.vdot(psi,H@psi).real],[0,0,1,0],M(4,7,41,51,54,56,91,97)+Q(11,12,13,16,65))
    z=2+.7j; ix=[0,2]; v=H[ix,1:2]; ref=np.linalg.inv(z*np.eye(2)-H[np.ix_(ix,ix)]-v@v.conj().T/(z-d)); full=np.linalg.inv(z*np.eye(3)-H)[np.ix_(ix,ix)]
    test('U02_'+str(i),'Feshbach / Schur rezolventi',full,ref,M(4,41,53)+Q(51,106))
    test('U03_'+str(i),'Erken projeksiyon kusuru',P0@H@H@P0-P0@H@P0@H@P0,P0@H@(np.eye(3)-P0)@H@P0,M(7,41)+G(186,187)+Q(189))
    test('U04_'+str(i),'Üç seviyeli spektrum',vals,sorted([0,(d-math.sqrt(d*d+4*(a*a+b*b)))/2,(d+math.sqrt(d*d+4*(a*a+b*b)))/2]),M(4,41)+Q(181),note="Üç seviyeli örnek; iki alan kütle matrisi ayrı test")
# standard split-vs-unsplit spectral discretization. Interval [-1,1], Dirichlet outer; central atom.
# Form integral |f'|^2 + kappa|z|^2, f(0-)=f(0+)=z, measure dx+mu delta0.
spec=[]
for mu in [0,.1,1,10]:
 for kap in [0,1,5]:
    f=lambda k:2*k/np.tan(k)+kap-mu*k*k
    k=brentq(f,1e-8,np.pi-1e-8); exact=k*k
    for n in [20,40,80,160,320]:
        h=1/n; dim=2*n-1; mass=np.full(dim,h); mass[n-1]+=mu
        diag=np.full(dim,2/h);diag[n-1]+=kap
        off=-np.ones(dim-1)/h/np.sqrt(mass[:-1]*mass[1:]);di=diag/mass
        eig=eigh_tridiagonal(di,off,select='i',select_range=(0,1),eigvals_only=True)
        spec.append(dict(mu=mu,kappa=kap,n=n,lambda1=eig[0],exact=exact,relative_error=abs(eig[0]-exact)/exact,lambda2=eig[1],odd_exact=np.pi**2))
    test('S01_'+str(mu)+'_'+str(kap),'Atomlu Sturm–Liouville: en ince ağ özdeğerleri',eig,[exact,np.pi**2],M(41,50,52,55,87,97)+Q(51,55,171),tol=2e-5,note='Sonlu aralık, Dirichlet dış sınırlar; FEM kütle yığma')
pd.DataFrame(spec).to_csv(D/'spectrum.csv',index=False)
# Scattering delta interaction, verify full reflection/transmission; real delta strength
sc=[]
for alpha in [-10,-1,0,1,10]:
 for k in [.01,.1,1,10,100]:
    # independent matching linear solve t=1+r, ikt-ik(1-r)=alpha*t
    r,t=np.linalg.solve(np.array([[-1,1],[1j*k,1j*k-alpha]],complex),np.array([1,1j*k]))
    rt=alpha/(2j*k-alpha);tt=2j*k/(2j*k-alpha)
    S=np.array([[r,t],[t,r]])
    test(f'SC_{alpha}_{k}','Delta sınır etkileşimi: saçılma ve üniterlik',[r,t,np.linalg.norm(S.conj().T@S-np.eye(2))],[rt,tt,0],M(41,52,97)+Q(65,66),note='Standart nokta etkileşimi; optik teorem 4B değil')
    sc.append(dict(alpha=alpha,k=k,R=abs(r)**2,T=abs(t)**2))
pd.DataFrame(sc).to_csv(D/'scattering.csv',index=False)
# circle heat trace vs two intervals (total circumference 2pi, Dirichlet at cuts)
heat=[]
for t in [.001,.01,.1,1,10]:
    j=np.arange(-1000,1001); n=np.arange(1,1001)
    circ=np.sum(np.exp(-t*j*j)); split=2*np.sum(np.exp(-t*n*n)) # two length pi intervals
    test('K_'+str(t),'Isı izi farkı: çember ile iki Dirichlet yarım çember',circ-split,1,M(42,43,50,52)+Q(142,171,172),note='1B serbest Laplasyen; 4B ısı çekirdeği katsayıları değil')
    heat.append(dict(t=t,circle=circ,split=split,difference=circ-split))
pd.DataFrame(heat).to_csv(D/'heat.csv',index=False)
# GR interface: Riemannian dx^2+f(x)^2 dy^2; product with Minkowski (t,z), R=-2f''/f.
# smooth approximation f=1+k sqrt(x^2+eps^2), sqrt|g|=f. integrate curvature density.
curv=[]
for k in [.1,.5,1]:
 for eps in [.1,.01,.001,.0001]:
    integ=2*quad(lambda x:-2*k*eps**2/(x*x+eps*eps)**1.5,0,1,epsabs=1e-11)[0]
    expected=-4*k/math.sqrt(1+eps**2)
    test(f'GR_{k}_{eps}','GR ürün metriği: düzenlileştirilmiş eğrilik yoğunluğu integrali',integ,expected,M(22,44,45,47)+G(28,29,31,39,191,192),note='Örnek arayüz metriği, Schwarzschild/FLRW çözümü değil')
    curv.append(dict(kappa=k,eps=eps,integral=integ,limit=-4*k))
pd.DataFrame(curv).to_csv(D/'curvature.csv',index=False)
# finite-difference projective stable near pole; compare same standard reciprocal chart.
mp.mp.dps=160
prec=[]
for k in [2,6,12,16,20,50,100]:
    e=10.**(-k); theta=np.pi-e
    direct=np.tan(theta/2); stable=1/np.tan(e/2); ref=float(1/mp.tan(mp.mpf(10)**(-k)/2))
    prec.append(dict(epsilon=e,direct=direct,chart=stable,reference=ref,naive_error=abs(direct-ref)/ref,chart_error=abs(stable-ref)/ref,standard_reciprocal_error=abs(stable-ref)/ref))
    test('N_'+str(k),'Projektif kutup yakınında ters kart',stable/ref,1,M(24,87)+G(191)+Q(196),note='ONL ve standart ters kart aynı algoritma')
pd.DataFrame(prec).to_csv(D/'precision.csv',index=False)
# no-go: finite directed chain cannot be unitary; unitary transition symmetry two blocks aggregate
rng=np.random.default_rng(20261206)
for n in [3,5,10,20]:
    X=rng.normal(size=(n,n))+1j*rng.normal(size=(n,n)); U=np.linalg.qr(X)[0]; m=n//2
    fwd=np.linalg.norm(U[m:,:m])**2;back=np.linalg.norm(U[:m,m:])**2
    test('NG_'+str(n),'Sonlu üniter matris: bloklar arası toplam geçiş simetrisi',fwd,back,M(4,41,94)+Q(65,178),note='CPTP açık sistem veya sonsuz boyut için aynı sonuç otomatik değil')
# exact Lie algebra and tensor split projection examples not claim full theory
sigx=np.array([[0,1],[1,0]]);sigy=np.array([[0,-1j],[1j,0]]);sigz=np.diag([1,-1]);
for i,A in enumerate([sigx,sigy,sigz]):
    test('SP_'+str(i),'Sektör lift: Pauli cebiri ve Hermitiklik',np.kron(np.eye(3),A)@np.kron(np.eye(3),A),np.eye(6),M(4,7,13)+Q(19,31,77))
# Winding number and actual 2x2 mass mixing; metric inverse/determinant chart tests.
for w in [-3,-1,0,1,3]:
    ang=np.linspace(0,2*np.pi,257); u=np.exp(1j*w*ang); winding=np.angle(u[1:]*np.conj(u[:-1])).sum()/(2*np.pi)
    test('W_'+str(w),'Projektif çember faz sarma sayısı',winding,w,M(33,56,58)+Q(161))
for g in [0,.5,1,2,3]:
    A=np.array([[1,g],[g,4.]])
    ev=np.linalg.eigvalsh(A); ref=np.array([(5-np.sqrt(9+4*g*g))/2,(5+np.sqrt(9+4*g*g))/2])
    test('MX_'+str(g),'İki alan kütle matrisi ve kritik kararlılık',ev,ref,M(4,97)+Q(181,182,183))
for x in [.01,.2,1,4,100]:
    J=np.diag([1,2/(1+x*x),1,1]); metric=J.T@np.diag([-1,1,1,1])@J
    test('MET_'+str(x),'GR kart metriği: determinant ve ters',[np.linalg.det(metric),np.linalg.norm(np.linalg.inv(metric)@metric-np.eye(4))],[-(2/(1+x*x))**2,0],G(23,24,31,194,195))
# ring data -> table: actual tests distinct from coverage mapping. Row specific notes from original topics.
inputs=[('MAT','onl_100/results.csv','alan'),('GR','onl_gr_200/GR200.csv','konu'),('QFT','onl_qft_200/QFT200.csv','konu')]
# applicability is a planning map, not independent result. Group mapping explicit.
mat_methods={}
for ids,method in [(range(1,18),'Cebirsel işlemler ve fonksiyon cebiri; sayı cismi için ayrı aksiyom'),(range(18,31),'Projektif kart / metrik / geometrik değişmez'),(range(31,38),'Ayrık birleşim, bölüm ve hücresel homoloji'),(range(38,51),'Yönlü limit, ölçü, spektral integral ve fonksiyon uzayı'),(range(51,59),'Sınır koşulu ve operatör evrimi'),(range(59,65),'Sayı teorisi: kanonik aritmetik genişletmesi yok'),(range(65,74),'Etiketli kümeler, kategoriler ve mantıksal aksiyomlar'),(range(74,82),'Graf, sonlu ayrışım ve düzen'),(range(82,87),'Ölçü ve olasılık ayrıştırması'),(range(87,94),'Sayısal kart seçimi ve optimizasyon'),(range(94,98),'Bilgi, kod ve operatörler'),(range(98,101),'Uygulama modeli ve veri gerekli')]:
    for i in ids: mat_methods[i]=method
grm=['Yerel Lorentz geometrisi; yönlü limit fiziksel yeni koordinat değildir','Kart pullback ve tensör dönüşümü; arayüz eğriliği','Ufuk için düzenli koordinat / sınır limitleri; yeni metrik gerekli','Kerr/RN kritik kökler; yeni metrik gerekli','FLRW ölçek ve faz; dinamik eylem gerekli','Jeodezik sınır verisi; metrik ve eşleşme gerekli','Enerji koşulları ve yüzey tensörü; eylem gerekli','Dalga sınır koşulları; kovaryant dalga operatörü gerekli','Yıldız yüzeyi eşleşmesi; TOV ve hal denklemi gerekli','Limit, rezolvent, projeksiyon ve hata analizi']
qfm=['Lorentz kabuğu; fiziksel model değişmez','Hilbert ayrışımı, öz-eşleniklik ve norm','Alan eylemi ve sınır koşulu','Spinor operatörü ve alan demeti','Fock uzayı; ikinci kuantizasyon gerekli','Rezolvent, spektral ölçü, nedensellik','Saçılma matrisi; tam LSZ değil','Ayar simetrisi ve sınır koşulları','QED kuplajı; ilmek hesabı gerekli','Regülatör ve renormalizasyon; yerel karşı terimler gerekli','EFT eşleştirme / Schur tamamlayıcısı','Yang–Mills ayar yapısı; tam kuram gerekli','SM alanları; fiziksel kuplajlar gerekli','Fenomenoloji; deney verisi gerekli','Eğri uzayda QFT; metrik ve renormalizasyon gerekli','Isı çekirdeği ve termal iz; gerçek QFT farklı','Sarma ve topolojik değişmez; teoremler ayrı','Kafes spektrumu / kanal / projeksiyon','Nonlinear kuplaj ve evrim','Vakum, UV/IR ve açık problemler']
# classify direct vs illustrative: all GR numerical examples are related/analog unless exact title matches tested invariant, QFT similarly
exactGR={21,22,24,32,34,186,187}; exactQ={11,12,16,19,51,65,106,161,181,189}; exactM={3,4,6,7,10,11,14,15,20,21,22,24,30,31,32,33,34,35,37,38,39,41,42,43,46,47,50,51,52,53,54,55,56,65,71,72,78,82,87,94,97}
# remove loosely matched direct topics based on actual test title; scope is representative anyway
exactM={3,4,6,7,10,11,20,21,22,24,30,31,32,33,35,37,39,41,46,47,52,53,55,65,78,82,87,94,97}
exactGR={22,23,24,186,195}; exactQ={11,12,65,106,161,181,182,183,189}
inv=[]
for domain,path,col in inputs:
    old=pd.read_csv(ROOT/path)
    for _,r in old.iterrows():
        i=int(r.no); ids=mapping[(domain,i)]; direct=i in {'MAT':exactM,'GR':exactGR,'QFT':exactQ}[domain] and bool(ids)
        method=mat_methods[i] if domain=='MAT' else (grm[(i-1)//20] if domain=='GR' else qfm[(i-1)//10])
        status='DOĞRUDAN TEMSİLİ TEST' if direct else ('İLİŞKİLİ TEST / ANALOJİ' if ids else 'KAPSAM HARİTASI / AÇIK')
        inv.append(dict(domain=domain,no=i,topic=r[col],prior_method=r.get('test',r.get('yontem','')),prior_status=r.get('sinif',r.get('durum','eski GR kaydı')),new_method=method,status=status,test_ids=';'.join(ids),note='Bu kayıt başlığın tamamının çözümü değildir; eski sonuç tekrar çalıştırılmamıştır.'))
pd.DataFrame(inv).to_csv(D/'inventory500.csv',index=False,encoding='utf-8-sig')
pd.DataFrame(rows).to_csv(D/'tests.csv',index=False,encoding='utf-8-sig')
summary={'tests':len(rows),'passed':sum(x['pass_'] for x in rows),'failures':[x for x in rows if not x['pass_']], 'counts':pd.DataFrame(inv).groupby(['domain','status']).size().unstack(fill_value=0).to_dict(orient='index'),'max_precision_error':max(x['chart_error'] for x in prec)}
(D/'summary.json').write_text(json.dumps(summary,ensure_ascii=False,indent=2));print(json.dumps(summary,ensure_ascii=False,indent=2))
