import sympy as s
import numpy as np
from scipy.linalg import expm
from scipy.integrate import quad, solve_ivp
from scipy.special import expit
import math, json, csv
from pathlib import Path
p=Path(__file__).parent
e=s.Symbol('eps',positive=True); x,t,r,k,u,v,z=s.symbols('x t r k u v z',real=True); a=s.Symbol('a',positive=True)
rows=[]; extra={}
def add(i,area,gr_eq,gr,qft_eq,qft,note='Mevcut matematik/kuram içinde'):
    rows.append(dict(n=i,area=area,GR_model=gr_eq,GR_result=str(gr),QFT_model=qft_eq,QFT_result=str(qft),status=note))
def series(f,n=4):return s.series(f,e,0,n)
# Natural units, MbarP=1, r_s=1 except where specified.
f=1-1/r
K=12/r**6
add(1,'Aritmetik','f(1+eps)-f(1)',s.simplify(f.subs(r,1+e)), 'E^2(k=eps)-E^2(k=0), m=1',s.expand((1+e**2)-1))
add(2,'Kümeler','4 koordinatın tümü kaynak merkezinde',3**4,'3 alan koordinatının merkez lifi',3**3,'Etiket sayısı; fiziksel durum sayısı değil')
add(3,'Kombinatorik','4B simetrik metrik bileşeni',math.comb(5,2),'4 alanlı simetrik kuadratik kuplaj',math.comb(5,2),'Klasik sayım; merkez yön sayısı ayrı')
# exact Lorentz identity with rapidity
L=s.Matrix([[s.cosh(e),-s.sinh(e)],[-s.sinh(e),s.cosh(e)]]); eta=s.diag(-1,1)
add(4,'Soyut cebir','Lorentz L^T eta L-eta',s.simplify(L.T*eta*L-eta),'[a,a†] on interior of truncated Fock space',np.diag(np.diag(np.diag(np.sqrt(np.arange(1,6)),1)@np.diag(np.sqrt(np.arange(1,6)),-1)-np.diag(np.sqrt(np.arange(1,6)),-1)@np.diag(np.sqrt(np.arange(1,6)),1))).diagonal().tolist())
pr=list(s.primerange(1,101));add(5,'Sayılar teorisi','n=17 kaynakta asal mod etiketleri',len(pr),'periyodik kutu asal etiketli mod sayısı (1..100)',len(pr),'Etiketleme; asal sayılardan yeni fizik çıkarılmadı')
add(6,'Modüler aritmetik','17 açısal hücrede j=35','j mod 17='+str(35%17),'U(1) yük korunumu, 2+3-5',(2+3-5),'Fiziksel kuantizasyon veya halka varsayımları ayrıca gerekir')
gsch=s.diag(-f,1/f,r*r,r*r); gef=s.Matrix([[-f,1,0,0],[1,0,0,0],[0,0,r*r,0],[0,0,0,r*r]])
add(7,'Lineer cebir','EF metrik (ekvator) r=1 rütbesi',gef.subs(r,1).rank(),'M²=diag(1,eps,eps²) rütbesi',(s.diag(1,e,e**2).rank(),s.diag(1,0,0).rank()))
add(8,'Matris teorisi','EF metrik determinantı',s.factor(gef.det()),'M²=[[1,1],[1,1+eps²]] det',s.det(s.Matrix([[1,1],[1,1+e**2]])))
add(9,'Reel analiz','f(r=1±eps), yönler', (series(f.subs(r,1-e),3),series(f.subs(r,1+e),3)),'(x±i eps)^-1, x=0',(-s.I/e,s.I/e),'QFT sınır değerleri dağılım olarak alınır')
add(10,'Diferansiyel hesap','K(1+eps)/K(1)',series(K.subs(r,1+e)/12),'V=phi²/2+phi⁴/4; V″(eps)',1+3*e**2)
add(11,'İntegral','null skaler kaynak: ∫cos²(t/eps) dt 0..1',s.integrate(s.cos(t/e)**2,(t,0,1)),'Euclidean 4B radyal ∫p³/(p²+1) 0..1/eps',s.integrate(x**3/(x*x+1),(x,0,1/e)))
# radial proper length near horizon exterior: integral sqrt(r/(r-1)), stable exact
small=1e-10; proper=math.sqrt(small*(1+small))+math.asinh(math.sqrt(small))
add(12,'Sayısal analiz','r=1+eps yakınında öz uzunluk eps=1e-10',proper,'sqrt(1+eps²)-1, eps=1e-10',(math.sqrt(1+small**2)-1,small**2/(math.sqrt(1+small**2)+1)),'Kararlı formül standart sayısal analizde de var')
add(13,'Trigonometri','v/c=tanh(rapidity=eps)',series(s.tanh(e),5),'U=exp(-i eps Z/2) flip probability in X basis',series(s.sin(e/2)**2,6))
add(14,'Projektif geometri','r=1/eps, boyutsuz K',12*e**6,'k=1/eps, Euclidean G=1/(k²+1)',series(e**2/(1+e**2),5))
add(15,'Topoloji','R^4 yerel ONL ürün bileşenleri',3**4,'R^2 alan koordinatında ONL bileşenleri',3**2,'Topoloji değiştirilirse yeni teori; koordinat dönüşümü değildir')
add(16,'Cebirsel topoloji','S² ufuk Betti sayıları',(1,0,1),'U(1) vakum çemberi Betti sayıları',(1,1),'ONL ayrık lif ayrıca H0=Z^3; ufuk/vakum topolojisi kendiliğinden değişmez')
add(17,'Kompleks analiz','tortoise log(r-1±i0), fark',2*s.pi*s.I,'Sokhotski-Plemelj G+ - G-', '-2 i pi δ(x); integral against exp(-x²) = '+str(-2j*math.pi),'Feynman reçetesi standart; sınırın yönü korunur')
add(18,'Olasılık','eps² nadir geçiş, N=eps^-2; hiç olmama limiti',math.exp(-1),'vakumda Poisson olay ortalaması 1; ≥1',-math.expm1(-1),'Seçilmiş bağımsız olay modeli; GR’den olay hızı türetilmedi')
add(19,'İstatistik','önsel eps, likelihood ratio 5; posterior',series(5*e/(1+4*e),4),'Gauss ölçüm LLR=2 μ y, μ=1.5 y=0.5',float(expit(1.5)),'İstatistiksel çıkarım; fiziksel yasa değil')
H=-sum(y*math.log2(y) for y in [.2,.5,.3]);add(20,'Bilgi teorisi','3 kaynak etiketi entropisi (.2,.5,.3)',H,'iki mod squeezed vakum n=1 entanglement S bits',2.0,'Etiket entropisi BH fiziksel entropisine eklenemez')
add(21,'Ölçü teorisi','normalize S² alan integrali ∫sinθ dθ dφ',4*s.pi,'spektral ölçü .7δ_1+.3δ_4; G_E(0)',.7+.3/4,'QFT pozitif spektral test modeli')
add(22,'Fonksiyonel analiz','KG veya dalga kutusu 3 ortogonal mod Gram',np.eye(3).tolist(),'Fock |0>,|1>,|2> Gram',np.eye(3).tolist(),'Norm ve iç çarpım korunur')
add(23,'ODE','de Sitter a_dot=Ha H=.1 t=10',math.exp(1),'serbest mod f_ddot+4f=0 t=pi/4, f0=1,v0=0',math.cos(math.pi/2))
add(24,'PDE','pp-wave H=-(x²+y²)cos²(u/eps)/2; R_uu',s.cos(u/e)**2,'KG mod E²-k²-m², E=sqrt(k²+1)',s.simplify((s.sqrt(k*k+1))**2-k*k-1),'GR: MbarP=1, kütlesiz null skaler kaynakla tam çözüm')
add(25,'Dinamik sistemler','4B ONL angular model equilibria',(3**4-1,8,56,16),'V=-phi²/2+phi⁴/4; stationary and curvature',[(i,-1+3*i*i) for i in [-1,0,1]],'GR angular model geometrik etiket modeli; QFT seçilmiş potansiyel')
N=17; I=np.eye(N); o=np.ones(N)/np.sqrt(N); L17=2*I-np.roll(I,1,axis=0)-np.roll(I,-1,axis=0)
add(26,'Graf teorisi','17 halka komşuluk Laplasyen rank',np.linalg.matrix_rank(L17),'3 merkez graf difüzyonu t=1',expm(-np.array([[1.,-1,0],[-1,3,-2],[0,-2,2]]))[:,0].tolist(),'Graf, ek fiziksel diskretizasyon varsayımıdır')
add(27,'Spektral analiz','L17 ilk pozitif özdeğer',4*math.sin(math.pi/17)**2,'1D kutu L=pi, ilk üç k²',[1,4,9])
add(28,'Fourier analizi','yüksek frekans u=cos(s)+.4cos(2s) ortalama karesi',.58,'aynı arka plan kübik ortalama',.3,'Seçilmiş harmonikler; enerji bilançosu ayrıca')
add(29,'Dağılımlar','f=-1 sol, +2 sağ; ∫ f′ test phi(0)=1',3,'lim eps/(pi*(x²+eps²)), toplam integral',1,'GR ince kabuk fiziksel gerilim tensörü ayrıca belirlenmeli')
add(30,'Konveks analiz','rho=dotphi²/2+m²phi²/2, Hessian m²=1',s.eye(2),'V=phi²/2+phi⁴/4; V″ min',1)
add(31,'Optimizasyon','radial photon effective potential f/r²; critical r',s.solve(s.diff(f/r**2,r),r),'V=phi⁴/4-phi²/2 global min',-0.25)
add(32,'Mantık','eps≠0 ama st(eps)=0','True; null limit ≠ timelike for each eps','eps²>0 ama st(eps²)=0','True; nonzero probability not impossible')
add(33,'Kategori teorisi','3 merkez etiketi → {0,1}, quotient üzerinden', (2**3,2),'3 ayrı ölçüm sonucu → 2 karar, aynı quotient', (2**3,2),'Sayım; yeni dinamik oluşturmaz')
A=s.diag(1,e,e**2);T=s.kronecker_product(A,A)
add(34,'Tensör cebiri','Riemann bağımsız bileşen d=4',4**2*(4**2-1)//12,'A tensor A, rank ve det',(T.rank(),T.det()))
add(35,'Stokastik süreçler','simetrik iki durumlu toy model p=eps² N=eps^-2',.5*(-math.expm1(-2)),'amplitude damping T1=90us t=1us',-math.expm1(-1/90),'GR olay modeli fenomenolojik')
add(36,'İnterpolasyon','ufuk f(1±eps) difference',s.factor(f.subs(r,1+e)-f.subs(r,1-e)),'V′(±eps), V=phi²/2+phi⁴/4',(-e-e**3,e+e**3))
add(37,'Diferansiyel geometri','Rindler ds²=-x²dt²+dx²; R',0,'Berry phase spin-1/2 circle polar θ=pi/3',-math.pi/2,'Rindler düz metrik; Berry fazı kapalı yol ve adyabatik koşulda')
add(38,'Asimptotik analiz','gamma(v/c=1-eps)',series(1/s.sqrt(2*e-e**2),3),'massive G_E(k=1/eps)',series(e**2/(1+e**2),7))
add(39,'Tekillik teorisi','K(1+eps) and K(eps)',(12/(1+e)**6,12/e**6),'propagator on mass shell x=±eps',(1/e,-1/e),'Fiziksel tekillik kaldırılmaz')
add(40,'Algoritmalar','gamma eps=1e-18 direct vs stable',('inf',1/math.sqrt(2e-18-1e-36)),'small Bose occupation expm1 x=1e-12',1/math.expm1(1e-12),'Kararlı klasik hesapla aynı')
assert len(rows)==40
# GR: physical exact pp-wave scalar with variable phase / nonlinearity. phi=eps F(u/eps), R_uu=F′²; averaging over s.
phase=np.linspace(0,2*np.pi,131072,endpoint=False);Fprime=-np.sin(phase)-.8*np.sin(2*phase)
extra['GR_pp_wave']={'F_cos':.5,'F_harmonics_a04':float(np.mean(Fprime**2)), 'phase_modulated_sin':float(np.mean((np.cos(phase+1.3*np.sin(phase))*(1+1.3*np.cos(phase)))**2)), 'relative_harmonic_increase':float(np.mean(Fprime**2)/.5-1)}
# regular geometry candidate f=1-r²/(r³+l³), rs=1. no claim derived from ONL.
b=s.Symbol('b',positive=True);fr=1-r*r/(r**3+b);mf=r**3/(2*(r**3+b));rho=s.factor(2*s.diff(mf,r)/r**2);pt=s.factor(-s.diff(mf,r,2)/r);kre=s.factor(s.diff(fr,r,2)**2+4*(s.diff(fr,r)/r)**2+4*((1-fr)/r**2)**2)
extra['GR_core']={'rho_over_Mp2':str(rho),'p_t_over_Mp2':str(pt),'rho_plus_pt':str(s.factor(rho+pt)),'K_center':str(s.limit(kre,r,0,dir='+')),'critical_l':(4/27)**(1/3),'rows':[]}
for l in [.1,.3,.5,.53,.6]:
 roots=np.roots([1,-1,0,l**3]);extra['GR_core']['rows'].append(dict(l=l,horizons=sorted(float(y.real) for y in roots if abs(y.imag)<1e-9 and y.real>0),K_center=24/l**6))
# QFT source spectral matrix same MASTER17 normalization as earlier; stable Gaussian Hartree.
Nb=(3-math.sqrt(3))/2-.0072973525693/17; Cb=1-Nb; TOm=math.exp(-2*math.pi*Nb*Cb); j=np.arange(N); q=np.sqrt(2/N)*np.cos(2*np.pi*j/N); c=np.sqrt(2/N)*np.cos(4*np.pi*j/N); W=Cb*(np.outer(q,o)+np.outer(o,q))+Nb*(np.outer(c,o)+np.outer(o,c)); P=np.outer(o,o)
extra['QFT_hartree']=[]
for gear in [1,2]:
 B=Nb/TOm*L17+np.pi*Nb*gear*W; K0=I+B@B
 for lam in [0,1,10]:
  for lp in [0,.05]:
   M=K0.copy(); qh=.35
   for it in range(1000):
    ev,V=np.linalg.eigh(M); w=np.sqrt(ev); Q=(V*(.5/w/np.tanh(w/.6)))@V.T; var=float(o@Q@o)
    h2=2+6*.13*qh+lp*var; qhn=.5/math.sqrt(h2)/math.tanh(math.sqrt(h2)/.6)
    new=K0+.3*np.diag(np.diag(Q))+(3*lam*var+4*lp*qh)*P
    err=max(np.max(abs(new-M)),abs(qhn-qh));M=.55*M+.45*new;qh=.55*qh+.45*qhn
    if err<1e-12:break
   ev,V=np.linalg.eigh(M); w=np.sqrt(ev); weights=(o@V)**2; G0=float(np.sum(weights/ev)); var=float(np.sum(weights*.5/w/np.tanh(w/.6)))
   extra['QFT_hartree'].append(dict(gear=gear,lambda_Om=lam,portal=lp,var=var,G0=G0,min_mass2=float(ev.min()),weight_sum=float(weights.sum()),residual=float(err),poles=[(float(w[i]),float(weights[i])) for i in np.argsort(weights)[-3:][::-1]]))
# 4D power-counting and positive spectral constraint: fixed residues, k^2 G_E
extra['QFT_UV']=[dict(k=kv,positive_spectrum=kv**2*(.7/(kv**2+1)+.3/(kv**2+4)),higher_derivative=1/(1+kv**2/100)) for kv in [1,10,100,1000]]
# noncommuting fast projection: solve driven periodic mass Floquet across many k, exact monodromy
extra['QFT_floquet']=[]
for a2 in [.8,1.,1.2,3.8,4.,4.2]:
 for w in [1.,2.,10.]:
  period=math.pi/w
  def ode(t,y):
   M=y.reshape(2,2); return (np.array([[0,1],[-(a2+.4*math.cos(w*t)**2),0]])@M).ravel()
  sol=solve_ivp(ode,[0,period],np.eye(2).ravel(),rtol=1e-11,atol=1e-13,method='DOP853'); M=sol.y[:,-1].reshape(2,2); ev=np.linalg.eigvals(M); growth=max(0.,math.log(max(abs(ev)))/period)
  extra['QFT_floquet'].append(dict(k2m2=a2,omega=w,growth=growth,det_error=abs(np.linalg.det(M)-1)))
# Other physics branches: representative independently computed values; dimensionless unless marked.
branches=[]
def branch(name,eq,result,limit):branches.append(dict(area=name,equation=eq,result=result,interpretation=limit))
branch('Özel görelilik','m=M eps^alpha, v/c=1-eps',[(aa,(1e-12)**aa/math.sqrt(2e-12-1e-24)) for aa in [0,.5,1]],'Değişmez kütle ölçeklenmesi varsayımı')
branch('Klasik mekanik','x=eps cos(t/eps), m=1; mean K',.25,'Sonlu kinetik enerji; sürücü/kuvvet gerekir')
branch('Elektromanyetizma','plane wave E=cos phase, B=E, c=epsilon0=1; mean u',.5,'Alan genliği sabit; potansiyel O(eps)')
branch('Optik','two slit phase θ=eps, I/Imax=cos²(θ/2)',math.sin(1e-6/2)**2,'I kaybı; küçük faz korunur')
branch('Termodinamik','two level gap/T=ln(1/eps); excited p eps=1e-6',1e-6/(1+1e-6),'Gibbs modeli; yeni termodinamik yasa değil')
branch('İstatistiksel fizik','N=1e6, p=1e-6; event probability',-math.expm1(1e6*math.log1p(-1e-6)),'Bağımsız olaylar')
branch('Akışkanlar mekaniği','u=eps sin(y/eps), nu=1; mean viscous dissipation',.5,'Verilen kesme akışı; sürücü gerekir')
branch('Katı hal','2-band avoided crossing H=[[k,eps],[eps,-k]], k=0 eps=1e-4',2e-4,'gap; projeksiyonda kapanır')
branch('Atom fiziği','Stark-like 2-level weak perturbation: H=[[0,eps],[eps,1]], eps=1e-4',-2e-8/(1+math.sqrt(1+4e-8)),'ground energy shift')
branch('Nükleer fizik','WKB barrier transmission exponent S/hbar=10',math.exp(-20),'seçilmiş bariyer; nükleer etkileşim türetilmedi')
branch('Parçacık fiziği','two body threshold sqrt(s)=2m(1+eps), eps=1e-6, beta',math.sqrt((2e-6+1e-12)/(1+1e-6)**2),'kinematik faz uzayı')
branch('Plazma fiziği','Langmuir dispersion omega²=1+3k², k=eps=1e-3',3e-6,'sıcak plazma uzun dalga yaklaşımı')
branch('Kozmoloji','rapid oscillations V~phi^n, a doubles',[(n,(n-2)/(n+2),2**(-6*n/(n+2))) for n in [2,4,6]],'adiyabatik virial ortalaması')
branch('Kuantum bilgi/QEC','common coherent phase eps=1e-6, N=1e6',(math.sin(.5)**2,-.5*math.expm1(1e6*math.log(math.cos(1e-6)))),'same vs independent sign; not QEC logical rate')
extra['branches']=branches
# restore stable random phase computation avoiding cancellation
branches[-1]['result']=(math.sin(.5)**2,-.5*math.expm1(1e6*math.log1p(-2*math.sin(.5e-6)**2)))
# checks
assert gef.subs(r,1).det()==-1
assert all(abs(d['weight_sum']-1)<1e-12 and d['min_mass2']>0 for d in extra['QFT_hartree'])
assert max(d['det_error'] for d in extra['QFT_floquet'])<1e-8
with (p/'40_GR_QFT.csv').open('w',encoding='utf-8-sig',newline='') as h:
 wr=csv.DictWriter(h,fieldnames=list(rows[0]));wr.writeheader();wr.writerows(rows)
(p/'results.json').write_text(json.dumps({'40_dal':rows,**extra},ensure_ascii=False,indent=2,default=str),encoding='utf-8')
print('40 pairs:',len(rows));print(json.dumps(extra,ensure_ascii=False,indent=2,default=str))
