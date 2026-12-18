# ONL-X2 MASTER-FINAL — Sonlu araştırma programı ve devir kaydı

Araştırma sahibi: Niyazi ÖCAL, Ankara. 6 Aralık 2026. Temel referans: ONL-MASTER, X1, X2 R1–R8 ve R1–R7/U1. Bu çalışma R9 için planlanan optimizasyonu, koşullu büyüme denetimini ve bilimsel kapanış değerlendirmesini tek turda ele alır. Açık matematik problemlerinin çözüldüğü iddiası yoktur. UST ve Deney 1–3 yeniden başlatılmadı.

## 1. Korunan ONL gerçekleştirim

Tek geometrik merkez Ω₀, iki içsel yön etiketi −0/+0; H=C²⊗F(E), E=ℓ²(N;C). Sayısal alfabe N=3. U1 aday yasası q(x)=(|x_{+,∅}|²−|x_{−,∅}|²)/max(1,||x||²), a=1+.20q, θ=7t+.65q. H(t,x)=I₂⊗[H₀+aA₀+cosθ A_c+sinθ A_s+cos(ωt)B+sin(ωt)C]+.18 Jθ⊗P₀. Jθ=[[0,e^(−iθ)],[e^(iθ),0]]. N_j=g|x_j|²x_j/(1+|x_j|²), g=.25. i xdot=H(t,x)x+N(x). T=.2, ω=20,80. Katsayılar boyutsuz ve seçilmiş aday parametrelerdir; ONL aksiyomlarının zorunlu sonucu değildir. Aynı hedef denklem klasik ve WFA yöntemlerinde kullanıldı. R8 ile aynı RK2, nonlinear yaklaşım ve artık sertifikası; yalnızca üç hesaplama optimizasyonu değişti. Başlangıç A=(sqrt(.8),i sqrt(.2)), B=(sqrt(.35),sqrt(.65)), vakumda. Aktif rank/mertebe dinamik, temel alfabe sabit. Değişken geometrik metrik, genel stokastik etki ve sonsuz döngülü WFA dinamiği bu turda çalışılmadı.

## 2. Toplu optimizasyon: üç matematiksel mekanizma

Katmanlı WFA: f_s(w)=A_p[s,:] B_p(i₁)…B₁(i_p), r₀=1. Ortonormal son-ek bazında Σ_i B_p(i)B_p(i)*=I ve ||f||²=Σ_p||A_p||_F².

### 2.1. Kesin mertebe ön elemesi

Her k' ile sınırlı g için ||f−g||²≥Σ_{p>k'}||A_p||_F². İspat: derece sektörleri ortogonaldir ve g'nin dış sektör bileşeni sıfırdır. Kuyruk δ²'yi aşarsa hiçbir rank cap bu adayı kabul edilebilir yapamaz. R8'in her k için beş rank cap değerlendiren taramasını değiştirmeden fizibilitesi olmayan derece adayları elenir. Bu ön eleme matematiksel olarak kesin aritmetikte güvenlidir; programda 1e−13 tampon kullanıldı, interval doğrulaması yoktur. Önceki başarılı aday yeniden denenir, her sekizinci adımda tarama tekrarlanır. Yerel seçim optimumu yalnız taranan adaylara ilişkindir; warm-start nedeniyle her adımda bile küresel aday minimumu garanti edilmez.

### 2.2. Tekrar edilen SVD'yi kaldırma

Girdi sağdan ortonormal son-ek bazında bulunduğundan derece kesmesi bu baz özelliğini bozmaz. Başlangıçta yapılan alttan üste ortonormalleştirme tekrarına gerek yoktur. Üstten alta erişilebilir satır projeksiyonu sonrası norm hesabı için yeniden ortonormalleştirme korunur. Her adayın gerçek fark normu ayrı WFA farkı üzerinden ölçülür. Dejenere SVD bazları farklı olabilir; aynı minimum rank veya aynı yörünge genel durumda garanti edilmez.

### 2.3. Sınırsız üretici normunu momentlerle hesaplama

Her katmanda E₀=F₀=0; harf enerjisi i=1,…,N. E_p=Σ_i B_p(i)[E_(p−1)+iI]B_p(i)*. F_p=Σ_i B_p(i)[F_(p−1)+2iE_(p−1)+i²I]B_p(i)*. İspat: kelime enerjisi i+λ_tail, karesi i²+2iλ_tail+λ_tail²; ortonormal son-ek bazından zeroth moment I. İndüksiyonla E_p ve F_p sırasıyla birinci ve ikinci enerji momentinin Gram matrisleridir. ||H₀ f||²=Σ_p tr(A_p F_p A_p*). Önceki enerji blok-lift ve ek SVD yerine doğrudan küçük matris çarpımları. r=max r_p ise yoğun aritmetik O(k N r³), bellek O(r²) ek çalışma alanı (girdi ve kopyalar hariç). H₀ sınırsızdır; bu hesap sonlu derece desteği için geçerli.

## 3. Dinamik otomat büyümesi

Bir ön-ek kuplajı T_uv=L_u L_v* için quotient kökü değiştirir, prefix zinciri ekler. Sonlu katmanlı ortak altgraf derleyicisinde her terim en fazla 2(k+1)|u| yeni durum gerektirir. C_k=2(k+1)Σ_terms |u|, burada terim sayısı ve kelimeler sabit operatör listesine aittir. H₀ blok-lift ≤2d, aynı katmanlı skaler nonlinear yaklaşım ve yerel derece-0/1 katkılar için sabit ek durum sayısı c_loc (örneğin 2N üst sınırı yeterlidir). Doğrudan toplam, ortak terminal ve tam sadeleştirme boyutu artırmaz. Böylece bir RHS değerlendirmesi d_RHS≤3d+C_k+c_loc; RK2 orta adım ≤4d+C_k+c_loc, son adım ≤13d+4(C_k+c_loc). Bu kaba yapı sınırı genel polinomsal zaman garantisi değildir. Rank cap r ve k için d≤1+kr yalnızca o cap gerekli hata toleransını sağlarsa; kabul edilebilir aday yoksa fallback daha büyük olabilir. Ardışık zaman adımlarında üstel büyüme engeli kalkmaz. R5/R6'daki Hankel/Schmidt alt sınırları geçerlidir. Genel küresel optimum ve döngülü sonsuz WFA dinamiği açık.

## 4. Birleşik hata ve varsayım denetimi

Normu bir olan hedef x için, H(t,x) öz-eşlenik, N global Lipschitz, |q(x)−q(y)|≤2||x−y||. H(t,x)−H(t,y) sınırlı ve FB-Lipschitz. Böylece L=FB+1.5g=1.16282861326315. R=i ydot−H(t,y)y−N(y) ve J_j=||y(t_j+)−y(t_j−)||. E(T)≤e^(LT)[E(0)+∫||R||+ΣJ_j]. İspat: fark denkleminde H(t,y)e üniter yayılım sağlar, (H(t,x)−H(t,y))x normu FB||e||, nonlinear fark 1.5g||e||; Grönwall ve sıçramada üçgen eşitsizliği. R8 parça doğrusal interpolantı ve orta nokta Lipschitz artık sınırı kullanılır. Nonlinear yüksek sektör yaklaşımı c=g s₂/[2(1+s₂)] için hata ≤c sqrt(s₂), s₂=Σ_{p≥2}||A_p||². Tam mertebe dışı RHS desteği k+3 içinde hesaplanır. Kayan nokta ve SVD hatası interval aritmetiğiyle sertifikalanmadı.

R5 için daha güvenli kullanım: derece koruyan H₀ ve diagonal durum-bağımlı faz ile off-diagonal kuplaj C=Σ_d C_d. Tam çözümün kendi yörüngesindeki diagonal propagatör dereceyi korur. Dyson serisinden kuyruk ≤Σ_{n>k−k₀}a_n(T), G(z)=exp(Σ A_d z^d), A_d=∫||C_d||. Bu ifade tek başına tam çözüm ile Galerkin çözümünün farkı değildir. Galerkin y_k için R=−(I−P_k)C(t,y_k)y_k (işaret normu etkilemez) ve güvenli sınır E(T)≤e^(LT)∫||R||. Sadece |p−q|≤b olan kuplaj varsa ||R||≤||C||·||P_{k−b<p≤k}y_k||; bu sınır y_k'nın kendi derece yayılım kuyruğuyla birleştirilebilir. R5'te verilen doğrudan nonlinear Galerkin eşit sınırı bu daha güçlü varsayımlar/türetim gösterilmeden genel teorem olarak kullanılmamalı. Önceki sayısal sonuçlar korunur. R1 stochastic sınırları global Lipschitz, moment ve difüzyon artık koşullarına bağlıdır; bu final turda genel stochastic yeniden ispatlanmadı. R8 kaynak kodundaki ω=0 kosinüs tutma/kapama ayrımı raporlanmıştı; bu turda ω>0 kullanıldı, sıfır frekans sonucu yok. R1–R8'in bütün ispatlarının formal denetimi yapılmadı.

## 5. Yeni hesaplama protokolü ve sonuçları

OPENBLAS_NUM_THREADS=1 python run_final.py. 54 yeni denetim: k=2,3,4; iki başlangıç; üç ara zaman adımı; rank cap=1,2,4. Moment norm farkı en fazla 1.041e−17, açık/örtük sıkıştırma kaybı farkı en fazla 3.470e−18. 54/54. Eski/yeni kayıp değerleri CSV'de ayrı. 18 dinamik karşılaştırma: altı senaryo, klasik seyrek RK2, R8 warm-start, FINAL ön elemeli WFA. k=3 dört koşul ve k=5 iki koşul, h=.005/.0025. Referans k=7 DOP853, 6560 kompleks katsayı. Artık klasik guard k=8; WFA örtük k+3. Her yöntem 0.01 ortak hesaplanan hata bütçesini sağladı (18/18). Referans sonlu çözüm, sonsuz dinamiğin doğrudan ölçümü değildir. Altı senaryo boyunca toplam süre: klasik 1.064076 s, R8 warm 14.140624 s, FINAL 13.813495 s. Aday sayısı 1190→720 (%39.50 azalma), seçim süresi .958922→.642169 s (%33.03), toplam WFA süre azalması %2.31. Altı FINAL çalışmanın toplam artık hesabı 9.348594 s, yaklaşık %67.68. En büyük hesaplanan FINAL hata sınırı .00537530521, sonlu referansa maksimum fark .000306892213. R8 warm ile FINAL hesaplanan hata sınırı farkı ≤9.82e−15; referansa hata normu farkı yaklaşık 2e−16 veya daha küçük. Bu aynı yörüngeyi bire bir ispatlamaz. k=5 açık 728 kompleks katsayı, FINAL en çok 157 saklanan katsayı; k=3 açık 80, WFA 157. Bu toplam peak RAM değil. Klasik süre her altı vakada daha küçük; hız üstünlüğü yok. Tek çalıştırma süreleri; donanımdan bağımsız değil. Referans ve guard hazırlanması ile son teşhis amaçlı açık vektör oluşturma süre dışı; klasik model oluşturma süre içinde. Eşit tolerans, eşit gerçek hata demek değil.

## 6. Araştırma kapanış matrisi

- R1: koşullu stokastik birleşik hata; genel formal/stochastic doğrulama açık.
- R2: yüksek mertebeli cebir, sınırsız üretici, komütatör ve sonlu kesit; belirtilen operatör koşullarında.
- R3: anlık adaptif kaynak ve hata bütçesi; küresel optimum yok.
- R4: TT örtük hesap ve ardışık sıkıştırma; düşük rank koşullu.
- R5: önceden derece kuyruğu ve rank sınırları; Galerkin genellemesi §4'te sınırlandırıldı, üstel rank karşı örneği mevcut.
- R6: WFA eşdeğerliği, transfer normları, sınırlı dinamik sınıfı; genel küçük otomat garantisi yok.
- R7: tam ve yaklaşık minimizasyon; genel optimum ve hız üstünlüğü yok.
- U1: etkin merkez yasası aday parametrelerle kuruldu, her eski vaka bire bir yeniden çalıştırılmadı.
- R8: katmanlı otomat integrasyonu ve etkin geri besleme; genel döngülü ve nonlinear kapanış yok.
- FINAL: derece ön eleme, redundant SVD azaltma, moment hesabı, koşullu büyüme sınırı; 72 yeni denetim/karşılaştırma. Açık problemler yeni R adımları olarak otomatik başlatılmayacak.

## 7. Deney 3 ve bilimsel statü

Deney 3 kapalı kalır. Küçük otomatın verildiği durumda kesin eşdeğerlik polinomsaldır; genel NP-tam girdiden polinomsal maliyetle yeterli küçük otomat üretimi ve dinamik büyüme kontrolü gösterilmemiştir. P=NP/P≠NP ispatı yok. ONL-U1'in diğer standart adaptif yöntemlerden bağımsız genel katkısı, fiziksel gerçekliği ve tüm aksiyomların bağımsızlığı ispatlanmadı. U1 dinamik model aynı hedefte klasik ve WFA karşılaştırmasında ortak tutuldu; hesaplama mimarisi farkı tek başına ONL ontolojisinin özgünlüğünü göstermez. Ağırlıklı otomatların SVD/minimizasyon teorisi için Balle, Panangaden, Precup, https://arxiv.org/abs/1711.05994 ; bu matematiksel araçlar standarttır. Lean, interval aritmetiği, genel değişken metrik, tüm sayı tiplerinin ortak gerçekleştirimleri ve genel hesaplama karmaşıklığı açık. Mevcut araştırma döngüsü tamamlandı; açık problemler açık olarak arşivlendi. Yeni deney ancak açık kullanıcı talebiyle ve belirli araştırma hipoteziyle başlatılır.

## 8. Arşiv ve yeniden üretim

Önceki X1, R1–R8 ve U1 ZIP'leri değişmeden paketlenmiştir. Yeni kod ve CSV/log ayrı; r8/ dizini yeni kodun özgün R8 bağımlılıklarını içerir. SHA256SUMS.txt paket üyelerinin hash'lerini içerir. Önceki hesaplamalar bu turda yeniden çalıştırılmadı. Bu rapor tam sohbet transkripti veya tüm eski teoremlerin bağımsız yeniden ispatı değildir; mevcut araştırma için kapanış ve devir belgesidir.
