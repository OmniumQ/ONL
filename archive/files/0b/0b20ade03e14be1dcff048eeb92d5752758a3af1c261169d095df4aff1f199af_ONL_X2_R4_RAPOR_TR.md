# ONL-X2 R4 — Örtük tensör kaynakları ve artık sertifikası

Araştırmacı: Niyazi ÖCAL · 6 Aralık 2026. R2/R3'ün tam tensör modeli ve katsayıları korunur; R4 yeni gerçekleştirimdir. Tek merkez Ω₀; sıfırıncı derece skaler sektör, farklı geometrik merkez değildir. Deney 3 kapalıdır. Bu matematiksel ve sayısal çalışma fiziksel deney değildir; literatür önceliği iddiası yoktur.

## 1. Ortak uzay ve örtük temsil

E=ℓ²(N;C), F(E)=⊕_{p≥0} E^{⊗p}, H₀e_w=(Σ_j w_j)e_w (matematiksel indis 1'den başlar). Sonlu N=3 temel mod ve derece k kesiminde boyut Σ_{p=0}^k N^p. Her sektör z_p(i₁,...,i_p)=G₁[i₁]...G_p[i_p], G_j∈C^{r_{j−1}×N×r_j}, r₀=r_p=1. p≥2, ortak iç rank r için parametre sayısı 2Nr+(p−2)Nr²; genel üst sınır pNr². Sektörlerin toplamı ≤1+Σ_{p=1}^k pNr²=1+Nr²k(k+1)/2. Bu sınır yalnızca rank r garanti edildiğinde anlamlıdır. TT temel yöntemleri: I. Oseledets, Tensor-Train Decomposition, SIAM J. Sci. Comput. 33(5), 2011, DOI 10.1137/090752286 (https://doi.org/10.1137/090752286).

## 2. Tam operatörün örtük hesabı

L_u e_w=e_{uw}, L_v* e_{vw}=e_w, uymayan öneklerde sıfır. T_{u,v}=L_u L_v*. TT'de L_u rank-1 one-hot çekirdekleri öne ekler, L_v* ilk |v| çekirdeğini ilgili indislerde kontrakte eder. H₀ bir tek-mod diagonal operatör toplamı olduğundan MPO rankı ≤2: ilk çekirdek [G₁,hG₁]; ortadaki blok [[G_j,hG_j],[0,G_j]]; son [hG_p;G_p]. Çarpım bütün tekil yerlerdeki h katkılarını birer kez toplar. R2 a0, ac, as ve komütatör katsayıları r2_model.py'da aynen korunur. A=a(L₀+L₀*), B=b(L₁+L₁*) için [A,B]/ab=T_{01,∅}−T_{10,∅}+T_{0,1}−T_{1,0}+T_{∅,10}−T_{∅,01} (kod indisleri 0,1). İspat: L_i*L_j=0, i≠j; iki çarpımın açılımı. Komütatör sonsuz uzayda hesaplandıktan sonra aktif kesit alınır, erken kesme hatası eklenmez. Katsayılar ilk üç moda ve en fazla üçüncü dereceye destekli; k+3 dışına tam H(t)y çıktısı yok. Kod dense guard üretmez, örtük sektörleri oluşturur. Referans doğrulaması için küçük açık vektörler ayrıca üretilir. Gerçek sonsuz destekli katsayılarda dış kuyruk için ayrı analitik sınır gerekir.

## 3. Rank kesme ve ardışık operatör toplamı

QR ile sol ortogonalleştirme, sağdan SVD ile sıkıştırma; her bağda atılan tekil değer kareleri toplanır. Sektör için ||a−a_r||² ≤ Σ_j Σ_{l>r_j}σ_{j,l}² (ardışık ortogonal kesmeler); ortogonal sektörler için kareler toplanır. Kod her bağa yerel eps²/(p−1), sektörler arasında eps²/sektör sayısı ayırır. Maksimum rank sınırı yerel toleransı engellerse gerçek atılan kuyruk kaydedilir, eps sağlandı diye varsayılmaz. Tek SVD taramasında rank belirlenir; R3'ün aday tarama algoritmasının birebir yeniden uygulanması değildir. TT toplamının blok diagonal çekirdekleri büyük ara temsiller üretebilir.

Ardışık toplam: H_p y=Σ_{l=1}^M a_l, b₀=0, b_j=Round(b_{j−1}+Σ_{l∈batch_j}a_l). Her round için ||b_j−(b_{j−1}+Σ a_l)||≤e_{p,j}. İndüksiyon ve üçgen eşitsizliği ile ||H_p y−b_final||≤Σ_j e_{p,j}. Sektörler ortogonal olduğundan ||Hy−H̃y||≤δ_y=[Σ_p(Σ_j e_{p,j})²]^{1/2}. Aynı sonuç v için δ_v. Kod gruplarda üç terim, rank cap 12, sektör başı 1e−10 rounding toleransı kullanır. Rank cap nedeniyle kuyruk daha büyük olabilir; tamamı ölçülür. Bu ikinci yöntem artık hesaplamasında kullanılır; solver adımı hâlâ ilk yöntemin örtük, sıkıştırılmamış H toplamını kullanır. Düşük ara temsil sayısı toplam bellek veya duvar saati garantisi değildir.

## 4. R3 birleşik hata teoreminin örtük gerçekleştirilmesi

Tam ortalama hedef i x'=H(t)x+N(x), H(t)=H₀+C(t), H₀ sabit self-adjoint, C(t) bounded self-adjoint, N_j(z)=g|z_j|²/(1+|z_j|²)z_j, g=.25, L≤1.5g. R2/R3 katsayıları değişmez. Sayısal solver, N'nin yalnızca vakum bileşenini (N₀) kullanır. Bu bir yaklaşım kararıdır; hedef denklem değişmez. Q₀=I−P₀, ||N(y)−N₀(y)||≤g(Σ_{w≠∅}|y_w|⁶)^{1/2}≤g||Q₀y||³. İlk eşitsizlik paydanın ≥1 olmasından, ikinci ℓ⁶≤ℓ² ilişkisinden gelir. Genlik yüksekse bound gevşer.

Parçalı doğrusal rekonstrüksiyon y(t)=y_m+(t−m)v, v=(y₁−y₀)/h, y_m=(y₀+y₁)/2. R(t)=iv−H(t)y(t)−N(y(t)). r̃_m=iv−H̃(m)y_m−N₀(y_m). ||R(m)||≤||r̃_m||+δ_y+g||Q₀y_m||³. M'≥sup||C'(t)||, K̃=||H̃(m)v||+δ_v+L||v||+M'(||y_m||+h||v||/2). Fark R(t)−R(m) en fazla |t−m|K̃; bu yüzden
$$c_j=h[||r̃_m||+δ_y+g||Q₀y_m||³]+h²K̃/4.$$
R3 propagator/Duhamel/Grönwall teoremi:
$$||x(T)−y(T)||≤e^{LT}(||x(0)−y(0)||+Σ_j c_j+Σ_j J_j).$$
Sıçramalar varsa J_j=||y(t_j+)−y(t_j−)||. Deneylerde sabit derece kesimi, ranklar çekirdeklerde değişir ama endpoint rekonstrüksiyonu süreklidir; J=0. Kayıp sıkıştırma ve integrasyon hataları gerçek artıkta yer alır, tekrar eklenmez. R2 hızlı dinamik sınırı, varsayımları altında ayrıca eklenebilir; R4 mikro dinamiği yeniden simüle etmedi. R1/R2 stokastik model yeniden denenmedi. Duruma bağlı geometri ve simetrik Fock TT bu aşamada uygulanmadı. T=.4, h=.01 veya .005. Analitik hata eşitsizlikleri kesin; sayısal değerler normal floating-point, interval arithmetic yoktur. Sonsuz hedef için artık desteği analitik olarak tamamlanmıştır; referans karşılaştırmaları ise sonlu k=6 (1093) ve k=5 (364) arasındadır. Refine farkı 4.807766996e−5; fark tek başına kesin referans hata sınırı değildir. Sayısal assert bu farkı tolerans olarak kullanır, sonsuz referansı ispatlamaz.

## 5. Denetimler ve sonuçlar

12 rastgele örnek (k=2..5, her biri 3), bağımsız R2 sparse operatör karşılaştırması, norm, SVD kesme kuyruğu. Maksimum göreli farklar sırasıyla 2.915e−16, 2.657e−16, 4.072e−16. 6 dinamik çalışma, 5 rank-1 büyük sektör örneği, 2 aynı-yörünge artık sıkıştırma karşılaştırması (her birinde 40 adım, adım başına iki operatör norm üst sınırı; toplam 160 karşılaştırma). Baseline sonuçları results.csv ve trace.csv; iyileştirilmiş artık compressed_residual.csv, compressed_trace.csv; large_implicit.csv; checks.csv; run.log, compressed_run.log.

k=10,h=.01: açık aktif 88573, açık guard 2391484; TT durum peak 628, rank 5; sonlu referansa fark 2.55537e−5, analitik sertifika 0.0025309072133. h=.005: 541 katsayı, fark 2.06676e−5, sertifika 0.0012919918318. k=7 rank cap4 ve sıfır yerel eps (rank sınırı dolayısıyla kuyruk sıfır olmak zorunda değil): peak 715, sertifika 0.002554809595; cap8 ve 2e−6 yerel toplam hedef: peak 520, sertifika 0.002532487363. Her 6 deney referans farkı + kayıtlı refinement kontrolünde sınırı sağladı. 

İkinci artık hesabı k=7: baseline tek artık/Hv temsil sayısı 538108, compressed proxy 11304, sertifika 0.002532508416. k=10: 825019→13507; sertifika 0.002530950884, artış 4.36704e−8. Proxy baseline'da tek residual veya Hv'nin tüm sektör TT katsayı toplamı; yeni yöntemde tek grup toplamı veya saklanan residual/Hv/Hym temsilinin maksimumu. Aynı anda bulunan nesnelerin toplamı, QR/SVD çalışma belleği ve solver adımının ham operatör toplamı dahil değil. Karşılaştırma aynı yörüngeyi kullanır, denetimde baseline da çalıştırılır; zaman üstünlüğü iddia edilmez. Aday seçiminin her bağı tek SVD'den belirlenir; global optimum ve genel maliyet azaltımı ispatlanmadı.

Ürün durumları p=10,20,40,100,200: z=(1,2i,3)/sqrt(14), faz exp(−it j), t=.317. ||H₀ z^{⊗p}||²=p Var(h)+p² E(h)²; μ=18/7, ikinci moment 7, varyans 19/49 (doğrudan hesap). 200 mertebe açık boyut 3^200≈2.65614e95; 600 TT katsayısı. Beş norm ve enerji normu denetimi, maksimum enerji normu mutlak farkı 7.96e−13. Bu özel ayrışabilir, serbest dinamik testidir, yüksek mertebede tam kuplajlı genel simülasyon değildir.

## 6. Karmaşıklık ve Deney 3 kararı

Sabit p ve bond rank R için QR/SVD ve norm hesabı O(p N R³) tipik yoğun çekirdek aritmetiği; toplam, ön ek işlemleri ve MPO etkisi sınırlı sayıda terimle rankı kontrol edilebilir biçimde artırır. k sektörün toplamı O(k² N R³) çarpanlarına ve terim/rank/sıkıştırma sayısına bağlıdır; bit karmaşıklığı, koşullandırma ve istenen hassasiyet ayrıca değerlendirilmelidir. Sınır rankın düşük kalması ve katsayıların örtük elde edilebilirliği şartlarına bağlıdır. Örneğin |Φ_q>=N^{-q/2}Σ_{w∈[N]^q}|w>|w>, p=2q. Orta matris N^{-q/2}I_{N^q}; Schmidt/TT rankı N^q. Rank r en iyi hata sqrt(1−r/N^q), dolayısıyla sabit hata η<1 için r≥(1−η²)N^q. Bu örnek TT temsiline özgü engeldir, P≠NP ispatı değildir. R4 Deney 3'ü yeniden açmayı haklı çıkaracak genel polinomsal SAT kararı veya düşük rank garantisi sağlamadı. R5 önerisi: durum-bağımlı rank büyümesini önceden tahmin eden teorem, uyarlamalı hata tahsisi, tüm ara maliyetleri içeren ölçüm, yüksek rank zorlayıcı örnekler; koşullar uygunsa Deney 3'te ayrıca değerlendirilebilir. Şu anda kapalı kalır.

## 7. Yeniden üretim

Python 3, NumPy, SciPy; OPENBLAS_NUM_THREADS=1 python run.py, ardından OPENBLAS_NUM_THREADS=1 python residual_compression.py. Tohum 20261206. r2_model.py yalnız fonksiyon ve sabitler (R2 çalışması tekrar başlatılmaz). Özgün CSV ve loglar korunur. R4 yalnızca tam tensör modeli için uygulandı; simetrik, genel stokastik, Lean doğrulama ve fiziksel cihaz kapsam dışı. İlk iki araç çağrısı parametre/oturum nedeniyle çalışmadı; nihai kod ve loglar başarılı çalıştırmanın kayıtlarıdır. 
