# ONL-X2 / R1 — Birleşik stokastik, çok ölçekli ve değişken ranklı hata teoremi

**Araştırma sahibi:** Niyazi ÖCAL · Ankara · 6 Aralık 2026

X2, kullanıcının ONL-X2 mesajıyla bağımsız ONL kapsamında başlatılan ilk aşamadır. ONL-X1/ONL_X1_RAPOR_TR.md §3, §7–9 ve ONL-MASTER'daki tek merkez ilkesi referanstır. UST, Deney 1, Deney 2, Deney 3 ve QEC yeniden açılmaz. R1, X2'nin 18 hedefinin tamamlanması değildir. Yeni model seçimleri ve matematiksel ispatlar aşağıda ayrılır. Literatür özgünlüğü veya fiziksel mekanizma iddiası yoktur.

## 1. Model ve varsayımlar

Tek merkez Ω₀ ve geometrik taban korunur. Ortak ayrılabilir Hilbert uzayı H (kompleks ise gerçekleştirme ile); sonlu içsel kaynaklar ortogonal projektör P(t) ile temsil edilir. Geometrik boyut ile kaynak rankı aynı değildir. Zaman boyutsuzdur. W, aynı filtrelenmiş olasılık uzayında q-boyutlu standart Brownian hareketidir; daha genel silindirik Wiener için Hilbert–Schmidt koşulu gerekir. F(t,x), G(t,x) ölçülebilir, düzgün global Lipschitz (sırasıyla L, β), sıfırdaki değerleri t boyunca sınırlı; F için tek taraflı Lipschitz sabiti α: Re〈x−y,F(t,x)−F(t,y)〉≤α||x−y||². G normu Hilbert–Schmidt. Dε(t) sınırlı doğrusal, normu ≤M1, sürekli; Kε(t)=∫₀ᵗDε(s)ds, ||Kε||≤k. X0,Y0 kare integrallenebilir; aynı Brownian yolu ile karşılaştırma. F, doğrusal/nonlinear/kuplaj ve diğer düzgün model bileşenlerinin toplamıdır, bunların ayrı çözülmesi gerekmez.

Tam sistem:
$$dX=[F(t,X)+D_ε(t)X]dt+G(t,X)dW.$$
Yaklaşık sistem (sonlu sayıda deterministik geçiş anı dışında):
$$dY=b(t,Y)dt+\sigma(t,Y)dW.$$
Ölçülebilir global Lipschitz b,σ ve sınırlı başlangıç büyümesi varsayılsın; ya da kare integrallenebilir verilen yaklaşık Itô süreci kullanılsın. Bu koşullarda Picard iterasyonu/Itô izometrisi ile standart güçlü varlık-teklik elde edilir; yerel Lipschitz, patlama, rastgele geçişler ve sınırsız üreticiler bu ispatın dışında. Ortak Hilbert uzayında norm ve beklenen değer hesaplanır. rms(Z)=(E||Z||²)^(1/2). M=sup rms(X), F*=sup rms(F(t,X)), G*=sup rms_HS(G(t,X)) sonludur.

Artıklar:
$$r=F(t,Y)-b(t,Y),\quad s=G(t,Y)-\sigma(t,Y).$$
$r_2(t)=\|r\|_{L^2}$, $s_2(t)=\|s\|_{L^2(HS)}$. Bunlar model, kuplaj, cebirsel/tensörel kesme gibi hataları ancak gerçekten b,σ farkında ölçüldükleri ölçüde kapsar; bağımsız 18 alanın tamamını otomatik olarak ispatlamaz.

## 2. Hızlı dinamik düzeltmesi ve ispat

Dε(t)=−i[B cos(t/ε)+C sin(t/ε)] (B,C sınırlı self-adjoint) için Kε=−iε[B sin(t/ε)+C(1−cos(t/ε))], k=εM0, M0=||B||+2||C||, M1=||B||+||C||. Sabit genlik, sonlu T.

Z=(I−Kε)X−Y, V=(I−Kε)X. Itô ürün kuralı (deterministik K sonlu varyasyon; çapraz kuadratik varyasyon yok):
$$dZ=[F(t,V)-F(t,Y)+R]dt+[G(t,V)-G(t,Y)+S]dW,$$
$$R=r+F(t,X)-F(t,V)-Kε[F(t,X)+DεX],$$
$$S=s+G(t,X)-G(t,V)-Kε G(t,X).$$
Minkowski ve Lipschitz:
$$\|R\|_{L^2}\le R_*=r_2+k[(L+M1)M+F_*],$$
$$\|S\|_{L^2(HS)}\le S_*=s_2+k[βM+G_*].$$
Itô formülü e=E||Z||², martingale lokalizasyonu ve integrallenebilirlik ile; 2〈Z,R〉≤||Z||²+||R||²; ||G(V)−G(Y)+S||²_HS≤2β²||Z||²+2||S||²_HS:
$$e'\le c e+R_*^2+2S_*^2,\quad c=2α+1+2β².$$
Deterministik t_a,t_b arasındaki geçişsiz aralıkta:
$$e(t_b^-)\le e^{c(t_b-t_a)}e(t_a^+)+\int_{t_a}^{t_b}e^{c(t_b-s)}(R_*^2(s)+2S_*^2(s))ds.$$
Geçişte X,K sürekli; Y^+−Y^− için J_j=||Y^+−Y^−||_L2. Minkowski:
$$\sqrt{e(t_j^+)}\le \sqrt{e(t_j^-)}+J_j.$$
Başlangıç K(0)=0, E0=||X0−Y0||_L2. Yukarıdaki aralık ve geçiş bağıntılarıyla E(t)=√e üst sınırı ilerletilir. Son birleşik sertifika:
$$\|X(T)-Y(T)\|_{L^2}\le E(T)+kM.$$
Bu üst sınırda sürüklenme-difüzyon artıkları ve hızlı değişim aynı hata denklemine girer; çapraz terimler Cauchy–Schwarz/Young ile üstten sınırlandırılmıştır. Optimal sabit iddia edilmez. ε→0, başlangıç hatası→0, r2,s2→0 L²(0,T), toplam J→0 ve sabitler uniform sınırlı ise son zaman rms→0. Sonlu sabit T için aralık bağıntısının teleskopik kullanımı ile geçişlerin toplamı kontrol edilir. Markov: P(||X−Y||>a)≤(E+kM)²/a². Bu yol boyunca sup norm ispatı değildir. Hızlı difüzyonun ortalaması, hızla büyüyen genlik ve genel homogenizasyon burada yoktur.

## 3. Kaynak rankı, açısal taşıma, ONL-AS

Norm-C1 ortogonal P(t), sabit ranklı aralıklar; Y0∈ran P0:
$$b=\dot P Y+PF(t,Y),\quad \sigma=PG(t,Y).$$
Pdot P P=0. Itô ürün kuralı (deterministik P) ile Y∈ran P korunur; r=(I−P)F(t,Y)−Pdot Y, s=(I−P)G(t,Y). t_j'de Y^+=P^+Y^-; J_j=||(I−P^+)Y^-||_L2. İç içe rank artırımı J=0, azaltımı gerçek kayıp taşır. Normalizasyon kullanılırsa ilave hata ayrıca eklenmelidir. Norm-C1 üniter W(t) (Brownian W ile karıştırmamak için U(t) kullanılsın) ile X_lab=UX, Y_lab=UY; sürüklenme U b+Udot Y, difüzyon Uσ, hata normu aynı; U(t)=exp(−iθ(t)H) serbest açı. Duruma bağlı stokastik U için ek Itô terimleri gerekir. Aktif rank değişikliği, geometrik boyut değişikliği değildir.

ONL-AS için yeni hedef: her aralıkta hesaplanabilir güvenli r2,s2,J sınırlarını sağlayan P seçimi ve yukarıdaki E(T)+kM≤tol şartıyla kaynak maliyeti minimizasyonu. Optimum veya online optimalite kurulmadı. J≤M_Y gibi kaba garanti kullanılabilir; gözlenen örneklem J tam analitik sertifika değildir. Tensör ve jet kesmeleri aynı artık çerçevesine ancak uygun gömme, norm ve katsayı sınırları kurulduğunda bağlanabilir.

## 4. Hesaplama

run.py: NumPy/SciPy, seed 20261206, 8 kompleks mod, T=.5, A diyagonal .1.. .8 ve komşu kuplaj .18/(j+1); B reel komşu .12/(j+1); C imajiner eşlenik komşu .10/(j+1). F=−i(Ax+g|x_j|²x_j/(1+|x_j|²)), g=.25, L=||A||+1.5g, α=1.5g. G=σx (tek gerçek Brownian), β=σ. Başlangıç x_j∝.35^j, norm 1. Itô ile E||X(t)||²=exp(σ²t); projeksiyonlu Y için ≤exp(σ²t). M=exp(σ²T/2), F*≤LM, G*≤σM. Sabit koordinat P üzerinde r2≤||(I−P)AP||M, s2=0; nonlinear bileşen bazlı olduğundan kaçak yok. Sertifika aralıkta R*,S* sabit üst sınırlarla kullanılır. Geçiş J=M küçülme için kaba, büyüme için 0. Başlangıç normalize edilmeden projekte edilir; hata ||(I−P0)x0||.

ε=.05,.01,.0025; σ=0,.2,.5; sabit rank4 ve zamanlanmış rank 2→5→3 (t=.125,.375), 18 koşul. σ=0 tek deterministik yol, diğer 128 Brownian yol; aynı Brownian artıkları tüm vakalarda ve iki zaman çözünürlüğünde paylaşılır, bağımsız vaka istatistiği değildir. Orta nokta üstel lineer operatör, iki yarım nonlinear faz, tam skaler Itô gürültü çarpanı ile ayrıştırma; 1024/2048 adım. Son noktada π,37,300 açısal hızları ile aynı dönüşümün norm değişmezliği denetlendi; laboratuvar denklemi bağımsız entegre edilmedi. Örneklem RMS analitik beklentinin yaklaşık karşılaştırması; ince/kaba fark rigoröz integrasyon hata üst sınırı değil.

18/18 örneklem karşılaştırması sınır altında; maksimum rms_error/bound=.3053241539, maksimum norm çarpanı farkı 6.66134e−14, maksimum ince/kaba RMS farkı 6.78313e−6, uç nokta dönme farkı double precision 0. Küçülme analitik J≈1–1.0645 iken gözlenen J≈5.56e−5–5.98e−5. Bu ciddi gevşeklik sonraki iyileştirme hedefidir. Daha hızlı salınım toplam hatayı her zaman azaltmaz; başlangıç ve kuplaj hataları taban oluşturur. Fiziksel veya hesaplama hız üstünlüğü çıkarılmaz. results.csv tüm değerleri, summary.json toplu sonuçları içerir. 18 bağımsız teorem değil. Denklemler ve analitik sertifika koşulları altında matematiksel sonuç; deneysel istatistik teoremin kanıtı değil.

## 5. X2 devam noktası

İlk aşama: global Lipschitz sınırlı dinamik, deterministik rank geçişi, hızlı sürüklenme ve aynı Brownian gürültüsü birleşik hata teoremi; 18 sayısal denetim. Açık: yüksek mertebeli jet/tensör kesme artıklarının hesaplanabilir üst sınırları, genel sınırsız operatörler, gerçek dinamik topoloji/metrik değişimi, duruma bağlı rastgele geçişler, hızlı difüzyon, yüksek mertebeli komütatör etkisi, bilgi teorisiyle nicel bağlantı, adaptif optimizasyon, Lean 4 doğrulaması, özgünlük literatür denetimi. X1'in 17 aksiyomunun genel bağımsızlığı açık. Kullanıcının belirttiği çok hızlı mikro süreç hipotezi fiziksel olarak doğrulanmış sayılmaz.

Standart matematik arka planı: Itô formülü ve Hilbert uzayı stokastik evrim denklemleri (https://doi.org/10.1155/2013/798549); periyodik stokastik ortalama teorisi (https://arxiv.org/abs/1812.03277); hızlı difüzyon ortalamasının ayrı niteliği (https://doi.org/10.5802/crmath.297). Buradaki özel düzeltme ve hata ispatı yukarıda tam verilmiştir, bu kaynaklardan doğrudan alınmış bir özgünlük iddiası değildir.
