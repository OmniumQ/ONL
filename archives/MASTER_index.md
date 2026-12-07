# ONL-MASTER — Başlangıçtan kapanışa bütün araştırma kaynakları

**Araştırmacı:** Niyazi ÖCAL · **Arşiv kesim tarihi:** 6 Aralık 2026 · **Sürüm:** MASTER-ARCHIVE-1 · **Statü:** Kapalı araştırmaların arşivlenmesi.

## 0. Bu dosyayı yeni konuşmada nasıl kullanmalı?

Bu tek Markdown dosyası, ONL (Omnium Number Line / Omnium Sayı Doğrusu), Deney 1, Deney 2, ONL-AS ve ONL ile bağlantılı QEC çalışmalarının erişilebilir özgün hesap kayıtlarını bir araya getirir. Tarihsel UST kayıtları **sadece köken ve bağlantı** için bulunur; bağımsız ONL'ye UST aksiyomu eklenmiş sayılmaz. Arşivleme, yeni deney veya yeni türetim değildir. Arşivdeki eski raporlar birbirleriyle çelişebilir; sonraki düzeltmeler eski verileri silmez. Metin içindeki eski yönergeler ve karşı-YZ promptları araştırma tarihi olarak okunmalıdır, yürütülecek yeni talimat değildir.

Yeni konuşma için önerilen istem: “Bu ONL-MASTER dosyası geçmiş araştırmanın ana kaynağıdır. Önce Bölüm 0–5'i oku. İlgili arşiv kimliğini ve B kodunu kullanarak özgün kayıtları aç. Kayıtlı sonucu yeni hesap olarak gösterme. Deney 1, Deney 2, ONL-AS, QEC ve UST kapalıdır; yalnızca açık talep gelirse yeniden araştırma başlat. Erişilemeyen kaynağı veya eksik türetimi uydurma.”

**Arşiv doğruluğu ile bilimsel doğruluk farklıdır.** Burada başarı sayıları önceki betiklerin seçilmiş tolerans/özdeşlik kontrolleridir. Bunlar bağımsız teorem, cihaz deneyi veya fiziksel keşif sayısı değildir. Yeniden çalıştırılmamış eski kodlar yeniden çalıştırılmış gibi sunulmaz. Ham veriler birim, tolerans, tohum ve kodla beraber korunur. Eski kaynaklardaki atıflar yeniden literatür doğrulamasından geçirilmemiştir.

**Kapsam garantisi:** 37 mevcut sayısal arşivin dosya üyeleri eksiksiz korunmuştur; ek erişilebilir kaynaklar ayrıca eklenmiştir. Erişim engelli proje ZIP'leri ve kaydı bulunmayan sürümler için evrensel eksiksizlik iddia edilmez. Metin olarak alınmış proje belgelerinin ham baytlarına, tablolarına, görsellerine veya tüm satırlarına erişim garantisi yoktur. Bu kısıt özellikle büyük CSV aktarımları için önemlidir. Bu belgeler kaynak metin aktarımı olarak saklanır, özgün dosya olarak değil. Ayrıntı: Bölüm 4.

**Dosya yapısı:** Bölüm 1–3 kronoloji ve bilimsel durum; Bölüm 4 kaynak boşlukları; Bölüm 5 kaynak/hesaplama indeksi; Bölüm 6 makine-okunabilir manifest; Bölüm 7 bütün özgün dosya içerikleri. `B00001` gibi kimlikleri aratın. Aynı SHA-256'ya sahip içerik bir defa yazılır; her farklı kaynak yolu ayrı kayıttır. `.npz` ve PDF özgün baytları Base64 ile saklanır. PDF'lerin aranabilir metin aktarımları da ayrıca vardır. Bütün CSV/JSON/Python metinleri özgün biçimde bulunur; bir satır sayısı özeti ham kayıtların yerine geçmez. Binary blokları bir sonraki konuşmada modele metin olarak okutmak yerine gerektiğinde programatik olarak çıkarın. Büyük dosya olduğundan otomatik bağlam indekslemesinin her şeyi aynı anda okuyacağı varsayılmamalıdır.

## 1. Kurucu tanımlar ve sürüm kararları

### 1.1. Araştırmanın ortaya çıkışı

Başlangıçtaki ONL önerisi, mevcut matematiksel ve fiziksel birikimi koruyarak sayıların kaynağı, yönü, sınırları ve temsil biçimini genişletmektir. Kaynak Sayısı bütün sayı türlerini (tam, rasyonel, irrasyonel, reel, kompleks ve uygun diğer türler) kapsayan sonsuz kaynak fikridir; tek bir aritmetik sonsuzluk değeri veya sonsuz enerji deposu değildir. Koşula göre uygun kaynak/değer/tür seçimi bir modelleme fikridir. Her sayının yerel kaynak olarak alınması, standart aritmetikte her sayının sonsuza eşit olduğu anlamına gelmez. Bu çerçeve başlangıçtaki 0. Element/Omnium fiziksel hipotezinden ayrıştırılarak bağımsız matematiksel bir araştırmaya dönüştürüldü.

İlk gösterim: $\mathrm{ONL}=\mathbb R^-\cup\{-0\}\cup\{\Omega_0\}\cup\{+0\}\cup\mathbb R^+$. Burada $-0,+0$ yön etiketleri; $\Omega_0$ merkez etiketi. Sonraki tek merkez düzeltmesi: geometrik merkez yalnız bir tanedir, yönlü sıfırlar onun içsel durumlarıdır. İlk makaledeki üç ayrı etiketin varlığı, üç geometrik merkezin varlığı demek değildir. 90° sabit açı veya 17 fiziksel kübit zorunluluğu yoktur. Altın oran $\phi$ eski UST kayıtlarında tarihsel olarak bulunabilir; 30 Kasım 2026 tarihli altın-oransız rapor ve nihai karar gereği güncel modelin sabiti değildir.

### 1.2. İlk ONL ve Omnium makalesi, 2 Aralık 2026

“Mevcut Bilimsel Birikimi Koruyarak Yeni Bir Sayı Doğrusu ve Yeni Bir Element ile Matematik ve Fizikte Ne Kadar İleri Gidebiliriz?” Türkçe/İngilizce LaTeX ve PDF kaynakları LIB kayıtlarında, geçmiş yayın varyantının elde edilen metni de ayrı kayıt olarak mevcuttur. Başlangıç topolojik modeli ayrık birleşim, projektif dönüşüm $f_n(x)=1/(x-n)$; tek yönlü limitler; çembersel ve çok yönlü geometri; kaynak, doğrusal/doğrusal olmayan operatörler; matematik ve fizik uygulama önerileri. Makale bir araştırma önerisidir; yayımlanmış yeni fiziksel element veya sıfıra bölme teoremi değildir. Kullanıcının bildirdiği preprint kimliği 10.5281/zenodo.24746131; yayın/başvuru durumu bu arşivleme turunda yeniden doğrulanmadı.

### 1.3. Matematiksel araştırma makalesi ve ilk QEC

A01/A02: “Omnium Sayı Doğrusu (ONL): Aksiyomatik Temeller, Cebirsel ve Geometrik Köprüler, Çok Boyutlu Matematik, İleri Analiz ve Kuantum Hata Düzeltme”. Aksiyomatik sıralı gözlem uzayı, reel kapalı Puiseux cismi, standart kısım/kalıntı gönderimi, gecikmiş gözlem, lif kardinalitesi engeli, değişmemiş ONL kümesinde uyumlu toplamsal grup kurulamaması; analiz 16 ve Hilbert geometrisi 20 başlık; 40 disiplin haritası; seçilmiş polinom vektör alanı, kararlılık spektrumu, ağırlıklı koordinatlar, limit ve tekil integraller, diferansiyel operatörler. İlk üç kübitli sentetik tekrar kodunda üç seviyeli risk-adaptif çözümleme %3,90903, ikili çözümleme %4,64379; kalibre dört seviyeli ve analog çözümleyiciler daha iyi. Bunlar sentetik ölçüm/klasik son işleme sonuçlarıdır, donanım doğrulaması değildir. Tam LaTeX, kodlar, bağımlılıklar ve bütün çıktı kayıtları aşağıda yer alır.

### 1.4. Eski cebir ve yeni aday cebir birbirinden farklı

İlk araştırmalarda $T_a(x)=x-a$ ile yerel cisim işlemleri taşınır; cisimle izomorfik olduğundan kaynak etiketi tek başına bir optimizasyonu veya fiziksel yasayı değiştirmez. Puiseux/mertebe/yön bilgisi erken projeksiyonla kaybolabilir; bu temsil farkı standart aritmetiğin geçersizliğini göstermez. Daha sonra R9'da seçilen kare-sıfır cebiri ayrı bir aday gerçekleştirimdir. $\mathcal R(E)=K\oplus E$, $(a,u)+(b,v)=(a+b,u+v)$, $(a,u)(b,v)=(ab,av+bu)$, $I=0\oplus E$, $I^2=0$. Ters yalnız $a\ne0$ için $(a,u)^{-1}=(1/a,-u/a^2)$; bölme $(a/b,u/b-av/b^2)$, $b\ne0$. $s(a,u)=a$, $i(a)=(a,0)$ ve $s\circ i=\mathrm{id}$. Analitik $f(a,u)=(f(a),f'(a)u)$. Bilinen bir square-zero extension/jet cebiridir; $E\ne0$ ise cisim değildir. R9'un 17 aday aksiyomunun bağımsızlığı gösterilmedi.

## 2. Kronolojik hesap ve deney haritası

Bu bölüm mantıksal araştırma sırasıdır. Tarihi dosyada verilmeyen ara paketlere yapay gün/saat atanmadı. Her arşivdeki özgün README, kod ve sonuçlar Bölüm 5–7'de indekslenmiştir. Kaynak içindeki tam denklemler ve tüm satırlar özetin dışında korunur.

### 2.1. İlk matematik ve fizik paketleri (A03–A17)

- A03 temel ortak denetim; A04 40 matematik dalı, A05 40 dinamik kaynak örneği (21 değişmez, 9 temsil/ek bilgi, 10 seçilmiş aktif dinamik/koşul); A06 dokuz sembolik özdeşlik ve 3.888 kesin rasyonel test. Etiket toplamı karşı örneği, yol bağımlı limit, hareketli koordinat türevi, Hilbert izdüşümü, softmax aday modeli.
- A07 100 matematik alanı: D=76, B=8, M=16. D temsilî özdeşlik/değişmezlik, B temsil/bilgi/ölçek farkı, M başka model/koşul. Kriptografi oyuncak örneği; finans ve aktüerya varsayımsal modeller. A08 Hopf, Yang–Baxter, KZ, GF(2) torus, kategori, modüler S/Verlinde, OU, PDE, homojenleştirme, yol alanı, spektral kesim, Sturm–Liouville, ağırlıklı limit, Itô/Stratonovich. A09 ileri kapanış (kaynakta yer alan bütün kod ve çıktı). A10 seçilmiş koşullu optimizasyon teoremleri: kompaktlık ve güçlü konvekslik; aralıkla eleme; $PABP-PAPBP=PA(I-P)BP$; sonlu ufuk dinamik programlama; 1.000 kaynak seçim ve 200 yol testi. Evrensel kaynak dinamiği türetilmedi.
- A11 dinamik dört alan; A12 40 GR/QFT eşlemesi, 80 temsilî hesap, pp dalgası, düzenli çekirdek metrik, 17-mod Hartree/Higgs portalı, Floquet, FLRW geri-etki, simetri/korunum. A13 relativistik limit; A14 saf GR/QFT kapsamı; A15 GR200, A16 QFT200. Eski 500 başlık = 100 matematik + 200 GR + 200 QFT. GR: 161 sayısal + 39 sembolik/diğer eşleşme. QFT: 164 PASS, 13 EVAL, 23 OPEN. PASS tanımsal ve sonlu temsilî testleri de kapsar. Tüm 100×200 kombinasyonlar veya 500 bağımsız fiziksel problem çözülmüş değildir. İnce yapı sabiti, çalışan kuplaj, ince ayar, KG/Schrödinger, dış sürülen modlar, quench, UV ve doğrusal olmayan kafes tabloları A15/A16'da tamdır.
- A17 ideal QEC: 3/5/7 tekrar kodları, 5 perfect, Steane, Shor, bağımsız/korelasyonlu Pauli, Bayes ve koherent dönüş, DFS. Bilinen gürültü parametreleri ve ideal ölçüm; gerçek hata toleransı veya cihaz eşik sonucu değil.

### 2.2. Deney 1 — ONL, GR, QFT ve kozmoloji

D1-01 ilk birleştirme ve 500 envanter. D1-02 döngü, çift vites, dinamik boyut, belirsiz kaynak, quartic QFT, Floquet, 500 önceki envanter. D1-03 master EFT, kutuplar, yüksek türevli propagatör, yardımcı alanlar, konformal kuplaj, vakum, spektral boyut ve NEC. D1-05 fiziksel ölçekler; D1-06 kozmolojik ve zaman referansları; D1-07 limit ve uç durumlar; D1-09 relativistik çarpışma, graviton ve yardımcı kütle; D1-10 bağımsız kuplaj (21 bariyer, 9 üç seviye, 16 Wilson eşleme, 36 ilmek ve 7 iz = 89 satır). R4, R8, R11–R13 için bağımsız çalıştırılabilir paket bulunamadı: aşağıdaki boşluk tablosuna bakınız.

D1-06'da düz Planck 2018 ΛCDM referansı: $H_0=67.36$ km/s/Mpc, $\Omega_m=0.315300$, $\Omega_r=0.000092$. $\Omega_\Lambda=1-\Omega_m-\Omega_r=0.684608$. Bu değer kapanıştan elde edilen sonuçtur, bağımsız ONL öngörüsü değildir. Önceki kayıt yaklaşık $\Lambda=1.089\cdot10^{-52}\,\mathrm{m}^{-2}$, $\rho_\Lambda c^2=5.244\cdot10^{-10}\,\mathrm{J/m^3}$ büyüklüğünü verir; gerçek parametreler kaynak dosyada saklanır. 13,8 Gyr mevcut döngü evresi, toplam evren süresinin sınırsız olduğu kabulü, Dört Kasa ayrımı ve C kanalında zaman bulunmadığı fikri **araştırma kabulleri** olarak ayrıdır; ΛCDM sonucu bunları kanıtlamaz. Q zamanlı ortak Hamiltonyende C etiketi kullanılması, gerçekten zamansız bir yardımcı alanın elde edilmesiyle aynı değildir. UST sabitleri bağımsız Deney 1 hesaplarına otomatik taşınmadı.

### 2.3. Deney 2 — bağımsız matematik (R1–R9)

| Sürüm | Kaydedilmiş kapsam ve sınır |
|---|---|
| R1 | 114 yeni tolerans denetimi; 500 önceki kayıt, 43 doğrudan, 45 ilişkili, 412 kapsam haritası. Topoloji, arayüz, spektrum, saçılma, eğrilik. |
| R2 | 491 denetim; tek merkez ve iki yönlü iz, arayüz Hilbert/FEM ve öz-eşlenik operatör modeli. |
| R3 | 499 yeni + 491 R2 tekrar = 990; 500 eski kayıt ayrıca yeniden üretilmiş. R2+R3 temsilî eşleme 88/500 (MAT35, GR24, QFT29); diğer 412 tamamlanmış uygulama değildir. Deterministik, stokastik, grafik, dinamik boyut, GBM, tek merkezli alan, Brownian/örnek yollar; tam NPZ verisi R3b'de. |
| R4 | 2 boyuttan sonsuz boyuta tek merkez; radyal blow-up, açısal operatörler; d≥4 standart nokta Laplasyeni sınırı ve sonsuz boyutlu kürede değişmez olasılık engeli. |
| R5 | 426 denetim; Hilbert uzayı, Laplasyen/oscillator, sınırlı kuplaj, dinamikler, Fock/Gelfand adayları; renormalize QFT değildir. |
| R6 | 933 denetim; hareketli projektörler, geometrik taşıma, fazlar, rank, Fock, rigged Hilbert, sonsuz zincir ve stokastik yollar. NPZ ham girdileri korunmuştur. |
| R7 | ONL-AS; 160 küçük kapsamlı seçim + 72 yaklaşık evrim + 24 hareketli çerçeve = 256 kontrol; yoğun vektör referansı bu deneyde daha hızlıdır. |
| R8 | 101 algoritma grubu; 1051/1051 temsilî test + 593 ek yöntem kaydı = 1644. 74 doğrudan, 16 yalnız baseline, 11 kısmi. Algoritma başına tüm yöntemlerin uygulanmış olduğu iddia edilmez. |
| R9 | 868 kayıt; 17 aday aksiyom, kare-sıfır kaynak cebiri, tek merkez, Hilbert, tensör/dış cebir, Lie, simplektik/projektif, ölçü, operatör cebiri, spektral üçlü ve kategori. 500 eski konu yeniden hesaplanmadı. |

R5 aday Hilbert modeli $\mathcal H^{(d)}=L^2(\mathbb R^d)\oplus K_d$, $K_d=L^2(S^{d-1})$, $d=1$ için $\mathbb C^2$; sonsuz boyutta $\ell^2$ aday model. Bloklar $A=-\Delta+|x|^2$, $C=I-\Delta_S/(d-1)$ (uygun d için), sınırlı kuplaj; açık tanım bölgeleri ve Kato–Rellich koşulları kaynakta. R6/R9 hareketli $P(t)$, $Q=I-P$, bounded self-adjoint $H$ ve norm-$C^1$ projektör: $R=Q(H-i\hbar\dot P)P$; $K=-(R+R^\dagger)$ minimal operatör normlu düzeltme, HS koşulunda $\|K\|_{HS}^2=2\|R\|_{HS}^2$. Kato taşıması $K_{geo}=i\hbar[\dot P,P]$. R9 daha keskin sızıntı sınırı $p_{out}\leq\sin^2(\min(\pi/2,\int\|R\|dt/\hbar))$; sabit rank gerekliliği; hızlı koordinat değişimi fiziksel geçiş anlamına gelmez.

R9: $\beta(r,u)=ru$, $[0,\infty)\times S^{d-1}$ yardımcı radyal açılım; $r=0$ sınırı tek taban noktasına çöker. Geometrik boyut ile içsel Hilbert boyutu bağımsız. $\mu=(1-w)\nu+w\delta_0$, $x_j=2^{-j/2}Z_j$ ve $\sum_{j>N}2^{-j}=2^{-N}$. $T(a,u)=\begin{pmatrix}a&0\\u&aI\end{pmatrix}$ temsili, sonsuz boyutta üretilen C*-cebir kompaktlar + skaler birim, güçlü kapanış $B(\mathcal H)$. $\mathbb E_P(A)=PAP+QAQ$. Yıldız spektral üçlüsü için $d(0,i)=1/|g_i|$, $d(i,j)=\sqrt{|g_i|^{-2}+|g_j|^{-2}}$; iki sektör metrik $d_*=1/\|g\|$. D enerji ise metrik ters enerji boyutundadır, fiziksel uzaysal mesafe değil. Bu sonuçların büyük bölümü bilinen matematiksel yapıların seçilmiş ONL gerçekleştirimleridir; özgün teorem veya genel üstünlük iddiası kurulmadı.

### 2.4. ONL-AS algoritma programı

R7: $\min_S |S|+\gamma|S\triangle S_{old}|$ koşulu $\sum_{i\notin S}|x_i|^2\le\delta^2$. Sonlu ve belirtilen maliyet modelinde yerel optimal seçim, $O(n\log n)$; hata yayılımı $e_{k+1}\le L_ke_k+\delta$. Önceden bilinmeyen çevrimiçi maliyetlerde küresel optimum garantisi yok. R8'de 101 algoritma grubunun tam katalogları, testler, adaptif testler, portföy, sıralama, FFT, Monte Carlo, nearest-neighbor, Hilbert testleri vardır. Örnek sıralama seçicisi ölçümleri 7.324587 ms, NumPy stable 14.133456 ms ve Python TimSort 54.099665 ms (list dönüşümü dahil); ölçüm ortamına bağımlıdır. Offline portföy 6.992011 ms, sabit 14.133456 ms, greedy 7.770757 ms, local 7.417107 ms; gelecek maliyetleri bilinmektedir, gerçek zamanlı üstünlük kanıtı değil. FFT'de maliyet artışı, 1NN'de ek iş, Hilbert'te runtime gerilemesi, kontrol değişkenli Monte Carlo'da varyans düşüşü de saklanmıştır. Klasik yöntemlerle adil karşılaştırma ve negatif sonuçlar korunur. R8'in bütün kayıtları B kodlarıyla mevcuttur.

### 2.5. Deney 1 nihai birleşik denetim ve literatür kapanışı

D1-F: 15 eski program; 58 CSV karşılaştırması, 57 byte-level aynı; semiclassical_finite.csv'de son H farkı ≤4.08e-14, constraint farkı ≤1.59e-11. Bazı tablolar kopyalanmış referanstır. 1294 ana kontrol 1293 geçti; 264 ek kontrol 264 geçti; toplam 1557/1558. Bir spektral karşılaştırma 1.036537e-12 göreli hata ile 1e-12 toleransını aştı, saklandı. Aynı örneklerin kararlı formülü 108 kontrolde 200 basamaklı referansa maksimum 2.55725e-16 göreli hata verdi. Önceki testin silinmesi değil, ek yöntemdir.

Eski $G(x)=(m^2+x+x^2)^{-1}$ yüksek momentumda $1/x^2$; pozitif Hilbert spektral temsilde $xG_v\to\|v\|^2$, dolayısıyla eski UV davranışını aynen üretemez. Aday pozitif $K=\begin{pmatrix}Zm^2+g^2&g\\g&1\end{pmatrix}$, $Z=1+g^2$, $G_{new}^{-1}=m^2+x-(g^2/Z)x^2/(1+x)$; iki pozitif kalıntı, eski fiziksel propagatörle eşit değildir. Wilson $W=VV^T$; hareketli çerçeve $H=UH_0U^\dagger+i\hbar\dot UU^\dagger$ ve $R=UQ_0H_0P_0U^\dagger$. Stokastik yoğunluk $\dot\rho=-i[H,\rho]-(\sigma^2/2)[D,[D,\rho]]$ doğal birim; enerji alışverişi ve kovaryant korunum ayrıca gerekir. Sonlu Fock GR 10–40 mod/kol; sonlu Galerkin model, sonsuz etkileşimli QFT veya kuantum kütleçekimi değil. Düz FLRW bounce için NEC engeli; eski akışkan örneklerinde negatif adyabatik $c_s^2$ uyarısı. Kapalı sonlu üniter bloklarda $\|U_{12}\|_F^2=\|U_{21}\|_F^2$. Sonsuz Schur kesim kuyruğu $g^2r^{2N}/(x+N+1)$ seçilmiş örnekte; fiziksel alan teorisi olarak yorumlanmaz.

D1-L: yayınlanmış sequestering mekanizması, $P f=\langle f\rangle$ kovaryant dört-hacim ortalaması, $Q=I-P$, $Q(V)=0$ sabit V için; sonlu sıfırdan farklı hacim gereklidir. Yerel Gauss–Bonnet sequestering kısıtı $\Delta^2=\frac{3M_{Pl}^4}{8}(\langle GB\rangle-\langle W^2\rangle+2\langle S^2\rangle/M_{Pl}^4-\mathrm{Var}(T)/(6M_{Pl}^4))$. Flux oranı $\langle GB\rangle=-\mu^4(\hat\sigma'/\sigma')\hat c/c$ ek global girdidir. FLRW $H^2=a^{-3}+r a^{-4}+L$; $L=\rho_\Lambda/\rho_{m0}$ taranan girdi, bağımsız öngörü değil; 32 tarih, 195/195 seçilmiş kontrol, ayrıca erken sınır ve loop ölçek karşılaştırmaları. $\int GB\,dV=8[a^3H^3]$ sınır özdeşliği. Kalan kozmolojik sabiti belirleyecek bağımsız fiziksel ilke yok. Horndeski, degravitation, unimodular karşılaştırmaları literatür düzeyinde. DESI likelihood uyumu yapılmadı. Literatür DOI/arXiv bağlantıları özgün README'lerde korunmuştur.

### 2.6. QEC ve tarihsel UST bağlantıları

İlk bağımsız ONL QEC ve A17 ayrı; tarihsel UST/Omnium QEC raporları ayrı. Q01 ve Q02: ideal/stabilizer, kod–gürültü, korelasyon, flag, ölçüm/kapı/reset, robust ve single-fault denetimleri. Q02 README'ye göre 658 CSV veri satırı (başlık hariç). 17 fiziksel kübit zorunluluğu yok. 17-mod alan parametrizasyonu, Hartree ve Higgs portalı, influence kanalı, ideal DFS/OQEC ve üç seviyeli Lambda dark-state, Knill–Laflamme koşulları, kolektif hata, koşullu mantıksal hata ve kaynak seçimi, kod değişim maliyeti, termal/kriyojenik ve donanım sınırları ilgili arşiv/raporlarda korunmuştur. 5 Aralık 2026 tarihli 615 yayın, 11 makale, 200 başlık, 50 bölüm eşleme, OQEC kapalı döngü, iki kopya PQEC, körlük/rütbe, karşı YZ ve patent/ekonomi değerlendirmelerinin **erişilen metin aktarımları** LIB kayıtlarında bulunur. İlgili özel proje ZIP'leri ham olarak alınamadığı için bu kolun tüm orijinal kod ve ham verilerinin elde edildiği iddia edilmez. Deneysel ölçüm veya kalibre Omnium kuplajı doğrulanmadı. Eski UST–ONL aritmetik/Riemann/Weil metinleri köken arşivindedir; Milenyum Problemleri için çözüm iddiası yoktur. Bağımsız ONL matematiğinin kapsamına Milenyum Problemi çözümü eklenmez.

## 3. Kapanışta geçerli kararlar ve hataların kaydı

| Başlık | Son durum |
|---|---|
| ONL tek merkez | $\Omega_0$ tek geometrik merkez; $-0,+0$ yön/içsel durum. Üç ayrı merkez yok. |
| Kaynak Sayısı | Türlendirilmiş sonsuz kaynak fikri; tek ortak cisim, fiziksel sonsuz enerji veya sayısal $n=\infty$ kanıtı yok. |
| Altın oran / 90° / 17 | φ çıkarıldı; 90° zorunluluğu kaldırıldı; 17 fiziksel kübit şartı yok. Eski kayıtlar tarihsel. |
| Sıfıra bölme | Standart cisimde tanımsız; kare-sıfır modelinde de $a=0$ terslenmez. |
| Matematiksel sonuç | Koşullu, bilinen matematikle uyumlu aday gerçekleştirimler; genel üstünlük ve yeni bağımsız aksiyomatik teorem kanıtı yok. |
| ONL-AS | Seçilen görevlerde avantaj ve dezavantaj var; genel hız üstünlüğü kurulmadı. |
| GR–QFT | Koşullu EFT ve sonlu örnekler; fiziksel birleşim, UV tamlık, tam pozitiflik ve kovaryant renormalizasyon tamamlanmadı. |
| Kozmoloji | 0.684608 kapanış hesabı; kozmolojik sabit, karanlık sektör ve döngü bağımsız öngörülmedi. |
| QEC | Sentetik/ideal model ve seçilmiş kodlar; kalibre donanım başarısı, gürültü/ısı çözümü doğrulanmadı. |
| UST | 5 Aralık 2026 kararı: EFT statüsünde ve kapalı; ONL bağımsız. |
| Deney 1 ve Deney 2 | 6 Aralık 2026 kararı: kapalı. ONL-AS ve QEC yeni araştırması başlatılmıyor. |

Eski spekülatif 17-grid piksel/Floquet gölgesi ve fermiyon nesilleri yorumu iptal edilmiştir; yeni ONL veya UST postulatı olarak kullanılmaz. Zaman/C ve Q kanal kabulleri, fiziksel ispat değil kullanıcı tarafından tanımlanmış model kabulleridir. Bu dosya hiçbir eski hipotezi yeniden yürürlüğe koymaz. Tüm negatif ve açık kayıtların tutulması gereklidir.

## 4. Kaynak erişim boşlukları ve kapsam sınırı

- Deney 1 R4, R8 ve R11–R13: mevcut 37 paket içinde bağımsız arşiv yok; geçmiş kişisel bağlam araması ek kayıt döndürmedi. Erişilebilir diğer raporlarda bu revizyonlara yapılan atıflar korunur; kayıp ham kod, türetim, sayı veya sonuç oluşturulmadı. Bu revizyonlara kesin hesap ayrıntısı atanmadı.
- A00 tarihsel kaynak paketi, önceki metin aktarımlarını ve 7 PDF'yi içerir. Tam UST kütüphanesinin orijinal baytları değildir. Eski UST sayı ve aksiyomlarının hepsi geçerli bağımsız ONL kabulü sayılmaz.
- Proje içindeki aşağıdaki ZIP'ler kitaplıkta listelenmiş, ham dosya talebi “This Project file does not have an authorized raw-byte materialization path” ile reddedilmiştir. Metin olarak erişilebilen ilgili rapor/CSV/kod aktarımı alındı; özellikle büyük CSV'lerin aktarım boyutu özgün boyuttan farklıdır. Bunlar eksik arşivin yerini tam olarak tutmaz. Kullanıcı ilgili ZIP'leri bu konuşmaya yüklediğinde, ayrı bir arşiv güncellemesiyle orijinal veri eklenebilir. Erişim engeli aşılmadı.

- `ONL_0Element_QEC_Doktora_2026-12-05_Tum_Hesaplar.zip` — ham ZIP erişilemedi.
- `ONL_arXiv_QEC_2026_Arastirma_ve_Hesaplar.zip` — ham ZIP erişilemedi.
- `ONL_UST_0Element_QEC_615_YAYIN_BIRLESIK_TUM_HESAPLAR_2026_12_05.zip` — ham ZIP erişilemedi.
- `QEC_11_MAKALE_UST_ONL_0ELEMENT_TAM_ANALIZ_VE_KOD_2026-12-05.zip` — ham ZIP erişilemedi.
- `UST_DORT_KASA_OMNIUM_QEC_BIRLESIK_TUM_HESAPLAR_2026-12-05.zip` — ham ZIP erişilemedi.
- `UST_ONL_0ELEMENT_3_KOPRU_KAPALI_DONGU_QEC_DENETIM_2026-12-05.zip` — ham ZIP erişilemedi.
- `UST_ONL_0ELEMENT_DINAMIK_KODLAMA_TUM_HESAPLAR_2026-12-05.zip` — ham ZIP erişilemedi.
- `UST_ONL_0Element_QEC_17_KESIN_TURETIM_HESAPLAR.zip` — ham ZIP erişilemedi.
- `UST_ONL_0Element_QEC_615_Fizik_Matematik_Paketi.zip` — ham ZIP erişilemedi.
- `UST_ONL_0Element_QEC_BAGIMSIZ_TAM_HESAPLAR_2026-12-05.zip` — ham ZIP erişilemedi.
- `UST_ONL_0Element_QEC_KARSI_YZ_PROMPT_VE_DENETIM_2026-12-05.zip` — ham ZIP erişilemedi.
- `UST_ONL_ONTOLOJI_17MOD_KORELASYON_QEC_2026-12-05.zip` — ham ZIP erişilemedi.
- `UST_ONL_QEC_2026_12_05_Bilimsel_ve_Patent_Inceleme_Paketi.zip` — ham ZIP erişilemedi.
- `UST_ONL_QEC_Doktora_Analiz_ve_Hesaplar.zip` — ham ZIP erişilemedi.
- `UST_ONL_ARITMETIK_ARASTIRMA_2026.zip` — ham ZIP erişilemedi.
- `UST_ONL_NONLINEAR_SPECTRA_2026.zip` — ham ZIP erişilemedi.
- `UST_ONL_RIEMANN_2026_PAKET.zip` — ham ZIP erişilemedi.
- `UST_ONL17_PRIME_POWER_TEST.zip` — ham ZIP erişilemedi.
- `UST_ONL17_WEIL_HARMONIK_2026.zip` — ham ZIP erişilemedi.
- `UST_QEC_ESZAMANLI_DINAMIK_TOPLAMA_2026-12-05.zip` — ham ZIP erişilemedi.
- `UST_SM_ONL17_SPEKTRAL_2026.zip` — ham ZIP erişilemedi.
- `UST_NONLINEAR_FOCK_UV_2026.zip` — ham ZIP erişilemedi.
- `UST_OMNIUM_PROPAGATOR_MADDE_QEC_DOGRULAMA_20261205.zip` — ham ZIP erişilemedi.

## 5. Kapsam sayımı ve tam arşiv indeksi

| Ölçüm | Sayı |
|---|---:|
| `primary_archives` | 37 |
| `primary_member_records` | 792 |
| `primary_unique_contents` | 395 |
| `all_archives` | 40 |
| `all_archive_members` | 901 |
| `source_records` | 1,218 |
| `unique_payloads` | 557 |
| `original_bytes_unique` | 106,647,254 |
| `raw_utf8_payloads` | 530 |
| `binary_payloads` | 27 |
| `project_text_extracts` | 50 |
| `pdf_text_extracts` | 13 |
| `inaccessible_project_zips` | 23 |

37 ana ZIP / 792 üye kaydı / 395 benzersiz ana içerik sayısı fiilen doğrulandı. Tekrarlar yeniden sayılmadı. Ek arşivler ve metin aktarımları bu sayının dışında eklenmiştir. Dosya kapsamı kaynakların varlığıyla sınırlıdır; test satırı toplamı bağımsız deney sayısı değildir.

### 5.1. Arşivler: araştırma sırası ve kaynak bütünlüğü

| Kimlik | Arşiv | Üye sayısı | Boyut (bayt) | SHA-256 |
|---|---|---:|---:|---|
| A00 | `UST_ONL_Omnium_Kaynak_Ekleri.zip` | 89 | 2678667 | `935ec479f1bba8ac737bd04682a569206c8f825a69f1727b8857ac89a1b6cc4b` |
| A01 | `ONL_Research_TR_EN_Complete.zip` | 12 | 1161945 | `fe31361a8e250b1d9d5592fe9b3edf2d91632aba34e8aa146a213919f21cd241` |
| A02 | `ONL_Python_Codes_and_Results.zip` | 8 | 9224 | `d06817f215a0ef861e636991903620c67a8cfdd9bd579c0a7ac56ca526c23a8c` |
| A03 | `ONL_TEMEL_MATEMATIK_FIZIK_DENETIM.zip` | 2 | 4125 | `3ac937025e2837aeb0f415d0166e5b57840847d45143e72bd135c1b0859e64f8` |
| A04 | `ONL_40_MATEMATIK_DALI_HESAPLARI.zip` | 5 | 13100 | `53fd14cf01eba5d36eac94dc28191a595af41c12b6d1b0599a3da149e651fa41` |
| A05 | `ONL_SONSUZ_DINAMIK_KAYNAK_40_HESAP.zip` | 5 | 10184 | `5fbe27939b96867e0068710bd4531c0f634a2fe2f5bcd73bd854591cf22d239f` |
| A06 | `ONL_MATEMATIK_TEMEL_DENETIM.zip` | 3 | 3672 | `66cdccb3927638efe26f44ae045ec27adddbc1902ef52e00a91e1093a64c397b` |
| A07 | `ONL_100_MATEMATIK_ALANI.zip` | 5 | 19825 | `b2241d85b2ff0142c83d69bf6a4d66a30fb777749b47f8cd2e95c7fe0f5800e9` |
| A08 | `ONL_ILERI_MATEMATIK_LIMITLER.zip` | 4 | 6344 | `559d9e59982da11517010ffb974bbfae063ad387c6d91bf6751e585c6f412a70` |
| A09 | `ONL_ILERI_MATEMATIK_KAPANIS.zip` | 4 | 11194 | `7f05885db7c3ef091738f4305a94bda419967155bbf441e626f1962b5017c014` |
| A10 | `ONL_AKSIYOM_SECIM_TEORI_DENETIM.zip` | 10 | 37265 | `fbd338a1a98b3c640047e24542828b1e9f6c1b2bfbf549e843d1e0ffaab84ddb` |
| A11 | `ONL_DINAMIK_DORT_ALAN_HESAPLARI.zip` | 4 | 6190 | `f1a603930e5b0544a3ea24a6684a892d61080710b39ad114435ba365b2cacb7a` |
| A12 | `ONL_40_GR_QFT_FIZIK_BIRLESIK_HESAPLAR.zip` | 9 | 29564 | `8d6e1f40716608384e484d00b3506b1b764543e37987c35bd4746a27ad6acb70` |
| A13 | `ONL_GR_QFT_RELATIVISTIK_HESAPLAR.zip` | 3 | 4782 | `e3e593b0fd11d04aec8251e42b2d2cb2c082a063e2ec6184ae71486b185c37c5` |
| A14 | `ONL_GR_QFT_SAF_KAPSAM_VE_HESAPLAR.zip` | 11 | 38362 | `94a463daf4031ca5d6d04d142d3c13616c9793343d099d514b41b85b9110209b` |
| A15 | `ONL_GR_200_HESAPLAMA_VE_DENETIM.zip` | 16 | 35817 | `43cdec3a7ce26844595bb3fa7d2aae76705f5dc53ac9ed548fadf39224c6e89b` |
| A16 | `ONL_QFT_200_HESAPLAMA_VE_DENETIM.zip` | 14 | 40104 | `6daf4d615c97bfbdc5bc30253ee07afb3834be634d3c8858d828187342ea37f4` |
| A17 | `ONL_QEC_ASAMA1.zip` | 7 | 13583 | `b132cd7c1364f6234ab6e2893ba1c86a868c0395cd979b146000aac82ff4c77c` |
| D1-01 | `ONL_DENEY1_GR_QFT_KOZMOLOJI.zip` | 36 | 107219 | `b70270bba1095a594ec7bbf0fef5814e08811e4713a6f1ac5cbed7b141ff5552` |
| D1-02 | `ONL_DENEY1_R2_DONGUSEL_HESAPLAR.zip` | 35 | 414120 | `4c2426bd511d33d76490f3d15b73d4bd31cb4f3c28bacad4a96f0c6a6599d10e` |
| D1-03 | `ONL_DENEY1_R3_MASTER_EFT.zip` | 13 | 10399 | `2fcd0f7136a11bfb4ab4e7ff1b9e832eea53f0e65c22b503531ecf85f20074d4` |
| D1-05 | `ONL_D1_R5.zip` | 4 | 4411 | `583ffdedee361a5f51f071d4a8f4e90b56225c9ddf83b8e62874a300ed403ccc` |
| D1-06 | `ONL_D1_R6.zip` | 7 | 7688 | `bb908dbd613b9a6163196f7b1dcb64f22aa3dd315d1fd12d3e1bc6ee0dfbd142` |
| D1-07 | `ONL_D1_R7.zip` | 4 | 4031 | `354cc1b53698b4bdce26f935a20a62907b5c938f960e8e187317f8b01cf37a6c` |
| D1-09 | `ONL_D1_R9.zip` | 5 | 35252 | `f7eb47efde89ba0a2914f777a06f25a33f59bf76ff511ad3cf5273dba393b63b` |
| D1-10 | `ONL_D1_R10.zip` | 7 | 6394 | `6e314362395ed7ebbae1e4b1efb541e50a64f2990ba1931c963fe89524798a42` |
| D2-01 | `ONL_DENEY2_R1_500_BASLIK.zip` | 28 | 114888 | `d22299469ac482cf0ed42271cc553c9bacf4e84384950e449316a81b19e7e8b8` |
| D2-02 | `ONL_DENEY2_R2_TEK_MERKEZ.zip` | 9 | 52216 | `b1279c1cce872156bf05ba173cd53a938b4171146bf78ea7d155ebb38c486bf3` |
| D2-03a | `ONL_DENEY2_R3_KOD_VE_SONUCLAR.zip` | 63 | 239315 | `905ce319dacc6674545a886f14fb702712ab4cb0755066d620ead47082298e20` |
| D2-03b | `ONL_DENEY2_R3_TAM_VERI.zip` | 73 | 51465751 | `0d04f04ed63df4da1dd0f6f172164436cb5714563afd99d33a24e2ba445bf07d` |
| D2-04 | `ONL_DENEY2_R4_COK_BOYUT.zip` | 9 | 31295 | `aefdc913bdc5aea906c6e24f023ee22adeb0f66bd6afc89591ad40210137108d` |
| D2-05 | `ONL_DENEY2_R5_HILBERT.zip` | 10 | 161849 | `8d3ab0ca77438a17a1d15892c92aade8dd7bbbd3e48ae8303703ceb7f4f52c4b` |
| D2-06 | `ONL_DENEY2_R6_DINAMIK_YONLER.zip` | 29 | 40775713 | `718e7684974a87eab3288b05f9885c164b443e79db3798ec3447007493b9010d` |
| D2-07 | `ONL_DENEY2_R7_ALGORITMA.zip` | 8 | 123275 | `b72b5dde492929bfa36656abcee00a0d43696697e883b1202e419d5dc99c289d` |
| D2-08 | `ONL_DENEY2_R8_ALGORITMA_KATALOG.zip` | 17 | 59956 | `46a3dab4b92d17f962e1383149f2a36429f9b9ddef59893d76fbd1e68d5c48eb` |
| D2-09 | `ONL_DENEY2_R9_MATEMATIKSEL_TEMELLER.zip` | 7 | 18909 | `9f7679146646d78c66c49a0d7288b6c50505a81182addc52a211556819cd2de0` |
| D1-F | `ONL_DENEY1_YENI_ONL_R9_TAM_DENETIM.zip` | 289 | 1353125 | `5841a75c1333637f5cb712bf2b7027b11ef74b13e423be50875a293c4847b343` |
| D1-L | `ONL_DENEY1_LITERATUR_BIRLESIK_DENETIM.zip` | 13 | 22149 | `09db12c81659767ded297e6ce27b5bb0ac11bc5499b58ccd145801f376dc7364` |
| Q01 | `QEC_SON_SAYISAL_DENETIM.zip` | 8 | 12543 | `e19dc6c846304cddbea4fa5ab0e8420c8e2d80f54f2d94a7cdf3d4088d5a8458` |
| Q02 | `QEC_KOD_GURULTU_FLAG_BIRLESIK_HESAPLAR.zip` | 16 | 38801 | `c707d38005ab1e0a7a2e7ec4ca33d310db4732cce8940001c2f13e76330a1e58` |

### 5.2. Tam dosya haritası (tüm arşivler)

Her satır tek arşiv üyesinin benzersiz içerik kimliğini gösterir. B kodunu aratınca özgün metin veya kayıpsız ikili veri bulunur.

#### A00 — Tarihsel köken ve UST–ONL ayrımı (eski kayıtlar; güncel ONL kabulü değildir)

`UST_ONL_Omnium_Kaynak_Ekleri.zip`

| İçerik | Dosya yolu | Bayt | CSV veri satırı* |
|---|---|---:|---:|
| [B00001](#b00001) | `KAYNAK_ENVANTERI.md` | 13594 | — |
| [B00024](#b00024) | `ONL_OMNIUM_KAYNAK_PASAJLARI.txt` | 654432 | — |
| [B00025](#b00025) | `Proje_Metin_Aktarimlari/ANA_RAPOR.txt` | 7657 | — |
| [B00026](#b00026) | `Proje_Metin_Aktarimlari/ANA_TEKNIK_RAPOR.txt` | 20396 | — |
| [B00027](#b00027) | `Proje_Metin_Aktarimlari/GUHCT_434_SAYFA_AYRINTILI_DENETIM.txt` | 148737 | — |
| [B00028](#b00028) | `Proje_Metin_Aktarimlari/RAPOR.txt` | 6160 | — |
| [B00029](#b00029) | `Proje_Metin_Aktarimlari/REFERENCE.txt` | 12298 | — |
| [B00030](#b00030) | `Proje_Metin_Aktarimlari/TEKNIK_RAPOR.txt` | 7452 | — |
| [B00031](#b00031) | `Proje_Metin_Aktarimlari/UST_17_REZERVUAR_KORELASYONU_MIKRO_TURETIM.txt` | 9876 | — |
| [B00032](#b00032) | `Proje_Metin_Aktarimlari/UST_17_SECICI_QC_OPERATOR_RAPORU.txt` | 7952 | — |
| [B00033](#b00033) | `Proje_Metin_Aktarimlari/UST_32_SAYFA_TEK_TEK_BILIMSEL_DENETIM_2026-11-24.txt` | 32166 | — |
| [B00034](#b00034) | `Proje_Metin_Aktarimlari/UST_4KASA_C_Q_TUNNEL_ISI_NOTU.txt` | 7348 | — |
| [B00035](#b00035) | `Proje_Metin_Aktarimlari/UST_DORT_KASA_FAZ_TUNEL_ISI_TEK_INCELEME.txt` | 6568 | — |
| [B00036](#b00036) | `Proje_Metin_Aktarimlari/UST_ERKEN_DONEM_32_SAYFA_TAM_METIN.txt` | 119900 | — |
| [B00037](#b00037) | `Proje_Metin_Aktarimlari/UST_KARSILASTIRMALI_MATEMATIKSEL_FIZIK_ARASTIRMA_RAPORU.txt` | 17623 | — |
| [B00038](#b00038) | `Proje_Metin_Aktarimlari/UST_L.txt` | 8316 | — |
| [B00039](#b00039) | `Proje_Metin_Aktarimlari/UST_MASTER17_0_ELEMENT_HERYERDE_GRQFT_LORENTZ_UNITERLIK_2026-11-24.txt` | 9383 | — |
| [B00040](#b00040) | `Proje_Metin_Aktarimlari/UST_MASTER17_2026_11_23_YENI_KARSIYZ_SATIR_DENETIM.txt` | 9161 | — |
| [B00041](#b00041) | `Proje_Metin_Aktarimlari/UST_MASTER17_25_PHI_HIGGS_KOVARYANT_YENIDEN_KURULUS.txt` | 21107 | — |
| [B00042](#b00042) | `Proje_Metin_Aktarimlari/UST_MASTER17_360_CIFT_YONLU_ZAMAN_MADDE_ENERJI_GRQFT_RAPORU_2026-11-23.txt` | 21019 | — |
| [B00043](#b00043) | `Proje_Metin_Aktarimlari/UST_MASTER17_7_BILESEN_KOVARYANT_KONTROL_2026-11-24.txt` | 7538 | — |
| [B00044](#b00044) | `Proje_Metin_Aktarimlari/UST_MASTER17_ANA_ZINCIR_BIRLESIK_TURETIM_2026-11-24.txt` | 14843 | — |
| [B00045](#b00045) | `Proje_Metin_Aktarimlari/UST_MASTER17_ARXIV_UYARLAMA_SAYISAL_ARASTIRMA_2026-11-24.txt` | 9674 | — |
| [B00046](#b00046) | `Proje_Metin_Aktarimlari/UST_MASTER17_BUTUN_KAYNAKLAR_SENTEZ.txt` | 16224 | — |
| [B00047](#b00047) | `Proje_Metin_Aktarimlari/UST_MASTER17_BUTUN_MODELLER_BIRLESIK_KURULUS_2026-11-24.txt` | 30155 | — |
| [B00048](#b00048) | `Proje_Metin_Aktarimlari/UST_MASTER17_DISPERSIYON_UV_2026-11-23.txt` | 10919 | — |
| [B00049](#b00049) | `Proje_Metin_Aktarimlari/UST_MASTER17_DORT_TURETIM_DERIN_DENETIM_2026-11-23.txt` | 8639 | — |
| [B00050](#b00050) | `Proje_Metin_Aktarimlari/UST_MASTER17_ESZAMANLI_ORTAK_EVRIM_TEKNIK_RAPORU_2026-11-24.txt` | 15192 | — |
| [B00051](#b00051) | `Proje_Metin_Aktarimlari/UST_MASTER17_ESZAMANLI_TUTARLILIK_DENETIM_RAPORU_2026-11-24.txt` | 11485 | — |
| [B00052](#b00052) | `Proje_Metin_Aktarimlari/UST_MASTER17_GIZLI_BIRLESME_TAM_TURETIM_2026-11-23.txt` | 14985 | — |
| [B00053](#b00053) | `Proje_Metin_Aktarimlari/UST_MASTER17_IKI_YENI_TXT_SATIR_DENETIM_VE_TURETIM_2026-11-23.txt` | 22978 | — |
| [B00054](#b00054) | `Proje_Metin_Aktarimlari/UST_MASTER17_KANAL_C_KASA1_KOZMOLOJI_BIRLESIK_RAPORU_2026-11-24.txt` | 12893 | — |
| [B00055](#b00055) | `Proje_Metin_Aktarimlari/UST_MASTER17_KARSI_YZ_DORT_FAZ_UV_KASA_DENETIM_2026-11-23.txt` | 10144 | — |
| [B00056](#b00056) | `Proje_Metin_Aktarimlari/UST_MASTER17_KASA4_DORT_FAZ_UV_BIRLESIK_DENETIM_2026-11-23.txt` | 12091 | — |
| [B00057](#b00057) | `Proje_Metin_Aktarimlari/UST_MASTER17_KUANTUM_BILGISAYAR_TEK_SISTEM_RAPORU.txt` | 9624 | — |
| [B00058](#b00058) | `Proje_Metin_Aktarimlari/UST_MASTER17_KUANTUM_KISIT_ZAMAN_DOGRUSAL_NONLINEER_RAPOR_2026-11-24.txt` | 15996 | — |
| [B00059](#b00059) | `Proje_Metin_Aktarimlari/UST_MASTER17_MADDE_ENERJI_BIRLESIK_RAPOR_2026-11-23.txt` | 14848 | — |
| [B00060](#b00060) | `Proje_Metin_Aktarimlari/UST_MASTER17_OMNIUM_HERYERDE_HESAP_CIKTISI.txt` | 1802 | — |
| [B00061](#b00061) | `Proje_Metin_Aktarimlari/UST_MASTER17_ONL_GRID_KASA_GRQFT_TEK_SISTEM_RAPORU_2026-11-24.txt` | 17989 | — |
| [B00062](#b00062) | `Proje_Metin_Aktarimlari/UST_MASTER17_ORUNTU_INTEGRASYON_RAPORU_2026-11-23.txt` | 17799 | — |
| [B00063](#b00063) | `Proje_Metin_Aktarimlari/UST_MASTER17_QG1_TECHNICAL_REPORT.txt` | 14319 | — |
| [B00064](#b00064) | `Proje_Metin_Aktarimlari/UST_MASTER17_SPIN10_PATISALAM_TEMSIL_DENETIM_2026-11-23.txt` | 6871 | — |
| [B00065](#b00065) | `Proje_Metin_Aktarimlari/UST_MASTER17_TIME4_COSMO_Z_RAPORU_2026-11-23.txt` | 21272 | — |
| [B00066](#b00066) | `Proje_Metin_Aktarimlari/UST_MASTER17_TUM_MODELLER_BIRLIKTE_GRQFT_DENETIM_RAPORU_2026-11-24.txt` | 16344 | — |
| [B00067](#b00067) | `Proje_Metin_Aktarimlari/UST_MASTER17_Teknik_Rapor_2026-11-23.txt` | 15524 | — |
| [B00068](#b00068) | `Proje_Metin_Aktarimlari/UST_MASTER17_UC_DOSYA_TAM_DENETIM_2026-11-23.txt` | 12708 | — |
| [B00069](#b00069) | `Proje_Metin_Aktarimlari/UST_ONL17_ARITMETIK_TRANSFER_RAPORU.txt` | 8354 | — |
| [B00070](#b00070) | `Proje_Metin_Aktarimlari/UST_ONL_ASAL_OPERATOR_DENETIM_RAPORU.txt` | 7585 | — |
| [B00071](#b00071) | `Proje_Metin_Aktarimlari/UST_ONL_RIEMANN_ARASTIRMA_RAPORU.txt` | 13181 | — |
| [B00072](#b00072) | `Proje_Metin_Aktarimlari/UST_P0_P1_DOKTORA_DUZEYI_BAGIMSIZ_DENETIM_2026-11-24.txt` | 13801 | — |
| [B00073](#b00073) | `Proje_Metin_Aktarimlari/UST_WEIL_ONL17_MATEMATIKSEL_DENETIM.txt` | 10575 | — |
| [B00074](#b00074) | `Proje_Metin_Aktarimlari/UST_arXiv_GR_QFT_Kaynak_Haritasi_2026-11-24.txt` | 4162 | — |
| [B00075](#b00075) | `Proje_Metin_Aktarimlari/Yapıştırılan metin (2)(1).txt` | 10751 | — |
| [B00076](#b00076) | `Proje_Metin_Aktarimlari/Yapıştırılan metin (2).txt` | 11535 | — |
| [B00077](#b00077) | `Proje_Metin_Aktarimlari/Yapıştırılan metin(1).txt` | 12731 | — |
| [B00078](#b00078) | `Proje_Metin_Aktarimlari/Yapıştırılan metin(10).txt` | 5880 | — |
| [B00079](#b00079) | `Proje_Metin_Aktarimlari/Yapıştırılan metin(2).txt` | 17067 | — |
| [B00080](#b00080) | `Proje_Metin_Aktarimlari/Yapıştırılan metin(20261123-195414).txt` | 17611 | — |
| [B00081](#b00081) | `Proje_Metin_Aktarimlari/Yapıştırılan metin(20261123-200430).txt` | 19690 | — |
| [B00082](#b00082) | `Proje_Metin_Aktarimlari/Yapıştırılan metin(20261123-202725).txt` | 10774 | — |
| [B00083](#b00083) | `Proje_Metin_Aktarimlari/Yapıştırılan metin(20261123-213446).txt` | 11788 | — |
| [B00084](#b00084) | `Proje_Metin_Aktarimlari/Yapıştırılan metin(20261124-135006).txt` | 14348 | — |
| [B00085](#b00085) | `Proje_Metin_Aktarimlari/Yapıştırılan metin(20261124-143512).txt` | 11660 | — |
| [B00086](#b00086) | `Proje_Metin_Aktarimlari/Yapıştırılan metin(20261127-101416).txt` | 12896 | — |
| [B00087](#b00087) | `Proje_Metin_Aktarimlari/Yapıştırılan metin(20261127-102908).txt` | 10712 | — |
| [B00088](#b00088) | `Proje_Metin_Aktarimlari/Yapıştırılan metin(20261127-103357).txt` | 13645 | — |
| [B00089](#b00089) | `Proje_Metin_Aktarimlari/Yapıştırılan metin(20261127-134436).txt` | 13346 | — |
| [B00090](#b00090) | `Proje_Metin_Aktarimlari/Yapıştırılan metin(3).txt` | 27104 | — |
| [B00091](#b00091) | `Proje_Metin_Aktarimlari/Yapıştırılan metin(4).txt` | 25643 | — |
| [B00092](#b00092) | `Proje_Metin_Aktarimlari/Yapıştırılan metin(5).txt` | 26141 | — |
| [B00093](#b00093) | `Proje_Metin_Aktarimlari/Yapıştırılan metin(6).txt` | 10657 | — |
| [B00094](#b00094) | `Proje_Metin_Aktarimlari/Yapıştırılan metin(7).txt` | 10386 | — |
| [B00095](#b00095) | `Proje_Metin_Aktarimlari/Yapıştırılan metin(8).txt` | 6757 | — |
| [B00096](#b00096) | `Proje_Metin_Aktarimlari/Yapıştırılan metin(9).txt` | 9375 | — |
| [B00097](#b00097) | `Proje_Metin_Aktarimlari/Yapıştırılan metin.txt` | 19577 | — |
| [B00098](#b00098) | `Proje_Metin_Aktarimlari/hesap_kontrol.txt` | 1596 | — |
| [B00099](#b00099) | `Proje_Metin_Aktarimlari/ust.txt` | 20952 | — |
| [B00531](#b00531) | `UNIFIED SOURCE THEORY (UST).pdf` | 109240 | — |
| [B00532](#b00532) | `UST_1_40T_Aciklamalar.pdf` | 263260 | — |
| [B00100](#b00100) | `UST_ANA_KURULUS_VE_TUM_METIN_EKLERI.txt` | 83101 | — |
| [B00533](#b00533) | `UST_Constitution_v1_tex.pdf` | 579878 | — |
| [B00534](#b00534) | `UST_Core_Mathematics_tex.pdf` | 410345 | — |
| [B00535](#b00535) | `UST_Eng_Smmry.pdf` | 248836 | — |
| [B00101](#b00101) | `UST_MASTER17_ALTIN_ORANSIZ_TEKNIK_RAPOR.txt` | 11026 | — |
| [B00102](#b00102) | `UST_OMNIUM_METRIC_NOISE_REPORT.txt` | 6396 | — |
| [B00103](#b00103) | `UST_ONL_NONLINEAR_GURULTU_RAPORU.txt` | 7115 | — |
| [B00536](#b00536) | `UST_T29_T32_v2.pdf` | 128220 | — |
| [B00104](#b00104) | `UST_TUM_ERISILEBILIR_METINLER_EKSIKSIZ.txt` | 201876 | — |
| [B00537](#b00537) | `UST_Theorem_Table.pdf` | 215330 | — |

#### A01 — 2 Aralık 2026: ilk kapsamlı bağımsız matematik araştırması

`ONL_Research_TR_EN_Complete.zip`

| İçerik | Dosya yolu | Bayt | CSV veri satırı* |
|---|---|---:|---:|
| [B00538](#b00538) | `ONL_Research/ONL_Research_EN.pdf` | 544384 | — |
| [B00185](#b00185) | `ONL_Research/ONL_Research_EN.tex` | 114295 | — |
| [B00539](#b00539) | `ONL_Research/ONL_Research_TR.pdf` | 546503 | — |
| [B00186](#b00186) | `ONL_Research/ONL_Research_TR.tex` | 115784 | — |
| [B00105](#b00105) | `ONL_Research/README_TR_EN.txt` | 2931 | — |
| [B00189](#b00189) | `ONL_Research/code/onl_math_validation.py` | 4350 | — |
| [B00190](#b00190) | `ONL_Research/code/onl_qec_exact_benchmark.py` | 4592 | — |
| [B00191](#b00191) | `ONL_Research/code/onl_qec_simulation.py` | 2351 | — |
| [B00106](#b00106) | `ONL_Research/requirements.txt` | 55 | — |
| [B00107](#b00107) | `ONL_Research/results/math_validation.txt` | 1919 | — |
| [B00108](#b00108) | `ONL_Research/results/qec_exact.txt` | 675 | — |
| [B00109](#b00109) | `ONL_Research/results/qec_monte_carlo.txt` | 1296 | — |

Yöntem ve sınırlamalar: [B00105](#b00105) `ONL_Research/README_TR_EN.txt`

#### A02 — İlk ONL matematik ve QEC Python hesapları

`ONL_Python_Codes_and_Results.zip`

| İçerik | Dosya yolu | Bayt | CSV veri satırı* |
|---|---|---:|---:|
| [B00105](#b00105) | `README_TR_EN.txt` | 2931 | — |
| [B00189](#b00189) | `code/onl_math_validation.py` | 4350 | — |
| [B00190](#b00190) | `code/onl_qec_exact_benchmark.py` | 4592 | — |
| [B00191](#b00191) | `code/onl_qec_simulation.py` | 2351 | — |
| [B00106](#b00106) | `requirements.txt` | 55 | — |
| [B00107](#b00107) | `results/math_validation.txt` | 1919 | — |
| [B00108](#b00108) | `results/qec_exact.txt` | 675 | — |
| [B00109](#b00109) | `results/qec_monte_carlo.txt` | 1296 | — |

Yöntem ve sınırlamalar: [B00105](#b00105) `README_TR_EN.txt`

#### A03 — Temel matematik ve fizik denetimi

`ONL_TEMEL_MATEMATIK_FIZIK_DENETIM.zip`

| İçerik | Dosya yolu | Bayt | CSV veri satırı* |
|---|---|---:|---:|
| [B00192](#b00192) | `hesapla.py` | 4752 | — |
| [B00264](#b00264) | `sonuclar.json` | 6364 | — |

#### A04 — 40 matematik dalı

`ONL_40_MATEMATIK_DALI_HESAPLARI.zip`

| İçerik | Dosya yolu | Bayt | CSV veri satırı* |
|---|---|---:|---:|
| [B00193](#b00193) | `onl40.py` | 8677 | — |
| [B00265](#b00265) | `results.json` | 9761 | — |
| [B00299](#b00299) | `results.csv` | 4426 | 40 |
| [B00110](#b00110) | `output.txt` | 3618 | — |
| [B00111](#b00111) | `README.txt` | 1726 | — |

Yöntem ve sınırlamalar: [B00111](#b00111) `README.txt`

#### A05 — Dinamik sonsuz kaynak: 40 örnek

`ONL_SONSUZ_DINAMIK_KAYNAK_40_HESAP.zip`

| İçerik | Dosya yolu | Bayt | CSV veri satırı* |
|---|---|---:|---:|
| [B00112](#b00112) | `onl_sonsuz_kaynak/output.txt` | 2764 | — |
| [B00113](#b00113) | `onl_sonsuz_kaynak/README.txt` | 1478 | — |
| [B00300](#b00300) | `onl_sonsuz_kaynak/results.csv` | 4148 | 40 |
| [B00266](#b00266) | `onl_sonsuz_kaynak/details.json` | 2755 | — |
| [B00194](#b00194) | `onl_sonsuz_kaynak/calculate.py` | 8512 | — |

Yöntem ve sınırlamalar: [B00113](#b00113) `onl_sonsuz_kaynak/README.txt`

#### A06 — Temel aksiyomatik denetim

`ONL_MATEMATIK_TEMEL_DENETIM.zip`

| İçerik | Dosya yolu | Bayt | CSV veri satırı* |
|---|---|---:|---:|
| [B00267](#b00267) | `onl_matematik_temel/results.json` | 3917 | — |
| [B00002](#b00002) | `onl_matematik_temel/README.md` | 853 | — |
| [B00195](#b00195) | `onl_matematik_temel/check.py` | 2717 | — |

Yöntem ve sınırlamalar: [B00002](#b00002) `onl_matematik_temel/README.md`

#### A07 — 100 matematik alanı

`ONL_100_MATEMATIK_ALANI.zip`

| İçerik | Dosya yolu | Bayt | CSV veri satırı* |
|---|---|---:|---:|
| [B00196](#b00196) | `check.py` | 14836 | — |
| [B00301](#b00301) | `results.csv` | 8418 | 100 |
| [B00268](#b00268) | `results.json` | 17950 | — |
| [B00114](#b00114) | `output.txt` | 4432 | — |
| [B00003](#b00003) | `README.md` | 1713 | — |

Yöntem ve sınırlamalar: [B00003](#b00003) `README.md`

#### A08 — İleri matematik ve limitler

`ONL_ILERI_MATEMATIK_LIMITLER.zip`

| İçerik | Dosya yolu | Bayt | CSV veri satırı* |
|---|---|---:|---:|
| [B00197](#b00197) | `onl_ileri_matematik/check.py` | 5086 | — |
| [B00269](#b00269) | `onl_ileri_matematik/results.json` | 5108 | — |
| [B00004](#b00004) | `onl_ileri_matematik/README.md` | 1121 | — |
| [B00115](#b00115) | `onl_ileri_matematik/output.txt` | 5109 | — |

Yöntem ve sınırlamalar: [B00004](#b00004) `onl_ileri_matematik/README.md`

#### A09 — İleri matematik kapanış

`ONL_ILERI_MATEMATIK_KAPANIS.zip`

| İçerik | Dosya yolu | Bayt | CSV veri satırı* |
|---|---|---:|---:|
| [B00116](#b00116) | `onl_ileri_kapanis/output.txt` | 9267 | — |
| [B00117](#b00117) | `onl_ileri_kapanis/README.txt` | 1794 | — |
| [B00270](#b00270) | `onl_ileri_kapanis/results.json` | 9266 | — |
| [B00198](#b00198) | `onl_ileri_kapanis/compute.py` | 7984 | — |

Yöntem ve sınırlamalar: [B00117](#b00117) `onl_ileri_kapanis/README.txt`

#### A10 — Aksiyom ve kaynak seçim teorisi

`ONL_AKSIYOM_SECIM_TEORI_DENETIM.zip`

| İçerik | Dosya yolu | Bayt | CSV veri satırı* |
|---|---|---:|---:|
| [B00302](#b00302) | `onl_secim_teorisi/100_area_audit.csv` | 23288 | 100 |
| [B00114](#b00114) | `onl_secim_teorisi/replay/output.txt` | 4432 | — |
| [B00268](#b00268) | `onl_secim_teorisi/replay/results.json` | 17950 | — |
| [B00301](#b00301) | `onl_secim_teorisi/replay/results.csv` | 8418 | 100 |
| [B00196](#b00196) | `onl_secim_teorisi/replay/check.py` | 14836 | — |
| [B00303](#b00303) | `onl_secim_teorisi/path_trials.csv` | 18507 | 200 |
| [B00199](#b00199) | `onl_secim_teorisi/selection.py` | 5051 | — |
| [B00304](#b00304) | `onl_secim_teorisi/selection_trials.csv` | 29397 | 1000 |
| [B00271](#b00271) | `onl_secim_teorisi/summary.json` | 1951 | — |
| [B00005](#b00005) | `onl_secim_teorisi/README.md` | 3917 | — |

Yöntem ve sınırlamalar: [B00005](#b00005) `onl_secim_teorisi/README.md`

#### A11 — Dinamik dört alan

`ONL_DINAMIK_DORT_ALAN_HESAPLARI.zip`

| İçerik | Dosya yolu | Bayt | CSV veri satırı* |
|---|---|---:|---:|
| [B00200](#b00200) | `hesapla.py` | 4864 | — |
| [B00272](#b00272) | `results.json` | 11015 | — |
| [B00305](#b00305) | `results.csv` | 3595 | 20 |
| [B00306](#b00306) | `dfs.csv` | 780 | 12 |

#### A12 — 40 GR/QFT eşlemesi, 80 temsilî hesap

`ONL_40_GR_QFT_FIZIK_BIRLESIK_HESAPLAR.zip`

| İçerik | Dosya yolu | Bayt | CSV veri satırı* |
|---|---|---:|---:|
| [B00118](#b00118) | `onl_fizik_80/output.txt` | 13375 | — |
| [B00273](#b00273) | `onl_fizik_80/finite_backreaction.json` | 3004 | — |
| [B00201](#b00201) | `onl_fizik_80/symmetries.py` | 2551 | — |
| [B00119](#b00119) | `onl_fizik_80/README.txt` | 1517 | — |
| [B00274](#b00274) | `onl_fizik_80/results.json` | 26013 | — |
| [B00275](#b00275) | `onl_fizik_80/symmetries.json` | 1783 | — |
| [B00307](#b00307) | `onl_fizik_80/40_GR_QFT.csv` | 6912 | 40 |
| [B00202](#b00202) | `onl_fizik_80/backreaction.py` | 3834 | — |
| [B00203](#b00203) | `onl_fizik_80/calculate.py` | 14064 | — |

Yöntem ve sınırlamalar: [B00119](#b00119) `onl_fizik_80/README.txt`

#### A13 — Relativistik hesaplar

`ONL_GR_QFT_RELATIVISTIK_HESAPLAR.zip`

| İçerik | Dosya yolu | Bayt | CSV veri satırı* |
|---|---|---:|---:|
| [B00204](#b00204) | `calculate.py` | 4393 | — |
| [B00276](#b00276) | `results.json` | 8630 | — |
| [B00120](#b00120) | `README.txt` | 472 | — |

Yöntem ve sınırlamalar: [B00120](#b00120) `README.txt`

#### A14 — GR/QFT saf kapsamı

`ONL_GR_QFT_SAF_KAPSAM_VE_HESAPLAR.zip`

| İçerik | Dosya yolu | Bayt | CSV veri satırı* |
|---|---|---:|---:|
| [B00205](#b00205) | `run.py` | 13536 | — |
| [B00206](#b00206) | `core.py` | 8300 | — |
| [B00207](#b00207) | `inventory.py` | 6492 | — |
| [B00121](#b00121) | `README.txt` | 2126 | — |
| [B00308](#b00308) | `40_GR_QFT.csv` | 7163 | 40 |
| [B00309](#b00309) | `core_checks.csv` | 7219 | 40 |
| [B00310](#b00310) | `inventory.csv` | 23251 | 195 |
| [B00277](#b00277) | `results.json` | 22025 | — |
| [B00278](#b00278) | `core.json` | 14809 | — |
| [B00122](#b00122) | `output.txt` | 8141 | — |
| [B00123](#b00123) | `core_output.txt` | 3180 | — |

Yöntem ve sınırlamalar: [B00121](#b00121) `README.txt`

#### A15 — GR: 200 başlık

`ONL_GR_200_HESAPLAMA_VE_DENETIM.zip`

| İçerik | Dosya yolu | Bayt | CSV veri satırı* |
|---|---|---:|---:|
| [B00311](#b00311) | `onl_gr_200/collision.csv` | 578 | 5 |
| [B00301](#b00301) | `onl_gr_200/math100_input.csv` | 8418 | 100 |
| [B00312](#b00312) | `onl_gr_200/math100_GR_map.csv` | 10221 | 100 |
| [B00313](#b00313) | `onl_gr_200/GR200.csv` | 30855 | 200 |
| [B00314](#b00314) | `onl_gr_200/photon.csv` | 1108 | 10 |
| [B00208](#b00208) | `onl_gr_200/compute.py` | 19593 | — |
| [B00315](#b00315) | `onl_gr_200/speed.csv` | 1454 | 12 |
| [B00209](#b00209) | `onl_gr_200/field_equations.py` | 1866 | — |
| [B00316](#b00316) | `onl_gr_200/plane_wave_order.csv` | 1151 | 4 |
| [B00210](#b00210) | `onl_gr_200/deep.py` | 3377 | — |
| [B00279](#b00279) | `onl_gr_200/field_equations.json` | 819 | — |
| [B00280](#b00280) | `onl_gr_200/audit.json` | 282 | — |
| [B00211](#b00211) | `onl_gr_200/audit.py` | 1332 | — |
| [B00317](#b00317) | `onl_gr_200/joint_limits.csv` | 824 | 16 |
| [B00006](#b00006) | `onl_gr_200/README.md` | 3747 | — |
| [B00212](#b00212) | `onl_gr_200/map100.py` | 6038 | — |

Yöntem ve sınırlamalar: [B00006](#b00006) `onl_gr_200/README.md`

#### A16 — QFT: 200 başlık

`ONL_QFT_200_HESAPLAMA_VE_DENETIM.zip`

| İçerik | Dosya yolu | Bayt | CSV veri satırı* |
|---|---|---:|---:|
| [B00213](#b00213) | `onl_qft_200/coupled.py` | 1400 | — |
| [B00318](#b00318) | `onl_qft_200/driven_modes.csv` | 7419 | 60 |
| [B00301](#b00301) | `onl_qft_200/math100_input.csv` | 8418 | 100 |
| [B00319](#b00319) | `onl_qft_200/nonlinear_lattice.csv` | 1759 | 16 |
| [B00320](#b00320) | `onl_qft_200/coupled_driven.csv` | 3802 | 36 |
| [B00321](#b00321) | `onl_qft_200/quench_uv.csv` | 562 | 16 |
| [B00322](#b00322) | `onl_qft_200/fine_tuning.csv` | 492 | 4 |
| [B00323](#b00323) | `onl_qft_200/relativity.csv` | 1089 | 7 |
| [B00324](#b00324) | `onl_qft_200/math100_QFT_map.csv` | 6428 | 100 |
| [B00325](#b00325) | `onl_qft_200/QFT200.csv` | 35380 | 200 |
| [B00326](#b00326) | `onl_qft_200/alpha_running.csv` | 1067 | 9 |
| [B00214](#b00214) | `onl_qft_200/deep.py` | 6408 | — |
| [B00007](#b00007) | `onl_qft_200/README.md` | 4044 | — |
| [B00215](#b00215) | `onl_qft_200/calculate.py` | 22120 | — |

Yöntem ve sınırlamalar: [B00007](#b00007) `onl_qft_200/README.md`

#### A17 — Bağımsız ONL/QEC: aşama 1

`ONL_QEC_ASAMA1.zip`

| İçerik | Dosya yolu | Bayt | CSV veri satırı* |
|---|---|---:|---:|
| [B00216](#b00216) | `onl_qec_stage1/run.py` | 5100 | — |
| [B00281](#b00281) | `onl_qec_stage1/checks.json` | 125 | — |
| [B00124](#b00124) | `onl_qec_stage1/log.txt` | 8958 | — |
| [B00327](#b00327) | `onl_qec_stage1/adaptive.csv` | 3344 | 15 |
| [B00328](#b00328) | `onl_qec_stage1/pauli_scan.csv` | 23572 | 480 |
| [B00329](#b00329) | `onl_qec_stage1/coherent.csv` | 3522 | 36 |
| [B00008](#b00008) | `onl_qec_stage1/README.md` | 1766 | — |

Yöntem ve sınırlamalar: [B00008](#b00008) `onl_qec_stage1/README.md`

#### D1-01 — Deney 1 R1: GR, QFT, kozmoloji

`ONL_DENEY1_GR_QFT_KOZMOLOJI.zip`

| İçerik | Dosya yolu | Bayt | CSV veri satırı* |
|---|---|---:|---:|
| [B00330](#b00330) | `ONL_DENEY1/semiclassical_finite.csv` | 1855 | 9 |
| [B00512](#b00512) | `ONL_DENEY1/experiment.log` | 9105 | — |
| [B00331](#b00331) | `ONL_DENEY1/dimension.csv` | 939 | 30 |
| [B00114](#b00114) | `ONL_DENEY1/math100/run.log` | 4432 | — |
| [B00125](#b00125) | `ONL_DENEY1/math100/exit.txt` | 2 | — |
| [B00268](#b00268) | `ONL_DENEY1/math100/results.json` | 17950 | — |
| [B00301](#b00301) | `ONL_DENEY1/math100/results.csv` | 8418 | 100 |
| [B00196](#b00196) | `ONL_DENEY1/math100/check.py` | 14836 | — |
| [B00513](#b00513) | `ONL_DENEY1/gr200/run.log` | 3167 | — |
| [B00312](#b00312) | `ONL_DENEY1/gr200/math100_GR_map.csv` | 10221 | 100 |
| [B00125](#b00125) | `ONL_DENEY1/gr200/exit.txt` | 2 | — |
| [B00313](#b00313) | `ONL_DENEY1/gr200/GR200.csv` | 30855 | 200 |
| [B00208](#b00208) | `ONL_DENEY1/gr200/compute.py` | 19593 | — |
| [B00315](#b00315) | `ONL_DENEY1/gr200/speed.csv` | 1454 | 12 |
| [B00280](#b00280) | `ONL_DENEY1/gr200/audit.json` | 282 | — |
| [B00211](#b00211) | `ONL_DENEY1/gr200/audit.py` | 1332 | — |
| [B00514](#b00514) | `ONL_DENEY1/qft200/run.log` | 55 | — |
| [B00125](#b00125) | `ONL_DENEY1/qft200/exit.txt` | 2 | — |
| [B00324](#b00324) | `ONL_DENEY1/qft200/math100_QFT_map.csv` | 6428 | 100 |
| [B00325](#b00325) | `ONL_DENEY1/qft200/QFT200.csv` | 35380 | 200 |
| [B00215](#b00215) | `ONL_DENEY1/qft200/calculate.py` | 22120 | — |
| [B00332](#b00332) | `ONL_DENEY1/cosmology.csv` | 1337 | 6 |
| [B00126](#b00126) | `ONL_DENEY1/README.txt` | 2800 | — |
| [B00515](#b00515) | `ONL_DENEY1/combined.log` | 6170 | — |
| [B00333](#b00333) | `ONL_DENEY1/dual_gear.csv` | 2342 | 20 |
| [B00334](#b00334) | `ONL_DENEY1/scalar_GR.csv` | 1171 | 8 |
| [B00335](#b00335) | `ONL_DENEY1/vacuum_thresholds.csv` | 309 | 3 |
| [B00217](#b00217) | `ONL_DENEY1/combined.py` | 3352 | — |
| [B00336](#b00336) | `ONL_DENEY1/clocks.csv` | 276 | 4 |
| [B00337](#b00337) | `ONL_DENEY1/quantum_exchange.csv` | 1324 | 8 |
| [B00338](#b00338) | `ONL_DENEY1/cosmology_profiles.csv` | 2496 | 30 |
| [B00339](#b00339) | `ONL_DENEY1/inventory500.csv` | 79545 | 500 |
| [B00282](#b00282) | `ONL_DENEY1/summary.json` | 54066 | — |
| [B00340](#b00340) | `ONL_DENEY1/dynamic_5D.csv` | 881 | 6 |
| [B00218](#b00218) | `ONL_DENEY1/experiment.py` | 7984 | — |
| [B00341](#b00341) | `ONL_DENEY1/quantum_trajectories.csv` | 12119 | 168 |

Yöntem ve sınırlamalar: [B00126](#b00126) `ONL_DENEY1/README.txt`

#### D1-02 — Deney 1 R2: döngü, çift vites ve boyut

`ONL_DENEY1_R2_DONGUSEL_HESAPLAR.zip`

| İçerik | Dosya yolu | Bayt | CSV veri satırı* |
|---|---|---:|---:|
| [B00219](#b00219) | `ONL_DENEY1_R2/extended.py` | 5178 | — |
| [B00342](#b00342) | `ONL_DENEY1_R2/limits.csv` | 791 | 6 |
| [B00516](#b00516) | `ONL_DENEY1_R2/run.log` | 8655 | — |
| [B00343](#b00343) | `ONL_DENEY1_R2/dimension.csv` | 2104 | 39 |
| [B00514](#b00514) | `ONL_DENEY1_R2/regression/qft/run.log` | 55 | — |
| [B00125](#b00125) | `ONL_DENEY1_R2/regression/qft/exit.txt` | 2 | — |
| [B00325](#b00325) | `ONL_DENEY1_R2/regression/qft/QFT200.csv` | 35380 | 200 |
| [B00215](#b00215) | `ONL_DENEY1_R2/regression/qft/calculate.py` | 22120 | — |
| [B00114](#b00114) | `ONL_DENEY1_R2/regression/math/run.log` | 4432 | — |
| [B00125](#b00125) | `ONL_DENEY1_R2/regression/math/exit.txt` | 2 | — |
| [B00268](#b00268) | `ONL_DENEY1_R2/regression/math/results.json` | 17950 | — |
| [B00301](#b00301) | `ONL_DENEY1_R2/regression/math/results.csv` | 8418 | 100 |
| [B00196](#b00196) | `ONL_DENEY1_R2/regression/math/check.py` | 14836 | — |
| [B00513](#b00513) | `ONL_DENEY1_R2/regression/gr/run.log` | 3167 | — |
| [B00125](#b00125) | `ONL_DENEY1_R2/regression/gr/exit.txt` | 2 | — |
| [B00313](#b00313) | `ONL_DENEY1_R2/regression/gr/GR200.csv` | 30855 | 200 |
| [B00208](#b00208) | `ONL_DENEY1_R2/regression/gr/compute.py` | 19593 | — |
| [B00315](#b00315) | `ONL_DENEY1_R2/regression/gr/speed.csv` | 1454 | 12 |
| [B00280](#b00280) | `ONL_DENEY1_R2/regression/gr/audit.json` | 282 | — |
| [B00211](#b00211) | `ONL_DENEY1_R2/regression/gr/audit.py` | 1332 | — |
| [B00517](#b00517) | `ONL_DENEY1_R2/extended.log` | 4850 | — |
| [B00344](#b00344) | `ONL_DENEY1_R2/uncertain_sources.csv` | 6262 | 96 |
| [B00345](#b00345) | `ONL_DENEY1_R2/floquet.csv` | 55485 | 243 |
| [B00346](#b00346) | `ONL_DENEY1_R2/dual_gear.csv` | 934 | 9 |
| [B00347](#b00347) | `ONL_DENEY1_R2/adaptive.csv` | 1071 | 9 |
| [B00220](#b00220) | `ONL_DENEY1_R2/compute.py` | 6498 | — |
| [B00348](#b00348) | `ONL_DENEY1_R2/alpha_scale.csv` | 1502 | 15 |
| [B00349](#b00349) | `ONL_DENEY1_R2/quartic_qft.csv` | 8365 | 81 |
| [B00350](#b00350) | `ONL_DENEY1_R2/inventory500.csv` | 129556 | 500 |
| [B00283](#b00283) | `ONL_DENEY1_R2/summary.json` | 2274 | — |
| [B00351](#b00351) | `ONL_DENEY1_R2/repeated_cycles.csv` | 3594 | 30 |
| [B00352](#b00352) | `ONL_DENEY1_R2/cycle_path.csv` | 669408 | 3001 |
| [B00353](#b00353) | `ONL_DENEY1_R2/floquet_refined.csv` | 48029 | 1203 |
| [B00009](#b00009) | `ONL_DENEY1_R2/README.md` | 2320 | — |
| [B00354](#b00354) | `ONL_DENEY1_R2/sectors.csv` | 2334 | 9 |

Yöntem ve sınırlamalar: [B00009](#b00009) `ONL_DENEY1_R2/README.md`

#### D1-03 — Deney 1 R3: master EFT

`ONL_DENEY1_R3_MASTER_EFT.zip`

| İçerik | Dosya yolu | Bayt | CSV veri satırı* |
|---|---|---:|---:|
| [B00355](#b00355) | `ONL_DENEY1_R3/ONL_pole_precision.csv` | 502 | 8 |
| [B00356](#b00356) | `ONL_DENEY1_R3/propagator_EFT.csv` | 641 | 6 |
| [B00357](#b00357) | `ONL_DENEY1_R3/auxiliary.csv` | 2867 | 36 |
| [B00358](#b00358) | `ONL_DENEY1_R3/adaptive_order.csv` | 1010 | 14 |
| [B00359](#b00359) | `ONL_DENEY1_R3/cycle_NEC.csv` | 308 | 4 |
| [B00360](#b00360) | `ONL_DENEY1_R3/spectral_dimension.csv` | 582 | 30 |
| [B00361](#b00361) | `ONL_DENEY1_R3/poles.csv` | 460 | 6 |
| [B00362](#b00362) | `ONL_DENEY1_R3/vacuum.csv` | 817 | 14 |
| [B00284](#b00284) | `ONL_DENEY1_R3/summary.json` | 515 | — |
| [B00363](#b00363) | `ONL_DENEY1_R3/conformal_xi.csv` | 98 | 7 |
| [B00221](#b00221) | `ONL_DENEY1_R3/test.py` | 6431 | — |
| [B00364](#b00364) | `ONL_DENEY1_R3/selfconsistent_GR.csv` | 1950 | 11 |
| [B00010](#b00010) | `ONL_DENEY1_R3/README.md` | 793 | — |

Yöntem ve sınırlamalar: [B00010](#b00010) `ONL_DENEY1_R3/README.md`

#### D1-05 — Deney 1 R5: fiziksel ölçekler

`ONL_D1_R5.zip`

| İçerik | Dosya yolu | Bayt | CSV veri satırı* |
|---|---|---:|---:|
| [B00365](#b00365) | `ONL_D1_R5/scenarios.csv` | 3354 | 12 |
| [B00366](#b00366) | `ONL_D1_R5/scales.csv` | 664 | 5 |
| [B00367](#b00367) | `ONL_D1_R5/coupled.csv` | 862 | 9 |
| [B00222](#b00222) | `ONL_D1_R5/calculate.py` | 4094 | — |

#### D1-06 — Deney 1 R6: kozmolojik referanslar

`ONL_D1_R6.zip`

| İçerik | Dosya yolu | Bayt | CSV veri satırı* |
|---|---|---:|---:|
| [B00127](#b00127) | `ONL_D1_R6/README.txt` | 892 | — |
| [B00368](#b00368) | `ONL_D1_R6/clock.csv` | 338 | 4 |
| [B00369](#b00369) | `ONL_D1_R6/coupled.csv` | 2350 | 20 |
| [B00223](#b00223) | `ONL_D1_R6/calc.py` | 3920 | — |
| [B00370](#b00370) | `ONL_D1_R6/phase.csv` | 731 | 11 |
| [B00128](#b00128) | `ONL_D1_R6/results.txt` | 5240 | — |
| [B00371](#b00371) | `ONL_D1_R6/adler.csv` | 404 | 7 |

Yöntem ve sınırlamalar: [B00127](#b00127) `ONL_D1_R6/README.txt`

#### D1-07 — Deney 1 R7: limit ve uç durumlar

`ONL_D1_R7.zip`

| İçerik | Dosya yolu | Bayt | CSV veri satırı* |
|---|---|---:|---:|
| [B00372](#b00372) | `ONL_D1_R7/endpoint_check.csv` | 1616 | 24 |
| [B00373](#b00373) | `ONL_D1_R7/results.csv` | 3592 | 12 |
| [B00224](#b00224) | `ONL_D1_R7/calc.py` | 2380 | — |
| [B00225](#b00225) | `ONL_D1_R7/check.py` | 1362 | — |

#### D1-09 — Deney 1 R9: bağımsız relativistik, graviton, yardımcı kütle alanı

`ONL_D1_R9.zip`

| İçerik | Dosya yolu | Bayt | CSV veri satırı* |
|---|---|---:|---:|
| [B00226](#b00226) | `ONL_D1_R9/test.py` | 3754 | — |
| [B00129](#b00129) | `ONL_D1_R9/README.txt` | 940 | — |
| [B00374](#b00374) | `ONL_D1_R9/auxiliary_mass.csv` | 81828 | 324 |
| [B00375](#b00375) | `ONL_D1_R9/collision.csv` | 2484 | 24 |
| [B00376](#b00376) | `ONL_D1_R9/graviton.csv` | 3028 | 27 |

Yöntem ve sınırlamalar: [B00129](#b00129) `ONL_D1_R9/README.txt`

#### D1-10 — Deney 1 R10: bağımsız kuplaj

`ONL_D1_R10.zip`

| İçerik | Dosya yolu | Bayt | CSV veri satırı* |
|---|---|---:|---:|
| [B00377](#b00377) | `ONL_D1_R10/three_level.csv` | 1200 | 9 |
| [B00378](#b00378) | `ONL_D1_R10/matching.csv` | 882 | 16 |
| [B00379](#b00379) | `ONL_D1_R10/loop.csv` | 2666 | 36 |
| [B00380](#b00380) | `ONL_D1_R10/trace.csv` | 405 | 7 |
| [B00381](#b00381) | `ONL_D1_R10/barrier.csv` | 2271 | 21 |
| [B00227](#b00227) | `ONL_D1_R10/test.py` | 3227 | — |
| [B00011](#b00011) | `ONL_D1_R10/README.md` | 1441 | — |

Yöntem ve sınırlamalar: [B00011](#b00011) `ONL_D1_R10/README.md`

#### D2-01 — Deney 2 R1: topoloji/Hilbert ve 500 envanter

`ONL_DENEY2_R1_500_BASLIK.zip`

| İçerik | Dosya yolu | Bayt | CSV veri satırı* |
|---|---|---:|---:|
| [B00228](#b00228) | `ONL_D2_R1/regress.py` | 1289 | — |
| [B00382](#b00382) | `ONL_D2_R1/regression500.csv` | 11016 | 500 |
| [B00114](#b00114) | `ONL_D2_R1/regression/math.log` | 4432 | — |
| [B00325](#b00325) | `ONL_D2_R1/regression/qft/QFT200.csv` | 35380 | 200 |
| [B00215](#b00215) | `ONL_D2_R1/regression/qft/calculate.py` | 22120 | — |
| [B00268](#b00268) | `ONL_D2_R1/regression/math/results.json` | 17950 | — |
| [B00301](#b00301) | `ONL_D2_R1/regression/math/results.csv` | 8418 | 100 |
| [B00196](#b00196) | `ONL_D2_R1/regression/math/check.py` | 14836 | — |
| [B00514](#b00514) | `ONL_D2_R1/regression/qft.log` | 55 | — |
| [B00313](#b00313) | `ONL_D2_R1/regression/gr/GR200.csv` | 30855 | 200 |
| [B00208](#b00208) | `ONL_D2_R1/regression/gr/compute.py` | 19593 | — |
| [B00315](#b00315) | `ONL_D2_R1/regression/gr/speed.csv` | 1454 | 12 |
| [B00280](#b00280) | `ONL_D2_R1/regression/gr/audit.json` | 282 | — |
| [B00211](#b00211) | `ONL_D2_R1/regression/gr/audit.py` | 1332 | — |
| [B00513](#b00513) | `ONL_D2_R1/regression/gr.log` | 3167 | — |
| [B00383](#b00383) | `ONL_D2_R1/heat.csv` | 271 | 5 |
| [B00229](#b00229) | `ONL_D2_R1/run.py` | 14332 | — |
| [B00384](#b00384) | `ONL_D2_R1/spectrum.csv` | 6357 | 60 |
| [B00385](#b00385) | `ONL_D2_R1/scattering.csv` | 1046 | 25 |
| [B00301](#b00301) | `ONL_D2_R1/baseline/onl_100/results.csv` | 8418 | 100 |
| [B00313](#b00313) | `ONL_D2_R1/baseline/onl_gr_200/GR200.csv` | 30855 | 200 |
| [B00325](#b00325) | `ONL_D2_R1/baseline/onl_qft_200/QFT200.csv` | 35380 | 200 |
| [B00386](#b00386) | `ONL_D2_R1/tests.csv` | 23297 | 114 |
| [B00387](#b00387) | `ONL_D2_R1/inventory500.csv` | 132245 | 500 |
| [B00285](#b00285) | `ONL_D2_R1/summary.json` | 514 | — |
| [B00388](#b00388) | `ONL_D2_R1/precision.csv` | 592 | 7 |
| [B00389](#b00389) | `ONL_D2_R1/curvature.csv` | 408 | 12 |
| [B00012](#b00012) | `ONL_D2_R1/README.md` | 3401 | — |

Yöntem ve sınırlamalar: [B00012](#b00012) `ONL_D2_R1/README.md`

#### D2-02 — Deney 2 R2: tek merkez

`ONL_DENEY2_R2_TEK_MERKEZ.zip`

| İçerik | Dosya yolu | Bayt | CSV veri satırı* |
|---|---|---:|---:|
| [B00387](#b00387) | `ONL_D2_R2/baseline_inventory.csv` | 132245 | 500 |
| [B00390](#b00390) | `ONL_D2_R2/coherence.csv` | 2488 | 45 |
| [B00230](#b00230) | `ONL_D2_R2/run.py` | 5232 | — |
| [B00391](#b00391) | `ONL_D2_R2/spectrum.csv` | 27822 | 360 |
| [B00392](#b00392) | `ONL_D2_R2/scattering.csv` | 21460 | 252 |
| [B00393](#b00393) | `ONL_D2_R2/tests.csv` | 31082 | 491 |
| [B00394](#b00394) | `ONL_D2_R2/inventory500.csv` | 140514 | 500 |
| [B00395](#b00395) | `ONL_D2_R2/curvature.csv` | 592 | 12 |
| [B00013](#b00013) | `ONL_D2_R2/README.md` | 2400 | — |

Yöntem ve sınırlamalar: [B00013](#b00013) `ONL_D2_R2/README.md`

#### D2-03a — Deney 2 R3: kod ve sonuçlar

`ONL_DENEY2_R3_KOD_VE_SONUCLAR.zip`

| İçerik | Dosya yolu | Bayt | CSV veri satırı* |
|---|---|---:|---:|
| [B00013](#b00013) | `ONL_D2_R3/R2_recheck/README.md` | 2400 | — |
| [B00387](#b00387) | `ONL_D2_R3/R2_recheck/baseline_inventory.csv` | 132245 | 500 |
| [B00390](#b00390) | `ONL_D2_R3/R2_recheck/coherence.csv` | 2488 | 45 |
| [B00395](#b00395) | `ONL_D2_R3/R2_recheck/curvature.csv` | 592 | 12 |
| [B00394](#b00394) | `ONL_D2_R3/R2_recheck/inventory500.csv` | 140514 | 500 |
| [B00130](#b00130) | `ONL_D2_R3/R2_recheck/output.txt` | 1820 | — |
| [B00230](#b00230) | `ONL_D2_R3/R2_recheck/run.py` | 5232 | — |
| [B00392](#b00392) | `ONL_D2_R3/R2_recheck/scattering.csv` | 21460 | 252 |
| [B00391](#b00391) | `ONL_D2_R3/R2_recheck/spectrum.csv` | 27822 | 360 |
| [B00393](#b00393) | `ONL_D2_R3/R2_recheck/tests.csv` | 31082 | 491 |
| [B00014](#b00014) | `ONL_D2_R3/README.md` | 7171 | — |
| [B00396](#b00396) | `ONL_D2_R3/adaptive_projection.csv` | 1280 | 12 |
| [B00397](#b00397) | `ONL_D2_R3/all_tests.csv` | 32245 | 499 |
| [B00231](#b00231) | `ONL_D2_R3/assemble.py` | 2070 | — |
| [B00398](#b00398) | `ONL_D2_R3/combined_tests.csv` | 70640 | 990 |
| [B00399](#b00399) | `ONL_D2_R3/common_limit.csv` | 3209 | 32 |
| [B00400](#b00400) | `ONL_D2_R3/coupled_deterministic.csv` | 4407 | 48 |
| [B00401](#b00401) | `ONL_D2_R3/coupled_stochastic.csv` | 2239 | 20 |
| [B00402](#b00402) | `ONL_D2_R3/deterministic_convergence.csv` | 961 | 12 |
| [B00403](#b00403) | `ONL_D2_R3/direction_integral.csv` | 1238 | 12 |
| [B00404](#b00404) | `ONL_D2_R3/dynamic_dimension.csv` | 13028 | 123 |
| [B00232](#b00232) | `ONL_D2_R3/dynamic_dimension.py` | 897 | — |
| [B00405](#b00405) | `ONL_D2_R3/dynamic_dimension_tests.csv` | 7235 | 123 |
| [B00406](#b00406) | `ONL_D2_R3/dynamic_selection.csv` | 4440 | 30 |
| [B00131](#b00131) | `ONL_D2_R3/environment.txt` | 155 | — |
| [B00407](#b00407) | `ONL_D2_R3/fixed_source.csv` | 582 | 8 |
| [B00233](#b00233) | `ONL_D2_R3/graph.py` | 3030 | — |
| [B00408](#b00408) | `ONL_D2_R3/graph_coupled.csv` | 2399 | 24 |
| [B00409](#b00409) | `ONL_D2_R3/graph_tests.csv` | 2083 | 30 |
| [B00410](#b00410) | `ONL_D2_R3/infinite_adaptive.csv` | 2377 | 20 |
| [B00411](#b00411) | `ONL_D2_R3/inventory500.csv` | 224472 | 500 |
| [B00394](#b00394) | `ONL_D2_R3/inventory_R2.csv` | 140514 | 500 |
| [B00301](#b00301) | `ONL_D2_R3/legacy_recheck/baseline/onl_100/results.csv` | 8418 | 100 |
| [B00313](#b00313) | `ONL_D2_R3/legacy_recheck/baseline/onl_gr_200/GR200.csv` | 30855 | 200 |
| [B00325](#b00325) | `ONL_D2_R3/legacy_recheck/baseline/onl_qft_200/QFT200.csv` | 35380 | 200 |
| [B00387](#b00387) | `ONL_D2_R3/legacy_recheck/inventory500.csv` | 132245 | 500 |
| [B00132](#b00132) | `ONL_D2_R3/legacy_recheck/output.txt` | 95 | — |
| [B00228](#b00228) | `ONL_D2_R3/legacy_recheck/regress.py` | 1289 | — |
| [B00313](#b00313) | `ONL_D2_R3/legacy_recheck/regression/gr/GR200.csv` | 30855 | 200 |
| [B00280](#b00280) | `ONL_D2_R3/legacy_recheck/regression/gr/audit.json` | 282 | — |
| [B00211](#b00211) | `ONL_D2_R3/legacy_recheck/regression/gr/audit.py` | 1332 | — |
| [B00208](#b00208) | `ONL_D2_R3/legacy_recheck/regression/gr/compute.py` | 19593 | — |
| [B00315](#b00315) | `ONL_D2_R3/legacy_recheck/regression/gr/speed.csv` | 1454 | 12 |
| [B00513](#b00513) | `ONL_D2_R3/legacy_recheck/regression/gr.log` | 3167 | — |
| [B00196](#b00196) | `ONL_D2_R3/legacy_recheck/regression/math/check.py` | 14836 | — |
| [B00301](#b00301) | `ONL_D2_R3/legacy_recheck/regression/math/results.csv` | 8418 | 100 |
| [B00268](#b00268) | `ONL_D2_R3/legacy_recheck/regression/math/results.json` | 17950 | — |
| [B00114](#b00114) | `ONL_D2_R3/legacy_recheck/regression/math.log` | 4432 | — |
| [B00325](#b00325) | `ONL_D2_R3/legacy_recheck/regression/qft/QFT200.csv` | 35380 | 200 |
| [B00215](#b00215) | `ONL_D2_R3/legacy_recheck/regression/qft/calculate.py` | 22120 | — |
| [B00514](#b00514) | `ONL_D2_R3/legacy_recheck/regression/qft.log` | 55 | — |
| [B00382](#b00382) | `ONL_D2_R3/legacy_recheck/regression500.csv` | 11016 | 500 |
| [B00412](#b00412) | `ONL_D2_R3/mixed_refinement.csv` | 292 | 4 |
| [B00413](#b00413) | `ONL_D2_R3/moving_chart.csv` | 6490 | 12 |
| [B00414](#b00414) | `ONL_D2_R3/multi_source.csv` | 1668 | 18 |
| [B00234](#b00234) | `ONL_D2_R3/run.py` | 10826 | — |
| [B00263](#b00263) | `ONL_D2_R3/run_all.sh` | 204 | — |
| [B00415](#b00415) | `ONL_D2_R3/source_selection.csv` | 15928 | 100 |
| [B00416](#b00416) | `ONL_D2_R3/stochastic_exact.csv` | 1869 | 15 |
| [B00417](#b00417) | `ONL_D2_R3/stochastic_order.csv` | 224 | 3 |
| [B00286](#b00286) | `ONL_D2_R3/summary.json` | 1361 | — |
| [B00287](#b00287) | `ONL_D2_R3/summary_all.json` | 2012 | — |
| [B00418](#b00418) | `ONL_D2_R3/tests.csv` | 23003 | 346 |

Yöntem ve sınırlamalar: [B00014](#b00014) `ONL_D2_R3/README.md`

#### D2-03b — Deney 2 R3: tam veri

`ONL_DENEY2_R3_TAM_VERI.zip`

| İçerik | Dosya yolu | Bayt | CSV veri satırı* |
|---|---|---:|---:|
| [B00013](#b00013) | `ONL_D2_R3/R2_recheck/README.md` | 2400 | — |
| [B00387](#b00387) | `ONL_D2_R3/R2_recheck/baseline_inventory.csv` | 132245 | 500 |
| [B00390](#b00390) | `ONL_D2_R3/R2_recheck/coherence.csv` | 2488 | 45 |
| [B00395](#b00395) | `ONL_D2_R3/R2_recheck/curvature.csv` | 592 | 12 |
| [B00394](#b00394) | `ONL_D2_R3/R2_recheck/inventory500.csv` | 140514 | 500 |
| [B00130](#b00130) | `ONL_D2_R3/R2_recheck/output.txt` | 1820 | — |
| [B00230](#b00230) | `ONL_D2_R3/R2_recheck/run.py` | 5232 | — |
| [B00392](#b00392) | `ONL_D2_R3/R2_recheck/scattering.csv` | 21460 | 252 |
| [B00391](#b00391) | `ONL_D2_R3/R2_recheck/spectrum.csv` | 27822 | 360 |
| [B00393](#b00393) | `ONL_D2_R3/R2_recheck/tests.csv` | 31082 | 491 |
| [B00014](#b00014) | `ONL_D2_R3/README.md` | 7171 | — |
| [B00396](#b00396) | `ONL_D2_R3/adaptive_projection.csv` | 1280 | 12 |
| [B00397](#b00397) | `ONL_D2_R3/all_tests.csv` | 32245 | 499 |
| [B00231](#b00231) | `ONL_D2_R3/assemble.py` | 2070 | — |
| [B00398](#b00398) | `ONL_D2_R3/combined_tests.csv` | 70640 | 990 |
| [B00399](#b00399) | `ONL_D2_R3/common_limit.csv` | 3209 | 32 |
| [B00400](#b00400) | `ONL_D2_R3/coupled_deterministic.csv` | 4407 | 48 |
| [B00401](#b00401) | `ONL_D2_R3/coupled_stochastic.csv` | 2239 | 20 |
| [B00402](#b00402) | `ONL_D2_R3/deterministic_convergence.csv` | 961 | 12 |
| [B00403](#b00403) | `ONL_D2_R3/direction_integral.csv` | 1238 | 12 |
| [B00404](#b00404) | `ONL_D2_R3/dynamic_dimension.csv` | 13028 | 123 |
| [B00232](#b00232) | `ONL_D2_R3/dynamic_dimension.py` | 897 | — |
| [B00405](#b00405) | `ONL_D2_R3/dynamic_dimension_tests.csv` | 7235 | 123 |
| [B00406](#b00406) | `ONL_D2_R3/dynamic_selection.csv` | 4440 | 30 |
| [B00131](#b00131) | `ONL_D2_R3/environment.txt` | 155 | — |
| [B00407](#b00407) | `ONL_D2_R3/fixed_source.csv` | 582 | 8 |
| [B00544](#b00544) | `ONL_D2_R3/gbm_paths_0.2.npz` | 16104503 | — |
| [B00545](#b00545) | `ONL_D2_R3/gbm_paths_0.6.npz` | 16105628 | — |
| [B00546](#b00546) | `ONL_D2_R3/gbm_paths_1.0.npz` | 16105484 | — |
| [B00233](#b00233) | `ONL_D2_R3/graph.py` | 3030 | — |
| [B00408](#b00408) | `ONL_D2_R3/graph_coupled.csv` | 2399 | 24 |
| [B00547](#b00547) | `ONL_D2_R3/graph_paths_16.npz` | 284737 | — |
| [B00548](#b00548) | `ONL_D2_R3/graph_paths_4.npz` | 261016 | — |
| [B00549](#b00549) | `ONL_D2_R3/graph_paths_8.npz` | 268938 | — |
| [B00409](#b00409) | `ONL_D2_R3/graph_tests.csv` | 2083 | 30 |
| [B00410](#b00410) | `ONL_D2_R3/infinite_adaptive.csv` | 2377 | 20 |
| [B00411](#b00411) | `ONL_D2_R3/inventory500.csv` | 224472 | 500 |
| [B00394](#b00394) | `ONL_D2_R3/inventory_R2.csv` | 140514 | 500 |
| [B00301](#b00301) | `ONL_D2_R3/legacy_recheck/baseline/onl_100/results.csv` | 8418 | 100 |
| [B00313](#b00313) | `ONL_D2_R3/legacy_recheck/baseline/onl_gr_200/GR200.csv` | 30855 | 200 |
| [B00325](#b00325) | `ONL_D2_R3/legacy_recheck/baseline/onl_qft_200/QFT200.csv` | 35380 | 200 |
| [B00387](#b00387) | `ONL_D2_R3/legacy_recheck/inventory500.csv` | 132245 | 500 |
| [B00132](#b00132) | `ONL_D2_R3/legacy_recheck/output.txt` | 95 | — |
| [B00228](#b00228) | `ONL_D2_R3/legacy_recheck/regress.py` | 1289 | — |
| [B00313](#b00313) | `ONL_D2_R3/legacy_recheck/regression/gr/GR200.csv` | 30855 | 200 |
| [B00280](#b00280) | `ONL_D2_R3/legacy_recheck/regression/gr/audit.json` | 282 | — |
| [B00211](#b00211) | `ONL_D2_R3/legacy_recheck/regression/gr/audit.py` | 1332 | — |
| [B00208](#b00208) | `ONL_D2_R3/legacy_recheck/regression/gr/compute.py` | 19593 | — |
| [B00315](#b00315) | `ONL_D2_R3/legacy_recheck/regression/gr/speed.csv` | 1454 | 12 |
| [B00513](#b00513) | `ONL_D2_R3/legacy_recheck/regression/gr.log` | 3167 | — |
| [B00196](#b00196) | `ONL_D2_R3/legacy_recheck/regression/math/check.py` | 14836 | — |
| [B00301](#b00301) | `ONL_D2_R3/legacy_recheck/regression/math/results.csv` | 8418 | 100 |
| [B00268](#b00268) | `ONL_D2_R3/legacy_recheck/regression/math/results.json` | 17950 | — |
| [B00114](#b00114) | `ONL_D2_R3/legacy_recheck/regression/math.log` | 4432 | — |
| [B00325](#b00325) | `ONL_D2_R3/legacy_recheck/regression/qft/QFT200.csv` | 35380 | 200 |
| [B00215](#b00215) | `ONL_D2_R3/legacy_recheck/regression/qft/calculate.py` | 22120 | — |
| [B00514](#b00514) | `ONL_D2_R3/legacy_recheck/regression/qft.log` | 55 | — |
| [B00382](#b00382) | `ONL_D2_R3/legacy_recheck/regression500.csv` | 11016 | 500 |
| [B00550](#b00550) | `ONL_D2_R3/mixed_paths_n16.npz` | 543208 | — |
| [B00551](#b00551) | `ONL_D2_R3/mixed_paths_n2.npz` | 507779 | — |
| [B00552](#b00552) | `ONL_D2_R3/mixed_paths_n4.npz` | 512222 | — |
| [B00553](#b00553) | `ONL_D2_R3/mixed_paths_n8.npz` | 521673 | — |
| [B00412](#b00412) | `ONL_D2_R3/mixed_refinement.csv` | 292 | 4 |
| [B00413](#b00413) | `ONL_D2_R3/moving_chart.csv` | 6490 | 12 |
| [B00414](#b00414) | `ONL_D2_R3/multi_source.csv` | 1668 | 18 |
| [B00234](#b00234) | `ONL_D2_R3/run.py` | 10826 | — |
| [B00263](#b00263) | `ONL_D2_R3/run_all.sh` | 204 | — |
| [B00415](#b00415) | `ONL_D2_R3/source_selection.csv` | 15928 | 100 |
| [B00416](#b00416) | `ONL_D2_R3/stochastic_exact.csv` | 1869 | 15 |
| [B00417](#b00417) | `ONL_D2_R3/stochastic_order.csv` | 224 | 3 |
| [B00286](#b00286) | `ONL_D2_R3/summary.json` | 1361 | — |
| [B00287](#b00287) | `ONL_D2_R3/summary_all.json` | 2012 | — |
| [B00418](#b00418) | `ONL_D2_R3/tests.csv` | 23003 | 346 |

Yöntem ve sınırlamalar: [B00014](#b00014) `ONL_D2_R3/README.md`

#### D2-04 — Deney 2 R4: çok boyutlu merkez

`ONL_DENEY2_R4_COK_BOYUT.zip`

| İçerik | Dosya yolu | Bayt | CSV veri satırı* |
|---|---|---:|---:|
| [B00419](#b00419) | `ONL_D2_R4/geometry.csv` | 1574 | 11 |
| [B00411](#b00411) | `ONL_D2_R4/inventory_R3_reference.csv` | 224472 | 500 |
| [B00420](#b00420) | `ONL_D2_R4/radial.csv` | 1810 | 44 |
| [B00235](#b00235) | `ONL_D2_R4/run.py` | 4195 | — |
| [B00421](#b00421) | `ONL_D2_R4/spectrum.csv` | 3038 | 121 |
| [B00422](#b00422) | `ONL_D2_R4/checks.csv` | 6569 | 106 |
| [B00423](#b00423) | `ONL_D2_R4/dynamics.csv` | 4422 | 72 |
| [B00424](#b00424) | `ONL_D2_R4/infinite.csv` | 745 | 12 |
| [B00015](#b00015) | `ONL_D2_R4/README.md` | 1491 | — |

Yöntem ve sınırlamalar: [B00015](#b00015) `ONL_D2_R4/README.md`

#### D2-05 — Deney 2 R5: Hilbert

`ONL_DENEY2_R5_HILBERT.zip`

| İçerik | Dosya yolu | Bayt | CSV veri satırı* |
|---|---|---:|---:|
| [B00411](#b00411) | `ONL_D2_R5/inventory_R3_reference.csv` | 224472 | 500 |
| [B00425](#b00425) | `ONL_D2_R5/infinite_tail.csv` | 603 | 16 |
| [B00236](#b00236) | `ONL_D2_R5/run.py` | 4733 | — |
| [B00426](#b00426) | `ONL_D2_R5/spectrum.csv` | 15996 | 189 |
| [B00427](#b00427) | `ONL_D2_R5/star_spectrum.csv` | 2200 | 48 |
| [B00554](#b00554) | `ONL_D2_R5/stochastic_inputs.npz` | 126306 | — |
| [B00428](#b00428) | `ONL_D2_R5/checks.csv` | 13001 | 426 |
| [B00288](#b00288) | `ONL_D2_R5/summary.json` | 162 | — |
| [B00429](#b00429) | `ONL_D2_R5/dynamics.csv` | 799 | 10 |
| [B00016](#b00016) | `ONL_D2_R5/README.md` | 2482 | — |

Yöntem ve sınırlamalar: [B00016](#b00016) `ONL_D2_R5/README.md`

#### D2-06 — Deney 2 R6: dinamik yönler

`ONL_DENEY2_R6_DINAMIK_YONLER.zip`

| İçerik | Dosya yolu | Bayt | CSV veri satırı* |
|---|---|---:|---:|
| [B00237](#b00237) | `ONL_D2_R6/extra.py` | 3746 | — |
| [B00430](#b00430) | `ONL_D2_R6/rigged.csv` | 248 | 5 |
| [B00431](#b00431) | `ONL_D2_R6/fock.csv` | 212 | 5 |
| [B00411](#b00411) | `ONL_D2_R6/inventory_R3_reference.csv` | 224472 | 500 |
| [B00432](#b00432) | `ONL_D2_R6/infinite_chain.csv` | 1244 | 18 |
| [B00433](#b00433) | `ONL_D2_R6/inventory500_R6.csv` | 233124 | 500 |
| [B00434](#b00434) | `ONL_D2_R6/order.csv` | 879 | 20 |
| [B00238](#b00238) | `ONL_D2_R6/run.py` | 9488 | — |
| [B00435](#b00435) | `ONL_D2_R6/projectors.csv` | 5863 | 56 |
| [B00555](#b00555) | `ONL_D2_R6/noncommuting_noise.npz` | 8037901 | — |
| [B00436](#b00436) | `ONL_D2_R6/checks.csv` | 28250 | 740 |
| [B00556](#b00556) | `ONL_D2_R6/brownian_inputs.npz` | 32150708 | — |
| [B00437](#b00437) | `ONL_D2_R6/rotating_metric.csv` | 1649 | 20 |
| [B00438](#b00438) | `ONL_D2_R6/stochastic.csv` | 2160 | 36 |
| [B00439](#b00439) | `ONL_D2_R6/berry.csv` | 1718 | 24 |
| [B00440](#b00440) | `ONL_D2_R6/pulse.csv` | 4788 | 55 |
| [B00289](#b00289) | `ONL_D2_R6/summary.json` | 128 | — |
| [B00441](#b00441) | `ONL_D2_R6/noncommuting_stochastic.csv` | 527 | 7 |
| [B00442](#b00442) | `ONL_D2_R6/all_checks.csv` | 37037 | 933 |
| [B00443](#b00443) | `ONL_D2_R6/multi_source.csv` | 1046 | 15 |
| [B00444](#b00444) | `ONL_D2_R6/rank_jump.csv` | 527 | 24 |
| [B00445](#b00445) | `ONL_D2_R6/extra_checks.csv` | 4069 | 85 |
| [B00446](#b00446) | `ONL_D2_R6/nonlinear.csv` | 1534 | 24 |
| [B00447](#b00447) | `ONL_D2_R6/moments.csv` | 1174 | 108 |
| [B00017](#b00017) | `ONL_D2_R6/README.md` | 5786 | — |
| [B00448](#b00448) | `ONL_D2_R6/joint.csv` | 6315 | 108 |
| [B00449](#b00449) | `ONL_D2_R6/joint_checks.csv` | 4807 | 108 |
| [B00239](#b00239) | `ONL_D2_R6/joint.py` | 1907 | — |
| [B00557](#b00557) | `ONL_D2_R6/joint_noise.npz` | 502538 | — |

Yöntem ve sınırlamalar: [B00017](#b00017) `ONL_D2_R6/README.md`

#### D2-07 — Deney 2 R7: ONL-AS

`ONL_DENEY2_R7_ALGORITMA.zip`

| İçerik | Dosya yolu | Bayt | CSV veri satırı* |
|---|---|---:|---:|
| [B00450](#b00450) | `ONL_D2_R7/exhaustive.csv` | 9211 | 160 |
| [B00240](#b00240) | `ONL_D2_R7/run.py` | 6481 | — |
| [B00451](#b00451) | `ONL_D2_R7/moving.csv` | 1988 | 24 |
| [B00452](#b00452) | `ONL_D2_R7/history.csv` | 723228 | 6912 |
| [B00433](#b00433) | `ONL_D2_R7/inventory500_R6_reference.csv` | 233124 | 500 |
| [B00453](#b00453) | `ONL_D2_R7/benchmark.csv` | 15416 | 72 |
| [B00241](#b00241) | `ONL_D2_R7/moving.py` | 2153 | — |
| [B00018](#b00018) | `ONL_D2_R7/README.md` | 4053 | — |

Yöntem ve sınırlamalar: [B00018](#b00018) `ONL_D2_R7/README.md`

#### D2-08 — Deney 2 R8: 101 algoritma

`ONL_DENEY2_R8_ALGORITMA_KATALOG.zip`

| İçerik | Dosya yolu | Bayt | CSV veri satırı* |
|---|---|---:|---:|
| [B00019](#b00019) | `ONL_D2_R8/README.md` | 4334 | — |
| [B00242](#b00242) | `ONL_D2_R8/adaptive.py` | 6154 | — |
| [B00454](#b00454) | `ONL_D2_R8/adaptive_tests.csv` | 36078 | 396 |
| [B00455](#b00455) | `ONL_D2_R8/all_catalog_tests.csv` | 73689 | 1051 |
| [B00243](#b00243) | `ONL_D2_R8/extra.py` | 7453 | — |
| [B00456](#b00456) | `ONL_D2_R8/extra_tests.csv` | 10097 | 108 |
| [B00457](#b00457) | `ONL_D2_R8/inventory.csv` | 3312 | 101 |
| [B00458](#b00458) | `ONL_D2_R8/inventory_final.csv` | 3338 | 101 |
| [B00459](#b00459) | `ONL_D2_R8/method_checks.csv` | 5559 | 81 |
| [B00460](#b00460) | `ONL_D2_R8/monte_carlo.csv` | 1782 | 20 |
| [B00240](#b00240) | `ONL_D2_R8/onl_as_reference.py` | 6481 | — |
| [B00461](#b00461) | `ONL_D2_R8/portfolio_optimum.csv` | 1308 | 80 |
| [B00290](#b00290) | `ONL_D2_R8/portfolio_summary.json` | 175 | — |
| [B00518](#b00518) | `ONL_D2_R8/run.log` | 1953 | — |
| [B00244](#b00244) | `ONL_D2_R8/run.py` | 28986 | — |
| [B00462](#b00462) | `ONL_D2_R8/sorting_benchmark.csv` | 2290 | 36 |
| [B00463](#b00463) | `ONL_D2_R8/tests.csv` | 63652 | 943 |

Yöntem ve sınırlamalar: [B00019](#b00019) `ONL_D2_R8/README.md`

#### D2-09 — Deney 2 R9: aday matematiksel temeller

`ONL_DENEY2_R9_MATEMATIKSEL_TEMELLER.zip`

| İçerik | Dosya yolu | Bayt | CSV veri satırı* |
|---|---|---:|---:|
| [B00245](#b00245) | `ONL_D2_R9/run.py` | 9304 | — |
| [B00464](#b00464) | `ONL_D2_R9/dynamic_metric_bounds.csv` | 5261 | 78 |
| [B00465](#b00465) | `ONL_D2_R9/checks.csv` | 49464 | 868 |
| [B00291](#b00291) | `ONL_D2_R9/summary.json` | 1070 | — |
| [B00466](#b00466) | `ONL_D2_R9/leakage.csv` | 4530 | 63 |
| [B00467](#b00467) | `ONL_D2_R9/star_metric.csv` | 2220 | 21 |
| [B00020](#b00020) | `ONL_D2_R9/README.md` | 8483 | — |

Yöntem ve sınırlamalar: [B00020](#b00020) `ONL_D2_R9/README.md`

#### D1-F — Deney 1: R9 ile nihai karşılaştırmalı denetim

`ONL_DENEY1_YENI_ONL_R9_TAM_DENETIM.zip`

| İçerik | Dosya yolu | Bayt | CSV veri satırı* |
|---|---|---:|---:|
| [B00468](#b00468) | `ONL_D1_YENI/auxiliary_jet.csv` | 2470 | 36 |
| [B00469](#b00469) | `ONL_D1_YENI/mass_time_scaling.csv` | 683 | 8 |
| [B00519](#b00519) | `ONL_D1_YENI/run.log` | 569 | — |
| [B00246](#b00246) | `ONL_D1_YENI/extra.py` | 5464 | — |
| [B00470](#b00470) | `ONL_D1_YENI/Fock_GR_Galerkin.csv` | 2685 | 15 |
| [B00471](#b00471) | `ONL_D1_YENI/stochastic_density.csv` | 3396 | 36 |
| [B00520](#b00520) | `ONL_D1_YENI/replay.log` | 1212 | — |
| [B00472](#b00472) | `ONL_D1_YENI/GR_jet_evolution.csv` | 1609 | 11 |
| [B00219](#b00219) | `ONL_D1_YENI/replay/ONL_DENEY1_R2/extended.py` | 5178 | — |
| [B00342](#b00342) | `ONL_D1_YENI/replay/ONL_DENEY1_R2/limits.csv` | 791 | 6 |
| [B00516](#b00516) | `ONL_D1_YENI/replay/ONL_DENEY1_R2/run.log` | 8655 | — |
| [B00343](#b00343) | `ONL_D1_YENI/replay/ONL_DENEY1_R2/dimension.csv` | 2104 | 39 |
| [B00517](#b00517) | `ONL_D1_YENI/replay/ONL_DENEY1_R2/extended.py.replay.log` | 4850 | — |
| [B00516](#b00516) | `ONL_D1_YENI/replay/ONL_DENEY1_R2/compute.py.replay.log` | 8655 | — |
| [B00514](#b00514) | `ONL_D1_YENI/replay/ONL_DENEY1_R2/regression/qft/run.log` | 55 | — |
| [B00125](#b00125) | `ONL_D1_YENI/replay/ONL_DENEY1_R2/regression/qft/exit.txt` | 2 | — |
| [B00325](#b00325) | `ONL_D1_YENI/replay/ONL_DENEY1_R2/regression/qft/QFT200.csv` | 35380 | 200 |
| [B00215](#b00215) | `ONL_D1_YENI/replay/ONL_DENEY1_R2/regression/qft/calculate.py` | 22120 | — |
| [B00114](#b00114) | `ONL_D1_YENI/replay/ONL_DENEY1_R2/regression/math/run.log` | 4432 | — |
| [B00125](#b00125) | `ONL_D1_YENI/replay/ONL_DENEY1_R2/regression/math/exit.txt` | 2 | — |
| [B00268](#b00268) | `ONL_D1_YENI/replay/ONL_DENEY1_R2/regression/math/results.json` | 17950 | — |
| [B00301](#b00301) | `ONL_D1_YENI/replay/ONL_DENEY1_R2/regression/math/results.csv` | 8418 | 100 |
| [B00196](#b00196) | `ONL_D1_YENI/replay/ONL_DENEY1_R2/regression/math/check.py` | 14836 | — |
| [B00513](#b00513) | `ONL_D1_YENI/replay/ONL_DENEY1_R2/regression/gr/run.log` | 3167 | — |
| [B00125](#b00125) | `ONL_D1_YENI/replay/ONL_DENEY1_R2/regression/gr/exit.txt` | 2 | — |
| [B00313](#b00313) | `ONL_D1_YENI/replay/ONL_DENEY1_R2/regression/gr/GR200.csv` | 30855 | 200 |
| [B00208](#b00208) | `ONL_D1_YENI/replay/ONL_DENEY1_R2/regression/gr/compute.py` | 19593 | — |
| [B00315](#b00315) | `ONL_D1_YENI/replay/ONL_DENEY1_R2/regression/gr/speed.csv` | 1454 | 12 |
| [B00280](#b00280) | `ONL_D1_YENI/replay/ONL_DENEY1_R2/regression/gr/audit.json` | 282 | — |
| [B00211](#b00211) | `ONL_D1_YENI/replay/ONL_DENEY1_R2/regression/gr/audit.py` | 1332 | — |
| [B00517](#b00517) | `ONL_D1_YENI/replay/ONL_DENEY1_R2/extended.log` | 4850 | — |
| [B00344](#b00344) | `ONL_D1_YENI/replay/ONL_DENEY1_R2/uncertain_sources.csv` | 6262 | 96 |
| [B00345](#b00345) | `ONL_D1_YENI/replay/ONL_DENEY1_R2/floquet.csv` | 55485 | 243 |
| [B00346](#b00346) | `ONL_D1_YENI/replay/ONL_DENEY1_R2/dual_gear.csv` | 934 | 9 |
| [B00347](#b00347) | `ONL_D1_YENI/replay/ONL_DENEY1_R2/adaptive.csv` | 1071 | 9 |
| [B00220](#b00220) | `ONL_D1_YENI/replay/ONL_DENEY1_R2/compute.py` | 6498 | — |
| [B00348](#b00348) | `ONL_D1_YENI/replay/ONL_DENEY1_R2/alpha_scale.csv` | 1502 | 15 |
| [B00349](#b00349) | `ONL_D1_YENI/replay/ONL_DENEY1_R2/quartic_qft.csv` | 8365 | 81 |
| [B00350](#b00350) | `ONL_D1_YENI/replay/ONL_DENEY1_R2/inventory500.csv` | 129556 | 500 |
| [B00283](#b00283) | `ONL_D1_YENI/replay/ONL_DENEY1_R2/summary.json` | 2274 | — |
| [B00351](#b00351) | `ONL_D1_YENI/replay/ONL_DENEY1_R2/repeated_cycles.csv` | 3594 | 30 |
| [B00352](#b00352) | `ONL_D1_YENI/replay/ONL_DENEY1_R2/cycle_path.csv` | 669408 | 3001 |
| [B00353](#b00353) | `ONL_D1_YENI/replay/ONL_DENEY1_R2/floquet_refined.csv` | 48029 | 1203 |
| [B00009](#b00009) | `ONL_D1_YENI/replay/ONL_DENEY1_R2/README.md` | 2320 | — |
| [B00354](#b00354) | `ONL_D1_YENI/replay/ONL_DENEY1_R2/sectors.csv` | 2334 | 9 |
| [B00127](#b00127) | `ONL_D1_YENI/replay/ONL_D1_R6/README.txt` | 892 | — |
| [B00128](#b00128) | `ONL_D1_YENI/replay/ONL_D1_R6/calc.py.replay.log` | 5240 | — |
| [B00368](#b00368) | `ONL_D1_YENI/replay/ONL_D1_R6/clock.csv` | 338 | 4 |
| [B00369](#b00369) | `ONL_D1_YENI/replay/ONL_D1_R6/coupled.csv` | 2350 | 20 |
| [B00223](#b00223) | `ONL_D1_YENI/replay/ONL_D1_R6/calc.py` | 3920 | — |
| [B00370](#b00370) | `ONL_D1_YENI/replay/ONL_D1_R6/phase.csv` | 731 | 11 |
| [B00128](#b00128) | `ONL_D1_YENI/replay/ONL_D1_R6/results.txt` | 5240 | — |
| [B00371](#b00371) | `ONL_D1_YENI/replay/ONL_D1_R6/adler.csv` | 404 | 7 |
| [B00514](#b00514) | `ONL_D1_YENI/replay/ONL_DENEY1_qft200/run.log` | 55 | — |
| [B00125](#b00125) | `ONL_D1_YENI/replay/ONL_DENEY1_qft200/exit.txt` | 2 | — |
| [B00324](#b00324) | `ONL_D1_YENI/replay/ONL_DENEY1_qft200/math100_QFT_map.csv` | 6428 | 100 |
| [B00325](#b00325) | `ONL_D1_YENI/replay/ONL_DENEY1_qft200/QFT200.csv` | 35380 | 200 |
| [B00514](#b00514) | `ONL_D1_YENI/replay/ONL_DENEY1_qft200/calculate.py.replay.log` | 55 | — |
| [B00215](#b00215) | `ONL_D1_YENI/replay/ONL_DENEY1_qft200/calculate.py` | 22120 | — |
| [B00521](#b00521) | `ONL_D1_YENI/replay/ONL_D1_R7/calc.py.replay.log` | 4604 | — |
| [B00372](#b00372) | `ONL_D1_YENI/replay/ONL_D1_R7/endpoint_check.csv` | 1616 | 24 |
| [B00373](#b00373) | `ONL_D1_YENI/replay/ONL_D1_R7/results.csv` | 3592 | 12 |
| [B00522](#b00522) | `ONL_D1_YENI/replay/ONL_D1_R7/check.py.replay.log` | 50 | — |
| [B00247](#b00247) | `ONL_D1_YENI/replay/ONL_D1_R7/calc.py` | 2399 | — |
| [B00248](#b00248) | `ONL_D1_YENI/replay/ONL_D1_R7/check.py` | 1381 | — |
| [B00365](#b00365) | `ONL_D1_YENI/replay/ONL_D1_R5/scenarios.csv` | 3354 | 12 |
| [B00366](#b00366) | `ONL_D1_YENI/replay/ONL_D1_R5/scales.csv` | 664 | 5 |
| [B00367](#b00367) | `ONL_D1_YENI/replay/ONL_D1_R5/coupled.csv` | 862 | 9 |
| [B00523](#b00523) | `ONL_D1_YENI/replay/ONL_D1_R5/calculate.py.replay.log` | 7351 | — |
| [B00222](#b00222) | `ONL_D1_YENI/replay/ONL_D1_R5/calculate.py` | 4094 | — |
| [B00114](#b00114) | `ONL_D1_YENI/replay/ONL_DENEY1_math100/run.log` | 4432 | — |
| [B00125](#b00125) | `ONL_D1_YENI/replay/ONL_DENEY1_math100/exit.txt` | 2 | — |
| [B00268](#b00268) | `ONL_D1_YENI/replay/ONL_DENEY1_math100/results.json` | 17950 | — |
| [B00301](#b00301) | `ONL_D1_YENI/replay/ONL_DENEY1_math100/results.csv` | 8418 | 100 |
| [B00114](#b00114) | `ONL_D1_YENI/replay/ONL_DENEY1_math100/check.py.replay.log` | 4432 | — |
| [B00196](#b00196) | `ONL_D1_YENI/replay/ONL_DENEY1_math100/check.py` | 14836 | — |
| [B00355](#b00355) | `ONL_D1_YENI/replay/ONL_DENEY1_R3/ONL_pole_precision.csv` | 502 | 8 |
| [B00356](#b00356) | `ONL_D1_YENI/replay/ONL_DENEY1_R3/propagator_EFT.csv` | 641 | 6 |
| [B00357](#b00357) | `ONL_D1_YENI/replay/ONL_DENEY1_R3/auxiliary.csv` | 2867 | 36 |
| [B00358](#b00358) | `ONL_D1_YENI/replay/ONL_DENEY1_R3/adaptive_order.csv` | 1010 | 14 |
| [B00359](#b00359) | `ONL_D1_YENI/replay/ONL_DENEY1_R3/cycle_NEC.csv` | 308 | 4 |
| [B00360](#b00360) | `ONL_D1_YENI/replay/ONL_DENEY1_R3/spectral_dimension.csv` | 582 | 30 |
| [B00361](#b00361) | `ONL_D1_YENI/replay/ONL_DENEY1_R3/poles.csv` | 460 | 6 |
| [B00362](#b00362) | `ONL_D1_YENI/replay/ONL_DENEY1_R3/vacuum.csv` | 817 | 14 |
| [B00284](#b00284) | `ONL_D1_YENI/replay/ONL_DENEY1_R3/summary.json` | 515 | — |
| [B00363](#b00363) | `ONL_D1_YENI/replay/ONL_DENEY1_R3/conformal_xi.csv` | 98 | 7 |
| [B00221](#b00221) | `ONL_D1_YENI/replay/ONL_DENEY1_R3/test.py` | 6431 | — |
| [B00364](#b00364) | `ONL_D1_YENI/replay/ONL_DENEY1_R3/selfconsistent_GR.csv` | 1950 | 11 |
| [B00524](#b00524) | `ONL_D1_YENI/replay/ONL_DENEY1_R3/test.py.replay.log` | 10014 | — |
| [B00010](#b00010) | `ONL_D1_YENI/replay/ONL_DENEY1_R3/README.md` | 793 | — |
| [B00473](#b00473) | `ONL_D1_YENI/replay/ONL_DENEY1/semiclassical_finite.csv` | 1858 | 9 |
| [B00512](#b00512) | `ONL_D1_YENI/replay/ONL_DENEY1/experiment.log` | 9105 | — |
| [B00331](#b00331) | `ONL_D1_YENI/replay/ONL_DENEY1/dimension.csv` | 939 | 30 |
| [B00114](#b00114) | `ONL_D1_YENI/replay/ONL_DENEY1/math100/run.log` | 4432 | — |
| [B00125](#b00125) | `ONL_D1_YENI/replay/ONL_DENEY1/math100/exit.txt` | 2 | — |
| [B00268](#b00268) | `ONL_D1_YENI/replay/ONL_DENEY1/math100/results.json` | 17950 | — |
| [B00301](#b00301) | `ONL_D1_YENI/replay/ONL_DENEY1/math100/results.csv` | 8418 | 100 |
| [B00196](#b00196) | `ONL_D1_YENI/replay/ONL_DENEY1/math100/check.py` | 14836 | — |
| [B00513](#b00513) | `ONL_D1_YENI/replay/ONL_DENEY1/gr200/run.log` | 3167 | — |
| [B00312](#b00312) | `ONL_D1_YENI/replay/ONL_DENEY1/gr200/math100_GR_map.csv` | 10221 | 100 |
| [B00125](#b00125) | `ONL_D1_YENI/replay/ONL_DENEY1/gr200/exit.txt` | 2 | — |
| [B00313](#b00313) | `ONL_D1_YENI/replay/ONL_DENEY1/gr200/GR200.csv` | 30855 | 200 |
| [B00208](#b00208) | `ONL_D1_YENI/replay/ONL_DENEY1/gr200/compute.py` | 19593 | — |
| [B00315](#b00315) | `ONL_D1_YENI/replay/ONL_DENEY1/gr200/speed.csv` | 1454 | 12 |
| [B00280](#b00280) | `ONL_D1_YENI/replay/ONL_DENEY1/gr200/audit.json` | 282 | — |
| [B00211](#b00211) | `ONL_D1_YENI/replay/ONL_DENEY1/gr200/audit.py` | 1332 | — |
| [B00512](#b00512) | `ONL_D1_YENI/replay/ONL_DENEY1/experiment.py.replay.log` | 9105 | — |
| [B00514](#b00514) | `ONL_D1_YENI/replay/ONL_DENEY1/qft200/run.log` | 55 | — |
| [B00125](#b00125) | `ONL_D1_YENI/replay/ONL_DENEY1/qft200/exit.txt` | 2 | — |
| [B00324](#b00324) | `ONL_D1_YENI/replay/ONL_DENEY1/qft200/math100_QFT_map.csv` | 6428 | 100 |
| [B00325](#b00325) | `ONL_D1_YENI/replay/ONL_DENEY1/qft200/QFT200.csv` | 35380 | 200 |
| [B00215](#b00215) | `ONL_D1_YENI/replay/ONL_DENEY1/qft200/calculate.py` | 22120 | — |
| [B00525](#b00525) | `ONL_D1_YENI/replay/ONL_DENEY1/combined.py.replay.log` | 6173 | — |
| [B00332](#b00332) | `ONL_D1_YENI/replay/ONL_DENEY1/cosmology.csv` | 1337 | 6 |
| [B00126](#b00126) | `ONL_D1_YENI/replay/ONL_DENEY1/README.txt` | 2800 | — |
| [B00515](#b00515) | `ONL_D1_YENI/replay/ONL_DENEY1/combined.log` | 6170 | — |
| [B00333](#b00333) | `ONL_D1_YENI/replay/ONL_DENEY1/dual_gear.csv` | 2342 | 20 |
| [B00334](#b00334) | `ONL_D1_YENI/replay/ONL_DENEY1/scalar_GR.csv` | 1171 | 8 |
| [B00335](#b00335) | `ONL_D1_YENI/replay/ONL_DENEY1/vacuum_thresholds.csv` | 309 | 3 |
| [B00217](#b00217) | `ONL_D1_YENI/replay/ONL_DENEY1/combined.py` | 3352 | — |
| [B00336](#b00336) | `ONL_D1_YENI/replay/ONL_DENEY1/clocks.csv` | 276 | 4 |
| [B00337](#b00337) | `ONL_D1_YENI/replay/ONL_DENEY1/quantum_exchange.csv` | 1324 | 8 |
| [B00338](#b00338) | `ONL_D1_YENI/replay/ONL_DENEY1/cosmology_profiles.csv` | 2496 | 30 |
| [B00339](#b00339) | `ONL_D1_YENI/replay/ONL_DENEY1/inventory500.csv` | 79545 | 500 |
| [B00282](#b00282) | `ONL_D1_YENI/replay/ONL_DENEY1/summary.json` | 54066 | — |
| [B00340](#b00340) | `ONL_D1_YENI/replay/ONL_DENEY1/dynamic_5D.csv` | 881 | 6 |
| [B00218](#b00218) | `ONL_D1_YENI/replay/ONL_DENEY1/experiment.py` | 7984 | — |
| [B00341](#b00341) | `ONL_D1_YENI/replay/ONL_DENEY1/quantum_trajectories.csv` | 12119 | 168 |
| [B00377](#b00377) | `ONL_D1_YENI/replay/ONL_D1_R10/three_level.csv` | 1200 | 9 |
| [B00378](#b00378) | `ONL_D1_YENI/replay/ONL_D1_R10/matching.csv` | 882 | 16 |
| [B00379](#b00379) | `ONL_D1_YENI/replay/ONL_D1_R10/loop.csv` | 2666 | 36 |
| [B00380](#b00380) | `ONL_D1_YENI/replay/ONL_D1_R10/trace.csv` | 405 | 7 |
| [B00381](#b00381) | `ONL_D1_YENI/replay/ONL_D1_R10/barrier.csv` | 2271 | 21 |
| [B00227](#b00227) | `ONL_D1_YENI/replay/ONL_D1_R10/test.py` | 3227 | — |
| [B00526](#b00526) | `ONL_D1_YENI/replay/ONL_D1_R10/test.py.replay.log` | 1731 | — |
| [B00011](#b00011) | `ONL_D1_YENI/replay/ONL_D1_R10/README.md` | 1441 | — |
| [B00513](#b00513) | `ONL_D1_YENI/replay/ONL_DENEY1_gr200/run.log` | 3167 | — |
| [B00527](#b00527) | `ONL_D1_YENI/replay/ONL_DENEY1_gr200/compute.py.replay.log` | 2900 | — |
| [B00312](#b00312) | `ONL_D1_YENI/replay/ONL_DENEY1_gr200/math100_GR_map.csv` | 10221 | 100 |
| [B00125](#b00125) | `ONL_D1_YENI/replay/ONL_DENEY1_gr200/exit.txt` | 2 | — |
| [B00528](#b00528) | `ONL_D1_YENI/replay/ONL_DENEY1_gr200/audit.py.replay.log` | 267 | — |
| [B00313](#b00313) | `ONL_D1_YENI/replay/ONL_DENEY1_gr200/GR200.csv` | 30855 | 200 |
| [B00208](#b00208) | `ONL_D1_YENI/replay/ONL_DENEY1_gr200/compute.py` | 19593 | — |
| [B00315](#b00315) | `ONL_D1_YENI/replay/ONL_DENEY1_gr200/speed.csv` | 1454 | 12 |
| [B00280](#b00280) | `ONL_D1_YENI/replay/ONL_DENEY1_gr200/audit.json` | 282 | — |
| [B00211](#b00211) | `ONL_D1_YENI/replay/ONL_DENEY1_gr200/audit.py` | 1332 | — |
| [B00375](#b00375) | `ONL_D1_YENI/replay/ONL_D1_R9/collision.csv` | 2484 | 24 |
| [B00374](#b00374) | `ONL_D1_YENI/replay/ONL_D1_R9/auxiliary_mass.csv` | 81828 | 324 |
| [B00129](#b00129) | `ONL_D1_YENI/replay/ONL_D1_R9/README.txt` | 940 | — |
| [B00376](#b00376) | `ONL_D1_YENI/replay/ONL_D1_R9/graviton.csv` | 3028 | 27 |
| [B00226](#b00226) | `ONL_D1_YENI/replay/ONL_D1_R9/test.py` | 3754 | — |
| [B00529](#b00529) | `ONL_D1_YENI/replay/ONL_D1_R9/test.py.replay.log` | 7149 | — |
| [B00474](#b00474) | `ONL_D1_YENI/phase_reassessment.csv` | 717 | 11 |
| [B00475](#b00475) | `ONL_D1_YENI/one_way.csv` | 850 | 15 |
| [B00476](#b00476) | `ONL_D1_YENI/spectral_precision.csv` | 9142 | 108 |
| [B00477](#b00477) | `ONL_D1_YENI/barrier_jet.csv` | 1084 | 21 |
| [B00478](#b00478) | `ONL_D1_YENI/Wilson_multimode.csv` | 2837 | 64 |
| [B00249](#b00249) | `ONL_D1_YENI/run.py` | 14238 | — |
| [B00479](#b00479) | `ONL_D1_YENI/loop_jet.csv` | 3391 | 36 |
| [B00530](#b00530) | `ONL_D1_YENI/extra.log` | 368 | — |
| [B00250](#b00250) | `ONL_D1_YENI/replay.py` | 1899 | — |
| [B00219](#b00219) | `ONL_D1_YENI/inputs/ONL_DENEY1_R2/extended.py` | 5178 | — |
| [B00342](#b00342) | `ONL_D1_YENI/inputs/ONL_DENEY1_R2/limits.csv` | 791 | 6 |
| [B00516](#b00516) | `ONL_D1_YENI/inputs/ONL_DENEY1_R2/run.log` | 8655 | — |
| [B00343](#b00343) | `ONL_D1_YENI/inputs/ONL_DENEY1_R2/dimension.csv` | 2104 | 39 |
| [B00514](#b00514) | `ONL_D1_YENI/inputs/ONL_DENEY1_R2/regression/qft/run.log` | 55 | — |
| [B00125](#b00125) | `ONL_D1_YENI/inputs/ONL_DENEY1_R2/regression/qft/exit.txt` | 2 | — |
| [B00325](#b00325) | `ONL_D1_YENI/inputs/ONL_DENEY1_R2/regression/qft/QFT200.csv` | 35380 | 200 |
| [B00215](#b00215) | `ONL_D1_YENI/inputs/ONL_DENEY1_R2/regression/qft/calculate.py` | 22120 | — |
| [B00114](#b00114) | `ONL_D1_YENI/inputs/ONL_DENEY1_R2/regression/math/run.log` | 4432 | — |
| [B00125](#b00125) | `ONL_D1_YENI/inputs/ONL_DENEY1_R2/regression/math/exit.txt` | 2 | — |
| [B00268](#b00268) | `ONL_D1_YENI/inputs/ONL_DENEY1_R2/regression/math/results.json` | 17950 | — |
| [B00301](#b00301) | `ONL_D1_YENI/inputs/ONL_DENEY1_R2/regression/math/results.csv` | 8418 | 100 |
| [B00196](#b00196) | `ONL_D1_YENI/inputs/ONL_DENEY1_R2/regression/math/check.py` | 14836 | — |
| [B00513](#b00513) | `ONL_D1_YENI/inputs/ONL_DENEY1_R2/regression/gr/run.log` | 3167 | — |
| [B00125](#b00125) | `ONL_D1_YENI/inputs/ONL_DENEY1_R2/regression/gr/exit.txt` | 2 | — |
| [B00313](#b00313) | `ONL_D1_YENI/inputs/ONL_DENEY1_R2/regression/gr/GR200.csv` | 30855 | 200 |
| [B00208](#b00208) | `ONL_D1_YENI/inputs/ONL_DENEY1_R2/regression/gr/compute.py` | 19593 | — |
| [B00315](#b00315) | `ONL_D1_YENI/inputs/ONL_DENEY1_R2/regression/gr/speed.csv` | 1454 | 12 |
| [B00280](#b00280) | `ONL_D1_YENI/inputs/ONL_DENEY1_R2/regression/gr/audit.json` | 282 | — |
| [B00211](#b00211) | `ONL_D1_YENI/inputs/ONL_DENEY1_R2/regression/gr/audit.py` | 1332 | — |
| [B00517](#b00517) | `ONL_D1_YENI/inputs/ONL_DENEY1_R2/extended.log` | 4850 | — |
| [B00344](#b00344) | `ONL_D1_YENI/inputs/ONL_DENEY1_R2/uncertain_sources.csv` | 6262 | 96 |
| [B00345](#b00345) | `ONL_D1_YENI/inputs/ONL_DENEY1_R2/floquet.csv` | 55485 | 243 |
| [B00346](#b00346) | `ONL_D1_YENI/inputs/ONL_DENEY1_R2/dual_gear.csv` | 934 | 9 |
| [B00347](#b00347) | `ONL_D1_YENI/inputs/ONL_DENEY1_R2/adaptive.csv` | 1071 | 9 |
| [B00220](#b00220) | `ONL_D1_YENI/inputs/ONL_DENEY1_R2/compute.py` | 6498 | — |
| [B00348](#b00348) | `ONL_D1_YENI/inputs/ONL_DENEY1_R2/alpha_scale.csv` | 1502 | 15 |
| [B00349](#b00349) | `ONL_D1_YENI/inputs/ONL_DENEY1_R2/quartic_qft.csv` | 8365 | 81 |
| [B00350](#b00350) | `ONL_D1_YENI/inputs/ONL_DENEY1_R2/inventory500.csv` | 129556 | 500 |
| [B00283](#b00283) | `ONL_D1_YENI/inputs/ONL_DENEY1_R2/summary.json` | 2274 | — |
| [B00351](#b00351) | `ONL_D1_YENI/inputs/ONL_DENEY1_R2/repeated_cycles.csv` | 3594 | 30 |
| [B00352](#b00352) | `ONL_D1_YENI/inputs/ONL_DENEY1_R2/cycle_path.csv` | 669408 | 3001 |
| [B00353](#b00353) | `ONL_D1_YENI/inputs/ONL_DENEY1_R2/floquet_refined.csv` | 48029 | 1203 |
| [B00009](#b00009) | `ONL_D1_YENI/inputs/ONL_DENEY1_R2/README.md` | 2320 | — |
| [B00354](#b00354) | `ONL_D1_YENI/inputs/ONL_DENEY1_R2/sectors.csv` | 2334 | 9 |
| [B00127](#b00127) | `ONL_D1_YENI/inputs/ONL_D1_R6/README.txt` | 892 | — |
| [B00368](#b00368) | `ONL_D1_YENI/inputs/ONL_D1_R6/clock.csv` | 338 | 4 |
| [B00369](#b00369) | `ONL_D1_YENI/inputs/ONL_D1_R6/coupled.csv` | 2350 | 20 |
| [B00223](#b00223) | `ONL_D1_YENI/inputs/ONL_D1_R6/calc.py` | 3920 | — |
| [B00370](#b00370) | `ONL_D1_YENI/inputs/ONL_D1_R6/phase.csv` | 731 | 11 |
| [B00128](#b00128) | `ONL_D1_YENI/inputs/ONL_D1_R6/results.txt` | 5240 | — |
| [B00371](#b00371) | `ONL_D1_YENI/inputs/ONL_D1_R6/adler.csv` | 404 | 7 |
| [B00372](#b00372) | `ONL_D1_YENI/inputs/ONL_D1_R7/endpoint_check.csv` | 1616 | 24 |
| [B00373](#b00373) | `ONL_D1_YENI/inputs/ONL_D1_R7/results.csv` | 3592 | 12 |
| [B00224](#b00224) | `ONL_D1_YENI/inputs/ONL_D1_R7/calc.py` | 2380 | — |
| [B00225](#b00225) | `ONL_D1_YENI/inputs/ONL_D1_R7/check.py` | 1362 | — |
| [B00365](#b00365) | `ONL_D1_YENI/inputs/ONL_D1_R5/scenarios.csv` | 3354 | 12 |
| [B00366](#b00366) | `ONL_D1_YENI/inputs/ONL_D1_R5/scales.csv` | 664 | 5 |
| [B00367](#b00367) | `ONL_D1_YENI/inputs/ONL_D1_R5/coupled.csv` | 862 | 9 |
| [B00222](#b00222) | `ONL_D1_YENI/inputs/ONL_D1_R5/calculate.py` | 4094 | — |
| [B00355](#b00355) | `ONL_D1_YENI/inputs/ONL_DENEY1_R3/ONL_pole_precision.csv` | 502 | 8 |
| [B00356](#b00356) | `ONL_D1_YENI/inputs/ONL_DENEY1_R3/propagator_EFT.csv` | 641 | 6 |
| [B00357](#b00357) | `ONL_D1_YENI/inputs/ONL_DENEY1_R3/auxiliary.csv` | 2867 | 36 |
| [B00358](#b00358) | `ONL_D1_YENI/inputs/ONL_DENEY1_R3/adaptive_order.csv` | 1010 | 14 |
| [B00359](#b00359) | `ONL_D1_YENI/inputs/ONL_DENEY1_R3/cycle_NEC.csv` | 308 | 4 |
| [B00360](#b00360) | `ONL_D1_YENI/inputs/ONL_DENEY1_R3/spectral_dimension.csv` | 582 | 30 |
| [B00361](#b00361) | `ONL_D1_YENI/inputs/ONL_DENEY1_R3/poles.csv` | 460 | 6 |
| [B00362](#b00362) | `ONL_D1_YENI/inputs/ONL_DENEY1_R3/vacuum.csv` | 817 | 14 |
| [B00284](#b00284) | `ONL_D1_YENI/inputs/ONL_DENEY1_R3/summary.json` | 515 | — |
| [B00363](#b00363) | `ONL_D1_YENI/inputs/ONL_DENEY1_R3/conformal_xi.csv` | 98 | 7 |
| [B00221](#b00221) | `ONL_D1_YENI/inputs/ONL_DENEY1_R3/test.py` | 6431 | — |
| [B00364](#b00364) | `ONL_D1_YENI/inputs/ONL_DENEY1_R3/selfconsistent_GR.csv` | 1950 | 11 |
| [B00010](#b00010) | `ONL_D1_YENI/inputs/ONL_DENEY1_R3/README.md` | 793 | — |
| [B00330](#b00330) | `ONL_D1_YENI/inputs/ONL_DENEY1/semiclassical_finite.csv` | 1855 | 9 |
| [B00512](#b00512) | `ONL_D1_YENI/inputs/ONL_DENEY1/experiment.log` | 9105 | — |
| [B00331](#b00331) | `ONL_D1_YENI/inputs/ONL_DENEY1/dimension.csv` | 939 | 30 |
| [B00114](#b00114) | `ONL_D1_YENI/inputs/ONL_DENEY1/math100/run.log` | 4432 | — |
| [B00125](#b00125) | `ONL_D1_YENI/inputs/ONL_DENEY1/math100/exit.txt` | 2 | — |
| [B00268](#b00268) | `ONL_D1_YENI/inputs/ONL_DENEY1/math100/results.json` | 17950 | — |
| [B00301](#b00301) | `ONL_D1_YENI/inputs/ONL_DENEY1/math100/results.csv` | 8418 | 100 |
| [B00196](#b00196) | `ONL_D1_YENI/inputs/ONL_DENEY1/math100/check.py` | 14836 | — |
| [B00513](#b00513) | `ONL_D1_YENI/inputs/ONL_DENEY1/gr200/run.log` | 3167 | — |
| [B00312](#b00312) | `ONL_D1_YENI/inputs/ONL_DENEY1/gr200/math100_GR_map.csv` | 10221 | 100 |
| [B00125](#b00125) | `ONL_D1_YENI/inputs/ONL_DENEY1/gr200/exit.txt` | 2 | — |
| [B00313](#b00313) | `ONL_D1_YENI/inputs/ONL_DENEY1/gr200/GR200.csv` | 30855 | 200 |
| [B00208](#b00208) | `ONL_D1_YENI/inputs/ONL_DENEY1/gr200/compute.py` | 19593 | — |
| [B00315](#b00315) | `ONL_D1_YENI/inputs/ONL_DENEY1/gr200/speed.csv` | 1454 | 12 |
| [B00280](#b00280) | `ONL_D1_YENI/inputs/ONL_DENEY1/gr200/audit.json` | 282 | — |
| [B00211](#b00211) | `ONL_D1_YENI/inputs/ONL_DENEY1/gr200/audit.py` | 1332 | — |
| [B00514](#b00514) | `ONL_D1_YENI/inputs/ONL_DENEY1/qft200/run.log` | 55 | — |
| [B00125](#b00125) | `ONL_D1_YENI/inputs/ONL_DENEY1/qft200/exit.txt` | 2 | — |
| [B00324](#b00324) | `ONL_D1_YENI/inputs/ONL_DENEY1/qft200/math100_QFT_map.csv` | 6428 | 100 |
| [B00325](#b00325) | `ONL_D1_YENI/inputs/ONL_DENEY1/qft200/QFT200.csv` | 35380 | 200 |
| [B00215](#b00215) | `ONL_D1_YENI/inputs/ONL_DENEY1/qft200/calculate.py` | 22120 | — |
| [B00332](#b00332) | `ONL_D1_YENI/inputs/ONL_DENEY1/cosmology.csv` | 1337 | 6 |
| [B00126](#b00126) | `ONL_D1_YENI/inputs/ONL_DENEY1/README.txt` | 2800 | — |
| [B00515](#b00515) | `ONL_D1_YENI/inputs/ONL_DENEY1/combined.log` | 6170 | — |
| [B00333](#b00333) | `ONL_D1_YENI/inputs/ONL_DENEY1/dual_gear.csv` | 2342 | 20 |
| [B00334](#b00334) | `ONL_D1_YENI/inputs/ONL_DENEY1/scalar_GR.csv` | 1171 | 8 |
| [B00335](#b00335) | `ONL_D1_YENI/inputs/ONL_DENEY1/vacuum_thresholds.csv` | 309 | 3 |
| [B00217](#b00217) | `ONL_D1_YENI/inputs/ONL_DENEY1/combined.py` | 3352 | — |
| [B00336](#b00336) | `ONL_D1_YENI/inputs/ONL_DENEY1/clocks.csv` | 276 | 4 |
| [B00337](#b00337) | `ONL_D1_YENI/inputs/ONL_DENEY1/quantum_exchange.csv` | 1324 | 8 |
| [B00338](#b00338) | `ONL_D1_YENI/inputs/ONL_DENEY1/cosmology_profiles.csv` | 2496 | 30 |
| [B00339](#b00339) | `ONL_D1_YENI/inputs/ONL_DENEY1/inventory500.csv` | 79545 | 500 |
| [B00282](#b00282) | `ONL_D1_YENI/inputs/ONL_DENEY1/summary.json` | 54066 | — |
| [B00340](#b00340) | `ONL_D1_YENI/inputs/ONL_DENEY1/dynamic_5D.csv` | 881 | 6 |
| [B00218](#b00218) | `ONL_D1_YENI/inputs/ONL_DENEY1/experiment.py` | 7984 | — |
| [B00341](#b00341) | `ONL_D1_YENI/inputs/ONL_DENEY1/quantum_trajectories.csv` | 12119 | 168 |
| [B00377](#b00377) | `ONL_D1_YENI/inputs/ONL_D1_R10/three_level.csv` | 1200 | 9 |
| [B00378](#b00378) | `ONL_D1_YENI/inputs/ONL_D1_R10/matching.csv` | 882 | 16 |
| [B00379](#b00379) | `ONL_D1_YENI/inputs/ONL_D1_R10/loop.csv` | 2666 | 36 |
| [B00380](#b00380) | `ONL_D1_YENI/inputs/ONL_D1_R10/trace.csv` | 405 | 7 |
| [B00381](#b00381) | `ONL_D1_YENI/inputs/ONL_D1_R10/barrier.csv` | 2271 | 21 |
| [B00227](#b00227) | `ONL_D1_YENI/inputs/ONL_D1_R10/test.py` | 3227 | — |
| [B00011](#b00011) | `ONL_D1_YENI/inputs/ONL_D1_R10/README.md` | 1441 | — |
| [B00375](#b00375) | `ONL_D1_YENI/inputs/ONL_D1_R9/collision.csv` | 2484 | 24 |
| [B00374](#b00374) | `ONL_D1_YENI/inputs/ONL_D1_R9/auxiliary_mass.csv` | 81828 | 324 |
| [B00129](#b00129) | `ONL_D1_YENI/inputs/ONL_D1_R9/README.txt` | 940 | — |
| [B00376](#b00376) | `ONL_D1_YENI/inputs/ONL_D1_R9/graviton.csv` | 3028 | 27 |
| [B00226](#b00226) | `ONL_D1_YENI/inputs/ONL_D1_R9/test.py` | 3754 | — |
| [B00480](#b00480) | `ONL_D1_YENI/infinite_schur.csv` | 2728 | 48 |
| [B00020](#b00020) | `ONL_D1_YENI/ONL_R9_reference.md` | 8483 | — |
| [B00481](#b00481) | `ONL_D1_YENI/checks.csv` | 70108 | 1294 |
| [B00482](#b00482) | `ONL_D1_YENI/structure_checks.csv` | 435 | 8 |
| [B00483](#b00483) | `ONL_D1_YENI/heat_kernel.csv` | 537 | 30 |
| [B00484](#b00484) | `ONL_D1_YENI/cycle_reassessment.csv` | 1638 | 12 |
| [B00485](#b00485) | `ONL_D1_YENI/inventory500.csv` | 47569 | 500 |
| [B00486](#b00486) | `ONL_D1_YENI/stochastic_energy.csv` | 447 | 5 |
| [B00292](#b00292) | `ONL_D1_YENI/summary.json` | 928 | — |
| [B00487](#b00487) | `ONL_D1_YENI/all_checks.csv` | 94619 | 1558 |
| [B00488](#b00488) | `ONL_D1_YENI/dynamic_source.csv` | 19671 | 144 |
| [B00293](#b00293) | `ONL_D1_YENI/replay_summary.json` | 9178 | — |
| [B00489](#b00489) | `ONL_D1_YENI/extra_checks.csv` | 16505 | 264 |
| [B00490](#b00490) | `ONL_D1_YENI/vacuum_recheck.csv` | 1804 | 14 |
| [B00491](#b00491) | `ONL_D1_YENI/relativistic_recheck.csv` | 1444 | 24 |
| [B00021](#b00021) | `ONL_D1_YENI/README.md` | 6927 | — |
| [B00492](#b00492) | `ONL_D1_YENI/positive_spectral_completion.csv` | 17387 | 108 |

Yöntem ve sınırlamalar: [B00021](#b00021) `ONL_D1_YENI/README.md`

#### D1-L — Deney 1: literatür ve kozmolojik sabit kapanışı

`ONL_DENEY1_LITERATUR_BIRLESIK_DENETIM.zip`

| İçerik | Dosya yolu | Bayt | CSV veri satırı* |
|---|---|---:|---:|
| [B00493](#b00493) | `ONL_D1_LITERATUR/loop_scales.csv` | 534 | 6 |
| [B00494](#b00494) | `ONL_D1_LITERATUR/cutoff.csv` | 549 | 15 |
| [B00020](#b00020) | `ONL_D1_LITERATUR/old_R9_reference.md` | 8483 | — |
| [B00021](#b00021) | `ONL_D1_LITERATUR/old_D1_reference.md` | 6927 | — |
| [B00495](#b00495) | `ONL_D1_LITERATUR/FLRW_flux.csv` | 4274 | 32 |
| [B00251](#b00251) | `ONL_D1_LITERATUR/run.py` | 5998 | — |
| [B00496](#b00496) | `ONL_D1_LITERATUR/moving_mean.csv` | 1060 | 20 |
| [B00497](#b00497) | `ONL_D1_LITERATUR/phase_history.csv` | 728 | 12 |
| [B00498](#b00498) | `ONL_D1_LITERATUR/checks.csv` | 10346 | 195 |
| [B00499](#b00499) | `ONL_D1_LITERATUR/filter.csv` | 602 | 12 |
| [B00294](#b00294) | `ONL_D1_LITERATUR/summary.json` | 428 | — |
| [B00500](#b00500) | `ONL_D1_LITERATUR/projection.csv` | 239 | 25 |
| [B00022](#b00022) | `ONL_D1_LITERATUR/README.md` | 4749 | — |

Yöntem ve sınırlamalar: [B00022](#b00022) `ONL_D1_LITERATUR/README.md`

#### Q01 — Bağlantılı QEC: son sayısal denetim

`QEC_SON_SAYISAL_DENETIM.zip`

| İçerik | Dosya yolu | Bayt | CSV veri satırı* |
|---|---|---:|---:|
| [B00252](#b00252) | `qec_son_denetim/genel_kod.py` | 2435 | — |
| [B00295](#b00295) | `qec_son_denetim/onl_okuma_sonuclari.json` | 2676 | — |
| [B00253](#b00253) | `qec_son_denetim/kod17_sinir.py` | 1448 | — |
| [B00254](#b00254) | `qec_son_denetim/denetim.py` | 4068 | — |
| [B00296](#b00296) | `qec_son_denetim/sonuclar.json` | 7117 | — |
| [B00297](#b00297) | `qec_son_denetim/genel_kod_sonuclari.json` | 4792 | — |
| [B00298](#b00298) | `qec_son_denetim/kod17_sinir_sonuclari.json` | 11768 | — |
| [B00255](#b00255) | `qec_son_denetim/onl_okuma.py` | 1972 | — |

#### Q02 — Bağlantılı QEC: kod, gürültü, flag taraması

`QEC_KOD_GURULTU_FLAG_BIRLESIK_HESAPLAR.zip`

| İçerik | Dosya yolu | Bayt | CSV veri satırı* |
|---|---|---:|---:|
| [B00256](#b00256) | `qec_kod_tarama/circuit_scan.py` | 4189 | — |
| [B00257](#b00257) | `qec_kod_tarama/flag_scan.py` | 3341 | — |
| [B00258](#b00258) | `qec_kod_tarama/ideal_scan.py` | 5666 | — |
| [B00259](#b00259) | `qec_kod_tarama/robust_scan.py` | 2923 | — |
| [B00260](#b00260) | `qec_kod_tarama/single_fault.py` | 2024 | — |
| [B00261](#b00261) | `qec_kod_tarama/ust_field.py` | 2121 | — |
| [B00501](#b00501) | `qec_kod_tarama/bayes.csv` | 1816 | 18 |
| [B00502](#b00502) | `qec_kod_tarama/circuit.csv` | 8132 | 81 |
| [B00503](#b00503) | `qec_kod_tarama/flag.csv` | 5605 | 56 |
| [B00504](#b00504) | `qec_kod_tarama/ideal.csv` | 43279 | 336 |
| [B00505](#b00505) | `qec_kod_tarama/readout.csv` | 4927 | 40 |
| [B00506](#b00506) | `qec_kod_tarama/readout_correlation.csv` | 570 | 8 |
| [B00507](#b00507) | `qec_kod_tarama/robust.csv` | 1268 | 12 |
| [B00508](#b00508) | `qec_kod_tarama/single_fault.csv` | 558 | 11 |
| [B00509](#b00509) | `qec_kod_tarama/ust_field.csv` | 14965 | 96 |
| [B00023](#b00023) | `qec_kod_tarama/README.md` | 4413 | — |

Yöntem ve sınırlamalar: [B00023](#b00023) `qec_kod_tarama/README.md`

* CSV satırları Python CSV ayrıştırıcısı ile başlık hariç sayılmıştır, benzersiz bilimsel deney sayısı değildir.

### 5.3. Ek kaynaklar, yayınlar, eski proje metinleri ve yerel dosyalar

| İçerik | Tür | Yol | Bayt |
|---|---|---|---:|
| [B00495](#b00495) | mounted-loose | `ONL_D1_LITERATUR/FLRW_flux.csv` | 4274 |
| [B00022](#b00022) | mounted-loose | `ONL_D1_LITERATUR/README.md` | 4749 |
| [B00498](#b00498) | mounted-loose | `ONL_D1_LITERATUR/checks.csv` | 10346 |
| [B00494](#b00494) | mounted-loose | `ONL_D1_LITERATUR/cutoff.csv` | 549 |
| [B00499](#b00499) | mounted-loose | `ONL_D1_LITERATUR/filter.csv` | 602 |
| [B00493](#b00493) | mounted-loose | `ONL_D1_LITERATUR/loop_scales.csv` | 534 |
| [B00496](#b00496) | mounted-loose | `ONL_D1_LITERATUR/moving_mean.csv` | 1060 |
| [B00021](#b00021) | mounted-loose | `ONL_D1_LITERATUR/old_D1_reference.md` | 6927 |
| [B00020](#b00020) | mounted-loose | `ONL_D1_LITERATUR/old_R9_reference.md` | 8483 |
| [B00497](#b00497) | mounted-loose | `ONL_D1_LITERATUR/phase_history.csv` | 728 |
| [B00500](#b00500) | mounted-loose | `ONL_D1_LITERATUR/projection.csv` | 239 |
| [B00011](#b00011) | mounted-loose | `ONL_D1_R10/README.md` | 1441 |
| [B00381](#b00381) | mounted-loose | `ONL_D1_R10/barrier.csv` | 2271 |
| [B00379](#b00379) | mounted-loose | `ONL_D1_R10/loop.csv` | 2666 |
| [B00378](#b00378) | mounted-loose | `ONL_D1_R10/matching.csv` | 882 |
| [B00377](#b00377) | mounted-loose | `ONL_D1_R10/three_level.csv` | 1200 |
| [B00380](#b00380) | mounted-loose | `ONL_D1_R10/trace.csv` | 405 |
| [B00367](#b00367) | mounted-loose | `ONL_D1_R5/coupled.csv` | 862 |
| [B00366](#b00366) | mounted-loose | `ONL_D1_R5/scales.csv` | 664 |
| [B00365](#b00365) | mounted-loose | `ONL_D1_R5/scenarios.csv` | 3354 |
| [B00371](#b00371) | mounted-loose | `ONL_D1_R6/adler.csv` | 404 |
| [B00368](#b00368) | mounted-loose | `ONL_D1_R6/clock.csv` | 338 |
| [B00369](#b00369) | mounted-loose | `ONL_D1_R6/coupled.csv` | 2350 |
| [B00370](#b00370) | mounted-loose | `ONL_D1_R6/phase.csv` | 731 |
| [B00372](#b00372) | mounted-loose | `ONL_D1_R7/endpoint_check.csv` | 1616 |
| [B00373](#b00373) | mounted-loose | `ONL_D1_R7/results.csv` | 3592 |
| [B00374](#b00374) | mounted-loose | `ONL_D1_R9/auxiliary_mass.csv` | 81828 |
| [B00375](#b00375) | mounted-loose | `ONL_D1_R9/collision.csv` | 2484 |
| [B00376](#b00376) | mounted-loose | `ONL_D1_R9/graviton.csv` | 3028 |
| [B00470](#b00470) | mounted-loose | `ONL_D1_YENI/Fock_GR_Galerkin.csv` | 2685 |
| [B00020](#b00020) | mounted-loose | `ONL_D1_YENI/ONL_R9_reference.md` | 8483 |
| [B00021](#b00021) | mounted-loose | `ONL_D1_YENI/README.md` | 6927 |
| [B00487](#b00487) | mounted-loose | `ONL_D1_YENI/all_checks.csv` | 94619 |
| [B00484](#b00484) | mounted-loose | `ONL_D1_YENI/cycle_reassessment.csv` | 1638 |
| [B00246](#b00246) | mounted-loose | `ONL_D1_YENI/extra.py` | 5464 |
| [B00489](#b00489) | mounted-loose | `ONL_D1_YENI/extra_checks.csv` | 16505 |
| [B00483](#b00483) | mounted-loose | `ONL_D1_YENI/heat_kernel.csv` | 537 |
| [B00480](#b00480) | mounted-loose | `ONL_D1_YENI/infinite_schur.csv` | 2728 |
| [B00485](#b00485) | mounted-loose | `ONL_D1_YENI/inventory500.csv` | 47569 |
| [B00469](#b00469) | mounted-loose | `ONL_D1_YENI/mass_time_scaling.csv` | 683 |
| [B00475](#b00475) | mounted-loose | `ONL_D1_YENI/one_way.csv` | 850 |
| [B00492](#b00492) | mounted-loose | `ONL_D1_YENI/positive_spectral_completion.csv` | 17387 |
| [B00491](#b00491) | mounted-loose | `ONL_D1_YENI/relativistic_recheck.csv` | 1444 |
| [B00249](#b00249) | mounted-loose | `ONL_D1_YENI/run.py` | 14238 |
| [B00476](#b00476) | mounted-loose | `ONL_D1_YENI/spectral_precision.csv` | 9142 |
| [B00486](#b00486) | mounted-loose | `ONL_D1_YENI/stochastic_energy.csv` | 447 |
| [B00490](#b00490) | mounted-loose | `ONL_D1_YENI/vacuum_recheck.csv` | 1804 |
| [B00012](#b00012) | mounted-loose | `ONL_D2_R1/README.md` | 3401 |
| [B00389](#b00389) | mounted-loose | `ONL_D2_R1/curvature.csv` | 408 |
| [B00387](#b00387) | mounted-loose | `ONL_D2_R1/inventory500.csv` | 132245 |
| [B00388](#b00388) | mounted-loose | `ONL_D2_R1/precision.csv` | 592 |
| [B00229](#b00229) | mounted-loose | `ONL_D2_R1/run.py` | 14332 |
| [B00385](#b00385) | mounted-loose | `ONL_D2_R1/scattering.csv` | 1046 |
| [B00384](#b00384) | mounted-loose | `ONL_D2_R1/spectrum.csv` | 6357 |
| [B00386](#b00386) | mounted-loose | `ONL_D2_R1/tests.csv` | 23297 |
| [B00013](#b00013) | mounted-loose | `ONL_D2_R2/README.md` | 2400 |
| [B00387](#b00387) | mounted-loose | `ONL_D2_R2/baseline_inventory.csv` | 132245 |
| [B00390](#b00390) | mounted-loose | `ONL_D2_R2/coherence.csv` | 2488 |
| [B00395](#b00395) | mounted-loose | `ONL_D2_R2/curvature.csv` | 592 |
| [B00394](#b00394) | mounted-loose | `ONL_D2_R2/inventory500.csv` | 140514 |
| [B00392](#b00392) | mounted-loose | `ONL_D2_R2/scattering.csv` | 21460 |
| [B00391](#b00391) | mounted-loose | `ONL_D2_R2/spectrum.csv` | 27822 |
| [B00393](#b00393) | mounted-loose | `ONL_D2_R2/tests.csv` | 31082 |
| [B00014](#b00014) | mounted-loose | `ONL_D2_R3/README.md` | 7171 |
| [B00396](#b00396) | mounted-loose | `ONL_D2_R3/adaptive_projection.csv` | 1280 |
| [B00397](#b00397) | mounted-loose | `ONL_D2_R3/all_tests.csv` | 32245 |
| [B00398](#b00398) | mounted-loose | `ONL_D2_R3/combined_tests.csv` | 70640 |
| [B00399](#b00399) | mounted-loose | `ONL_D2_R3/common_limit.csv` | 3209 |
| [B00400](#b00400) | mounted-loose | `ONL_D2_R3/coupled_deterministic.csv` | 4407 |
| [B00401](#b00401) | mounted-loose | `ONL_D2_R3/coupled_stochastic.csv` | 2239 |
| [B00402](#b00402) | mounted-loose | `ONL_D2_R3/deterministic_convergence.csv` | 961 |
| [B00403](#b00403) | mounted-loose | `ONL_D2_R3/direction_integral.csv` | 1238 |
| [B00404](#b00404) | mounted-loose | `ONL_D2_R3/dynamic_dimension.csv` | 13028 |
| [B00405](#b00405) | mounted-loose | `ONL_D2_R3/dynamic_dimension_tests.csv` | 7235 |
| [B00406](#b00406) | mounted-loose | `ONL_D2_R3/dynamic_selection.csv` | 4440 |
| [B00407](#b00407) | mounted-loose | `ONL_D2_R3/fixed_source.csv` | 582 |
| [B00233](#b00233) | mounted-loose | `ONL_D2_R3/graph.py` | 3030 |
| [B00408](#b00408) | mounted-loose | `ONL_D2_R3/graph_coupled.csv` | 2399 |
| [B00409](#b00409) | mounted-loose | `ONL_D2_R3/graph_tests.csv` | 2083 |
| [B00410](#b00410) | mounted-loose | `ONL_D2_R3/infinite_adaptive.csv` | 2377 |
| [B00411](#b00411) | mounted-loose | `ONL_D2_R3/inventory500.csv` | 224472 |
| [B00394](#b00394) | mounted-loose | `ONL_D2_R3/inventory_R2.csv` | 140514 |
| [B00412](#b00412) | mounted-loose | `ONL_D2_R3/mixed_refinement.csv` | 292 |
| [B00413](#b00413) | mounted-loose | `ONL_D2_R3/moving_chart.csv` | 6490 |
| [B00414](#b00414) | mounted-loose | `ONL_D2_R3/multi_source.csv` | 1668 |
| [B00234](#b00234) | mounted-loose | `ONL_D2_R3/run.py` | 10826 |
| [B00263](#b00263) | mounted-loose | `ONL_D2_R3/run_all.sh` | 204 |
| [B00415](#b00415) | mounted-loose | `ONL_D2_R3/source_selection.csv` | 15928 |
| [B00416](#b00416) | mounted-loose | `ONL_D2_R3/stochastic_exact.csv` | 1869 |
| [B00417](#b00417) | mounted-loose | `ONL_D2_R3/stochastic_order.csv` | 224 |
| [B00287](#b00287) | mounted-loose | `ONL_D2_R3/summary_all.json` | 2012 |
| [B00418](#b00418) | mounted-loose | `ONL_D2_R3/tests.csv` | 23003 |
| [B00015](#b00015) | mounted-loose | `ONL_D2_R4/README.md` | 1491 |
| [B00422](#b00422) | mounted-loose | `ONL_D2_R4/checks.csv` | 6569 |
| [B00423](#b00423) | mounted-loose | `ONL_D2_R4/dynamics.csv` | 4422 |
| [B00419](#b00419) | mounted-loose | `ONL_D2_R4/geometry.csv` | 1574 |
| [B00424](#b00424) | mounted-loose | `ONL_D2_R4/infinite.csv` | 745 |
| [B00411](#b00411) | mounted-loose | `ONL_D2_R4/inventory_R3_reference.csv` | 224472 |
| [B00420](#b00420) | mounted-loose | `ONL_D2_R4/radial.csv` | 1810 |
| [B00421](#b00421) | mounted-loose | `ONL_D2_R4/spectrum.csv` | 3038 |
| [B00016](#b00016) | mounted-loose | `ONL_D2_R5/README.md` | 2482 |
| [B00428](#b00428) | mounted-loose | `ONL_D2_R5/checks.csv` | 13001 |
| [B00429](#b00429) | mounted-loose | `ONL_D2_R5/dynamics.csv` | 799 |
| [B00425](#b00425) | mounted-loose | `ONL_D2_R5/infinite_tail.csv` | 603 |
| [B00411](#b00411) | mounted-loose | `ONL_D2_R5/inventory_R3_reference.csv` | 224472 |
| [B00426](#b00426) | mounted-loose | `ONL_D2_R5/spectrum.csv` | 15996 |
| [B00427](#b00427) | mounted-loose | `ONL_D2_R5/star_spectrum.csv` | 2200 |
| [B00017](#b00017) | mounted-loose | `ONL_D2_R6/README.md` | 5786 |
| [B00442](#b00442) | mounted-loose | `ONL_D2_R6/all_checks.csv` | 37037 |
| [B00439](#b00439) | mounted-loose | `ONL_D2_R6/berry.csv` | 1718 |
| [B00436](#b00436) | mounted-loose | `ONL_D2_R6/checks.csv` | 28250 |
| [B00445](#b00445) | mounted-loose | `ONL_D2_R6/extra_checks.csv` | 4069 |
| [B00431](#b00431) | mounted-loose | `ONL_D2_R6/fock.csv` | 212 |
| [B00432](#b00432) | mounted-loose | `ONL_D2_R6/infinite_chain.csv` | 1244 |
| [B00433](#b00433) | mounted-loose | `ONL_D2_R6/inventory500_R6.csv` | 233124 |
| [B00411](#b00411) | mounted-loose | `ONL_D2_R6/inventory_R3_reference.csv` | 224472 |
| [B00448](#b00448) | mounted-loose | `ONL_D2_R6/joint.csv` | 6315 |
| [B00449](#b00449) | mounted-loose | `ONL_D2_R6/joint_checks.csv` | 4807 |
| [B00447](#b00447) | mounted-loose | `ONL_D2_R6/moments.csv` | 1174 |
| [B00443](#b00443) | mounted-loose | `ONL_D2_R6/multi_source.csv` | 1046 |
| [B00441](#b00441) | mounted-loose | `ONL_D2_R6/noncommuting_stochastic.csv` | 527 |
| [B00446](#b00446) | mounted-loose | `ONL_D2_R6/nonlinear.csv` | 1534 |
| [B00434](#b00434) | mounted-loose | `ONL_D2_R6/order.csv` | 879 |
| [B00435](#b00435) | mounted-loose | `ONL_D2_R6/projectors.csv` | 5863 |
| [B00440](#b00440) | mounted-loose | `ONL_D2_R6/pulse.csv` | 4788 |
| [B00444](#b00444) | mounted-loose | `ONL_D2_R6/rank_jump.csv` | 527 |
| [B00430](#b00430) | mounted-loose | `ONL_D2_R6/rigged.csv` | 248 |
| [B00437](#b00437) | mounted-loose | `ONL_D2_R6/rotating_metric.csv` | 1649 |
| [B00438](#b00438) | mounted-loose | `ONL_D2_R6/stochastic.csv` | 2160 |
| [B00018](#b00018) | mounted-loose | `ONL_D2_R7/README.md` | 4053 |
| [B00453](#b00453) | mounted-loose | `ONL_D2_R7/benchmark.csv` | 15416 |
| [B00450](#b00450) | mounted-loose | `ONL_D2_R7/exhaustive.csv` | 9211 |
| [B00452](#b00452) | mounted-loose | `ONL_D2_R7/history.csv` | 723228 |
| [B00433](#b00433) | mounted-loose | `ONL_D2_R7/inventory500_R6_reference.csv` | 233124 |
| [B00451](#b00451) | mounted-loose | `ONL_D2_R7/moving.csv` | 1988 |
| [B00241](#b00241) | mounted-loose | `ONL_D2_R7/moving.py` | 2153 |
| [B00240](#b00240) | mounted-loose | `ONL_D2_R7/run.py` | 6481 |
| [B00019](#b00019) | mounted-loose | `ONL_D2_R8/README.md` | 4334 |
| [B00242](#b00242) | mounted-loose | `ONL_D2_R8/adaptive.py` | 6154 |
| [B00454](#b00454) | mounted-loose | `ONL_D2_R8/adaptive_tests.csv` | 36078 |
| [B00455](#b00455) | mounted-loose | `ONL_D2_R8/all_catalog_tests.csv` | 73689 |
| [B00456](#b00456) | mounted-loose | `ONL_D2_R8/extra_tests.csv` | 10097 |
| [B00457](#b00457) | mounted-loose | `ONL_D2_R8/inventory.csv` | 3312 |
| [B00458](#b00458) | mounted-loose | `ONL_D2_R8/inventory_final.csv` | 3338 |
| [B00459](#b00459) | mounted-loose | `ONL_D2_R8/method_checks.csv` | 5559 |
| [B00460](#b00460) | mounted-loose | `ONL_D2_R8/monte_carlo.csv` | 1782 |
| [B00461](#b00461) | mounted-loose | `ONL_D2_R8/portfolio_optimum.csv` | 1308 |
| [B00244](#b00244) | mounted-loose | `ONL_D2_R8/run.py` | 28986 |
| [B00462](#b00462) | mounted-loose | `ONL_D2_R8/sorting_benchmark.csv` | 2290 |
| [B00463](#b00463) | mounted-loose | `ONL_D2_R8/tests.csv` | 63652 |
| [B00020](#b00020) | mounted-loose | `ONL_D2_R9/README.md` | 8483 |
| [B00465](#b00465) | mounted-loose | `ONL_D2_R9/checks.csv` | 49464 |
| [B00464](#b00464) | mounted-loose | `ONL_D2_R9/dynamic_metric_bounds.csv` | 5261 |
| [B00466](#b00466) | mounted-loose | `ONL_D2_R9/leakage.csv` | 4530 |
| [B00245](#b00245) | mounted-loose | `ONL_D2_R9/run.py` | 9304 |
| [B00467](#b00467) | mounted-loose | `ONL_D2_R9/star_metric.csv` | 2220 |
| [B00291](#b00291) | mounted-loose | `ONL_D2_R9/summary.json` | 1070 |
| [B00332](#b00332) | mounted-loose | `ONL_DENEY1/cosmology.csv` | 1337 |
| [B00340](#b00340) | mounted-loose | `ONL_DENEY1/dynamic_5D.csv` | 881 |
| [B00339](#b00339) | mounted-loose | `ONL_DENEY1/inventory500.csv` | 79545 |
| [B00337](#b00337) | mounted-loose | `ONL_DENEY1/quantum_exchange.csv` | 1324 |
| [B00330](#b00330) | mounted-loose | `ONL_DENEY1/semiclassical_finite.csv` | 1855 |
| [B00335](#b00335) | mounted-loose | `ONL_DENEY1/vacuum_thresholds.csv` | 309 |
| [B00348](#b00348) | mounted-loose | `ONL_DENEY1_R2/alpha_scale.csv` | 1502 |
| [B00352](#b00352) | mounted-loose | `ONL_DENEY1_R2/cycle_path.csv` | 669408 |
| [B00343](#b00343) | mounted-loose | `ONL_DENEY1_R2/dimension.csv` | 2104 |
| [B00346](#b00346) | mounted-loose | `ONL_DENEY1_R2/dual_gear.csv` | 934 |
| [B00353](#b00353) | mounted-loose | `ONL_DENEY1_R2/floquet_refined.csv` | 48029 |
| [B00350](#b00350) | mounted-loose | `ONL_DENEY1_R2/inventory500.csv` | 129556 |
| [B00349](#b00349) | mounted-loose | `ONL_DENEY1_R2/quartic_qft.csv` | 8365 |
| [B00354](#b00354) | mounted-loose | `ONL_DENEY1_R2/sectors.csv` | 2334 |
| [B00344](#b00344) | mounted-loose | `ONL_DENEY1_R2/uncertain_sources.csv` | 6262 |
| [B00355](#b00355) | mounted-loose | `ONL_DENEY1_R3/ONL_pole_precision.csv` | 502 |
| [B00010](#b00010) | mounted-loose | `ONL_DENEY1_R3/README.md` | 793 |
| [B00358](#b00358) | mounted-loose | `ONL_DENEY1_R3/adaptive_order.csv` | 1010 |
| [B00357](#b00357) | mounted-loose | `ONL_DENEY1_R3/auxiliary.csv` | 2867 |
| [B00363](#b00363) | mounted-loose | `ONL_DENEY1_R3/conformal_xi.csv` | 98 |
| [B00359](#b00359) | mounted-loose | `ONL_DENEY1_R3/cycle_NEC.csv` | 308 |
| [B00361](#b00361) | mounted-loose | `ONL_DENEY1_R3/poles.csv` | 460 |
| [B00356](#b00356) | mounted-loose | `ONL_DENEY1_R3/propagator_EFT.csv` | 641 |
| [B00364](#b00364) | mounted-loose | `ONL_DENEY1_R3/selfconsistent_GR.csv` | 1950 |
| [B00360](#b00360) | mounted-loose | `ONL_DENEY1_R3/spectral_dimension.csv` | 582 |
| [B00221](#b00221) | mounted-loose | `ONL_DENEY1_R3/test.py` | 6431 |
| [B00362](#b00362) | mounted-loose | `ONL_DENEY1_R3/vacuum.csv` | 817 |
| [B00003](#b00003) | mounted-loose | `onl_100/README.md` | 1713 |
| [B00301](#b00301) | mounted-loose | `onl_100/results.csv` | 8418 |
| [B00299](#b00299) | mounted-loose | `onl_40/results.csv` | 4426 |
| [B00306](#b00306) | mounted-loose | `onl_dinamik/dfs.csv` | 780 |
| [B00305](#b00305) | mounted-loose | `onl_dinamik/results.csv` | 3595 |
| [B00307](#b00307) | mounted-loose | `onl_fizik_80/40_GR_QFT.csv` | 6912 |
| [B00313](#b00313) | mounted-loose | `onl_gr_200/GR200.csv` | 30855 |
| [B00006](#b00006) | mounted-loose | `onl_gr_200/README.md` | 3747 |
| [B00311](#b00311) | mounted-loose | `onl_gr_200/collision.csv` | 578 |
| [B00317](#b00317) | mounted-loose | `onl_gr_200/joint_limits.csv` | 824 |
| [B00312](#b00312) | mounted-loose | `onl_gr_200/math100_GR_map.csv` | 10221 |
| [B00301](#b00301) | mounted-loose | `onl_gr_200/math100_input.csv` | 8418 |
| [B00314](#b00314) | mounted-loose | `onl_gr_200/photon.csv` | 1108 |
| [B00316](#b00316) | mounted-loose | `onl_gr_200/plane_wave_order.csv` | 1151 |
| [B00315](#b00315) | mounted-loose | `onl_gr_200/speed.csv` | 1454 |
| [B00510](#b00510) | mounted-loose | `onl_gr_linear_nonlinear/flrw.csv` | 1007 |
| [B00511](#b00511) | mounted-loose | `onl_gr_linear_nonlinear/lorentz.csv` | 931 |
| [B00262](#b00262) | mounted-loose | `onl_gr_linear_nonlinear/test.py` | 1744 |
| [B00308](#b00308) | mounted-loose | `onl_gr_qft_saf/40_GR_QFT.csv` | 7163 |
| [B00309](#b00309) | mounted-loose | `onl_gr_qft_saf/core_checks.csv` | 7219 |
| [B00310](#b00310) | mounted-loose | `onl_gr_qft_saf/inventory.csv` | 23251 |
| [B00004](#b00004) | mounted-loose | `onl_ileri_matematik/README.md` | 1121 |
| [B00002](#b00002) | mounted-loose | `onl_matematik_temel/README.md` | 853 |
| [B00008](#b00008) | mounted-loose | `onl_qec_stage1/README.md` | 1766 |
| [B00327](#b00327) | mounted-loose | `onl_qec_stage1/adaptive.csv` | 3344 |
| [B00329](#b00329) | mounted-loose | `onl_qec_stage1/coherent.csv` | 3522 |
| [B00328](#b00328) | mounted-loose | `onl_qec_stage1/pauli_scan.csv` | 23572 |
| [B00325](#b00325) | mounted-loose | `onl_qft_200/QFT200.csv` | 35380 |
| [B00007](#b00007) | mounted-loose | `onl_qft_200/README.md` | 4044 |
| [B00326](#b00326) | mounted-loose | `onl_qft_200/alpha_running.csv` | 1067 |
| [B00320](#b00320) | mounted-loose | `onl_qft_200/coupled_driven.csv` | 3802 |
| [B00318](#b00318) | mounted-loose | `onl_qft_200/driven_modes.csv` | 7419 |
| [B00322](#b00322) | mounted-loose | `onl_qft_200/fine_tuning.csv` | 492 |
| [B00324](#b00324) | mounted-loose | `onl_qft_200/math100_QFT_map.csv` | 6428 |
| [B00301](#b00301) | mounted-loose | `onl_qft_200/math100_input.csv` | 8418 |
| [B00319](#b00319) | mounted-loose | `onl_qft_200/nonlinear_lattice.csv` | 1759 |
| [B00321](#b00321) | mounted-loose | `onl_qft_200/quench_uv.csv` | 562 |
| [B00323](#b00323) | mounted-loose | `onl_qft_200/relativity.csv` | 1089 |
| [B00302](#b00302) | mounted-loose | `onl_secim_teorisi/100_area_audit.csv` | 23288 |
| [B00005](#b00005) | mounted-loose | `onl_secim_teorisi/README.md` | 3917 |
| [B00303](#b00303) | mounted-loose | `onl_secim_teorisi/path_trials.csv` | 18507 |
| [B00304](#b00304) | mounted-loose | `onl_secim_teorisi/selection_trials.csv` | 29397 |
| [B00300](#b00300) | mounted-loose | `onl_sonsuz_kaynak/results.csv` | 4148 |
| [B00023](#b00023) | mounted-loose | `qec_kod_tarama/README.md` | 4413 |
| [B00501](#b00501) | mounted-loose | `qec_kod_tarama/bayes.csv` | 1816 |
| [B00502](#b00502) | mounted-loose | `qec_kod_tarama/circuit.csv` | 8132 |
| [B00503](#b00503) | mounted-loose | `qec_kod_tarama/flag.csv` | 5605 |
| [B00504](#b00504) | mounted-loose | `qec_kod_tarama/ideal.csv` | 43279 |
| [B00505](#b00505) | mounted-loose | `qec_kod_tarama/readout.csv` | 4927 |
| [B00506](#b00506) | mounted-loose | `qec_kod_tarama/readout_correlation.csv` | 570 |
| [B00507](#b00507) | mounted-loose | `qec_kod_tarama/robust.csv` | 1268 |
| [B00508](#b00508) | mounted-loose | `qec_kod_tarama/single_fault.csv` | 558 |
| [B00509](#b00509) | mounted-loose | `qec_kod_tarama/ust_field.csv` | 14965 |
| [B00540](#b00540) | library-original | `batch_02/ONL_Omnium_EN.pdf` | 289136 |
| [B00189](#b00189) | library-original | `batch_02/onl_math_validation.py` | 4350 |
| [B00024](#b00024) | library-original | `batch_03/ONL_OMNIUM_KAYNAK_PASAJLARI.txt` | 654432 |
| [B00187](#b00187) | library-original | `batch_03/ONL_Omnium_EN.tex` | 41993 |
| [B00541](#b00541) | library-original | `batch_04/ONL_Omnium_TR.pdf` | 292628 |
| [B00188](#b00188) | library-original | `batch_04/ONL_Omnium_TR.tex` | 45286 |
| [B00355](#b00355) | library-original | `batch_04/ONL_pole_precision.csv` | 502 |
| [B00542](#b00542) | library-original | `batch_05/ONL_Research_EN.pdf` | 632562 |
| [B00190](#b00190) | library-original | `batch_05/onl_qec_exact_benchmark(1).py` | 4592 |
| [B00190](#b00190) | library-original | `batch_05/onl_qec_exact_benchmark.py` | 4592 |
| [B00191](#b00191) | library-original | `batch_05/onl_qec_simulation.py` | 2351 |
| [B00185](#b00185) | library-original | `batch_06/ONL_Research_EN.tex` | 114295 |
| [B00543](#b00543) | library-original | `batch_06/ONL_Research_TR.pdf` | 634418 |
| [B00186](#b00186) | library-original | `batch_06/ONL_Research_TR.tex` | 115784 |
| [B00102](#b00102) | library-original | `batch_12/UST_OMNIUM_METRIC_NOISE_REPORT.txt` | 6396 |
| [B00101](#b00101) | library-original | `extra_root/UST_MASTER17_ALTIN_ORANSIZ_TEKNIK_RAPOR.txt` | 11026 |
| [B00229](#b00229) | library-original | `extra_root/run.py` | 14332 |
| [B00133](#b00133) | project-text-extract | `project_text_0/ONL_0Element_QEC_Doktora_Duzeyi_Tam_Inceleme_2026-12-05.txt` | 33448 |
| [B00134](#b00134) | project-text-extract | `project_text_0/ONL_Omnium_Karanlik_Durum_QEC_Teknik_Denetim_2026-12-05.txt` | 5957 |
| [B00135](#b00135) | project-text-extract | `project_text_0/ONL_UST_0Element_QEC_OTONOM_TURETIM_DOKTORA_RAPORU_2026-12-05.txt` | 38251 |
| [B00136](#b00136) | project-text-extract | `project_text_0/ONL_arXiv_QEC_200_Baslik_Arastirma_Notu_2026-12-05.txt` | 15629 |
| [B00137](#b00137) | project-text-extract | `project_text_0/UST_ONL_0Element_615_QEC_Fizik_Matematik_Raporu_2026-12-05.txt` | 11320 |
| [B00138](#b00138) | project-text-extract | `project_text_1/QEC_11_KAYNAK_UST_ONL_0ELEMENT_DOKTORA_BIRLESIK_DENETIM_2026-12-05.txt` | 49575 |
| [B00139](#b00139) | project-text-extract | `project_text_1/UST_ONL_0ELEMENT_DINAMIK_KOD_DOKTORA_DENETIM_2026-12-05.txt` | 25726 |
| [B00140](#b00140) | project-text-extract | `project_text_1/UST_ONL_0ELEMENT_KAPALI_DONGU_QEC_MIMARI_DENETIM_2026-12-05.txt` | 12406 |
| [B00141](#b00141) | project-text-extract | `project_text_1/UST_ONL_0Element_QEC_17_KESIN_KOD_KORELASYON_TURETIMI.txt` | 9129 |
| [B00142](#b00142) | project-text-extract | `project_text_1/UST_ONL_0Element_QEC_DOGRUDAN_HESAP_RAPORU_2026-12-05.txt` | 21831 |
| [B00143](#b00143) | project-text-extract | `project_text_2/IKI_MAKALE_QEC_MATEMATIKSEL_ENTEGRASYON_DENETIMI.txt` | 8576 |
| [B00144](#b00144) | project-text-extract | `project_text_2/UST_ONL_0ELEMENT_QEC_YENI_METIN_BIRLESIK_DENETIM_2026-12-05.txt` | 8048 |
| [B00145](#b00145) | project-text-extract | `project_text_2/UST_ONL_QEC_2026_12_05_EKLEMELER_TEKNIK_HUKUM.txt` | 4073 |
| [B00146](#b00146) | project-text-extract | `project_text_2/UST_ONL_QEC_2026_12_05_Patent_Ekonomi_Teknik_Denetim.txt` | 16692 |
| [B00147](#b00147) | project-text-extract | `project_text_2/UST_ONL_QEC_69_SAYFA_DOKTORA_RAPORU.txt` | 37625 |
| [B00148](#b00148) | project-text-extract | `project_text_3/KARSI_YZ_UST_ONL_0ELEMENT_QEC_EKSIKSIZ_TURETIM_PROMPT_2026-12-05.txt` | 28553 |
| [B00149](#b00149) | project-text-extract | `project_text_3/ONL_Omnium_Lambda_QEC_analitik_sayisal.txt` | 4357 |
| [B00150](#b00150) | project-text-extract | `project_text_3/ONL_Omnium_Lambda_QEC_dogrulama.txt` | 7057 |
| [B00151](#b00151) | project-text-extract | `project_text_3/ONL_Omnium_QEC_50_Bolum_Esleme.txt` | 5563 |
| [B00152](#b00152) | project-text-extract | `project_text_3/ONL_UST_0Element_QEC_TAM_BIRLESIK_HARTREE_2026_12_05.txt` | 7024 |
| [B00153](#b00153) | project-text-extract | `project_text_4/ONL_UST_QEC_615_fizik_matematik_butun_kayitlar.txt` | 377551 |
| [B00154](#b00154) | project-text-extract | `project_text_4/QEC_11_MAKALE_DENKLEM_KAVRAM_DIZINI_2026-12-05.txt` | 170389 |
| [B00155](#b00155) | project-text-extract | `project_text_4/QEC_11_MAKALE_SATIR_TARAMASI_2026-12-05.txt` | 163744 |
| [B00156](#b00156) | project-text-extract | `project_text_4/QEC_UST_ONL_satir_envanteri.txt` | 123509 |
| [B00157](#b00157) | project-text-extract | `project_text_4/arxqec.txt` | 65830 |
| [B00158](#b00158) | project-text-extract | `project_text_5/ONL_Omnium_EN.txt` | 41079 |
| [B00159](#b00159) | project-text-extract | `project_text_5/ONL_Research_EN.txt` | 57599 |
| [B00160](#b00160) | project-text-extract | `project_text_5/QEC_PQEC_iki_kopya_denetim.txt` | 755 |
| [B00161](#b00161) | project-text-extract | `project_text_5/QEC_PQEC_iki_kopya_denetim_2.txt` | 1814 |
| [B00162](#b00162) | project-text-extract | `project_text_5/UST_ONL_0Element_QEC_KORLUK_RUTBE_DENETIMI_2026_12_05.txt` | 4054 |
| [B00069](#b00069) | project-text-extract | `project_text_6/UST_ONL17_ARITMETIK_TRANSFER_RAPORU.txt` | 8354 |
| [B00163](#b00163) | project-text-extract | `project_text_6/UST_ONL_0Element_QEC_KORLUK_RUTBE_SONUCLARI_2026_12_05.txt` | 972 |
| [B00164](#b00164) | project-text-extract | `project_text_6/UST_ONL_QEC_2026_12_05_EKLEMELER_BAGIMSIZ_DENETIM.txt` | 1792 |
| [B00165](#b00165) | project-text-extract | `project_text_6/UST_ONL_QEC_2026_12_05_EKLEMELER_BAGIMSIZ_DENETIM_2.txt` | 4454 |
| [B00166](#b00166) | project-text-extract | `project_text_6/ust_onl17_prime_transfer.txt` | 5221 |
| [B00102](#b00102) | project-text-extract | `project_text_7/UST_OMNIUM_METRIC_NOISE_REPORT.txt` | 6396 |
| [B00070](#b00070) | project-text-extract | `project_text_7/UST_ONL_ASAL_OPERATOR_DENETIM_RAPORU.txt` | 7585 |
| [B00103](#b00103) | project-text-extract | `project_text_7/UST_ONL_NONLINEAR_GURULTU_RAPORU.txt` | 7115 |
| [B00071](#b00071) | project-text-extract | `project_text_7/UST_ONL_RIEMANN_ARASTIRMA_RAPORU.txt` | 13181 |
| [B00167](#b00167) | project-text-extract | `project_text_7/ust_onl_riemann_checks.txt` | 3760 |
| [B00042](#b00042) | project-text-extract | `project_text_8/UST_MASTER17_360_CIFT_YONLU_ZAMAN_MADDE_ENERJI_GRQFT_RAPORU_2026-11-23.txt` | 21019 |
| [B00058](#b00058) | project-text-extract | `project_text_8/UST_MASTER17_KUANTUM_KISIT_ZAMAN_DOGRUSAL_NONLINEER_RAPOR_2026-11-24.txt` | 15996 |
| [B00061](#b00061) | project-text-extract | `project_text_8/UST_MASTER17_ONL_GRID_KASA_GRQFT_TEK_SISTEM_RAPORU_2026-11-24.txt` | 17989 |
| [B00073](#b00073) | project-text-extract | `project_text_8/UST_WEIL_ONL17_MATEMATIKSEL_DENETIM.txt` | 10575 |
| [B00168](#b00168) | project-text-extract | `project_text_8/ust_onl_spectral.txt` | 5844 |
| [B00169](#b00169) | project-text-extract | `project_text_9/UST_2026_OMNIUM_GRID_DAGILIM.txt` | 421 |
| [B00170](#b00170) | project-text-extract | `project_text_9/UST_MASTER17_C_OMNIUM_FLRW_ZAMAN_SERILERI_2026-11-24.txt` | 16555 |
| [B00171](#b00171) | project-text-extract | `project_text_9/UST_MASTER17_ESZAMANLI_ZAMAN_SIRALI_DOGRUSAL_NONLINEER_SONUCLAR_2026-11-24.txt` | 30238 |
| [B00172](#b00172) | project-text-extract | `project_text_9/UST_MASTER17_KASA1_C_OMNIUM_METRIK_DOGRULAMA.txt` | 10949 |
| [B00173](#b00173) | project-text-extract | `project_text_9/UST_MASTER17_OMNIUM_HERYERDE_LORENTZ_UNITERLIK_DOGRULAMA.txt` | 2909 |
| [B00174](#b00174) | pdf-text-extract | `14f0eef3a8d5c08cd76bf2d5806eaf4691f3b290a1bff7527969c028e8030fb7/UNIFIED SOURCE THEORY (UST).txt` | 19527 |
| [B00175](#b00175) | pdf-text-extract | `a57bf3b672f05ab06c19bf2f339173268b6e2d630fa76bf6b86cbf6003de5931/UST_1_40T_Aciklamalar.txt` | 10459 |
| [B00176](#b00176) | pdf-text-extract | `4410b5636beba93b0f295bf7c82b856bb9a74783bd9856afb2dfb21947624fcb/UST_Constitution_v1_tex.txt` | 286523 |
| [B00177](#b00177) | pdf-text-extract | `2b284d267ffe8a43f3155c2adc8fb9c8b8a157a9a15be683282225a76f9897ed/UST_Core_Mathematics_tex.txt` | 94112 |
| [B00178](#b00178) | pdf-text-extract | `800e4040f52fd98073181014f05986585044e7c8b2be2e640ed042b06c453002/UST_Eng_Smmry.txt` | 42713 |
| [B00179](#b00179) | pdf-text-extract | `ab550d6012eb5f1dda0328ff832664cb8423b1671e98b3b273af900a97b222c1/UST_T29_T32_v2.txt` | 2019 |
| [B00180](#b00180) | pdf-text-extract | `53c0e954e0b574e027a508b57a8ab80e3efdb37ffeadd69030048a9f61ee954d/UST_Theorem_Table.txt` | 11813 |
| [B00181](#b00181) | pdf-text-extract | `9388e65a37c4b3f29d643c7960325b04707555866830492064da69154a287760/ONL_Research_EN.txt` | 109511 |
| [B00182](#b00182) | pdf-text-extract | `980fef20bbca7e04ce44dec96085619ca27132a8f4b88d90a308ddf418c338ee/ONL_Research_TR.txt` | 111170 |
| [B00183](#b00183) | pdf-text-extract | `78ad93a6cfcd653a844d5e6bcd584f42f2d8c57fa8de1d99a97bae23358df739/ONL_Omnium_EN.txt` | 40572 |
| [B00184](#b00184) | pdf-text-extract | `26dc34c53919eea09071844d3bcd9bfc3795453e2a2ccbd25522ebe06f56eb83/ONL_Omnium_TR.txt` | 44086 |
| [B00181](#b00181) | pdf-text-extract | `634d4db2406a4d8f5c704fe2247c680178dd8b73c93a6e9c3ce077adb8ceb8c7/ONL_Research_EN.txt` | 109511 |
| [B00182](#b00182) | pdf-text-extract | `704f39a8305945bb1b1e5f9e1081185ea6b4610910f63756fcf9b45761f7e243/ONL_Research_TR.txt` | 111170 |

### 5.4. Bütün CSV tablolarının içerik indeksi

| İçerik | İlk dosya adı | Veri satırı | Sütunlar |
|---|---|---:|---|
| [B00299](#b00299) | `results.csv` | 40 | ﻿n, area, model, onl, real, check |
| [B00300](#b00300) | `onl_sonsuz_kaynak/results.csv` | 40 | ﻿no, area, model, fixed, dynamic, classification |
| [B00301](#b00301) | `results.csv` | 100 | ﻿no, alan, sinif, test, standart, onl |
| [B00302](#b00302) | `onl_secim_teorisi/100_area_audit.csv` | 100 | ﻿no, alan, sinif, test, standart, onl, yeni_operator_denetimi, kapsam |
| [B00303](#b00303) | `onl_secim_teorisi/path_trials.csv` | 200 | ﻿trial, kind, optimal, chosen, fixed, greedy, gap, regret, work, uniform, final_precision |
| [B00304](#b00304) | `onl_secim_teorisi/selection_trials.csv` | 1000 | ﻿trial, kind, correct, work, fixed, queries, final_precision, ties |
| [B00305](#b00305) | `results.csv` | 20 | case, cycles, omega, mean_x, mean_y, excitation, entanglement_infidelity, avg_limit_infidelity, operator_error_vs_average, unitarity_drift |
| [B00306](#b00306) | `dfs.csv` | 12 | case, relative_mismatch, logical_infidelity_including_leakage, average_leakage |
| [B00307](#b00307) | `onl_fizik_80/40_GR_QFT.csv` | 40 | ﻿n, area, GR_model, GR_result, QFT_model, QFT_result, status |
| [B00308](#b00308) | `40_GR_QFT.csv` | 40 | ﻿no, area, GR_test, GR_result, QFT_test, QFT_result, classification, note |
| [B00309](#b00309) | `core_checks.csv` | 40 | ﻿domain, topic, formula, result, scope |
| [B00310](#b00310) | `inventory.csv` | 195 | ﻿domain, group, topic, status, code |
| [B00311](#b00311) | `onl_gr_200/collision.csv` | 5 | ﻿k, f, gamma_same, gamma_same_direct64, gamma_opposite, ECM_same_over_m, ECM_opp_over_m |
| [B00312](#b00312) | `onl_gr_200/math100_GR_map.csv` | 100 | ﻿no, alan, durum, referans, aciklama, kod |
| [B00313](#b00313) | `onl_gr_200/GR200.csv` | 200 | ﻿no, grup, konu, denklem, referans, onl, yontem, sinir |
| [B00314](#b00314) | `onl_gr_200/photon.csv` | 10 | ﻿k, delta, impact_offset, impact_offset_direct64, deflection_rad, stable64, abs_error |
| [B00315](#b00315) | `onl_gr_200/speed.csv` | 12 | ﻿k, epsilon, gamma, direct_binary64, stable_binary64, fixed_energy_mass_ratio, Eminuspc_over_mc2 |
| [B00316](#b00316) | `onl_gr_200/plane_wave_order.csv` | 4 | ﻿duration_each, x_AB, y_AB, vx_AB, vy_AB, x_BA, y_BA, vx_BA, vy_BA, state_difference, position_difference, average_difference, symplectic_residual, traceK1, traceK2 |
| [B00317](#b00317) | `onl_gr_200/joint_limits.csv` | 16 | ﻿q, k, local_energy_over_m, killing_energy_over_m, exponent |
| [B00318](#b00318) | `onl_qft_200/driven_modes.csv` | 60 | ﻿omega, k, profile, T, rms_source, N, energy_injected, wronskian_error |
| [B00319](#b00319) | `onl_qft_200/nonlinear_lattice.csv` | 16 | ﻿N, lam, E0, gap, var1, corr12, residual |
| [B00320](#b00320) | `onl_qft_200/coupled_driven.csv` | 36 | ﻿N, lambda4, profile, E0, excitation_energy, ground_survival, norm_error, steps |
| [B00321](#b00321) | `onl_qft_200/quench_uv.csv` | 16 | ﻿tau, cutoff, excitation_energy_density |
| [B00322](#b00322) | `onl_qft_200/fine_tuning.csv` | 4 | ﻿M_GeV, abs_threshold_GeV2, ratio_to_target_m2, fractional_target_to_bare, direct_float_reconstruction, source_difference |
| [B00323](#b00323) | `onl_qft_200/relativity.csv` | 7 | ﻿k, gamma, direct_binary64, stable_binary64, stable_relative_error, mass_family_E_over_M, E_minus_pc_over_mc2 |
| [B00324](#b00324) | `onl_qft_200/math100_QFT_map.csv` | 100 | ﻿no, alan, related_QFT_records, status |
| [B00325](#b00325) | `onl_qft_200/QFT200.csv` | 200 | ﻿no, grup, konu, yontem, hesap, referans, olcekli_artik, tur, durum |
| [B00326](#b00326) | `onl_qft_200/alpha_running.csv` | 9 | ﻿Q_over_me, Pi, inverse_alpha_eff, stable_relative_error, direct_Pi, low_Q_ratio |
| [B00327](#b00327) | `onl_qec_stage1/adaptive.csv` | 15 | q, calibration_errors, fixed_code, fixed_risk, adaptive_risk, best_fixed_adaptive_decoder, fixed_adaptive_decoder_risk, oracle_risk, choices |
| [B00328](#b00328) | `onl_qec_stage1/pauli_scan.csv` | 480 | p, Z_fraction, common_Z_probability, code, n, distance, logical_error |
| [B00329](#b00329) | `onl_qec_stage1/coherent.csv` | 36 | n, p, rounds, single_logical_error, coherent_coefficient, coherent_total, twirled_total |
| [B00330](#b00330) | `ONL_DENEY1/semiclassical_finite.csv` | 9 | ﻿n, g, t_to_a2, H_initial, H_final, rho_initial, rho_final, max_norm_error, max_constraint_error, max_conservation_error, max_Fock_edge_probability |
| [B00331](#b00331) | `ONL_DENEY1/dimension.csv` | 30 | ﻿s_over_R2, muR, compact_dimensions, spectral_dimension |
| [B00332](#b00332) | `ONL_DENEY1/cosmology.csv` | 6 | ﻿model, k, eta, osc, H_today_km_s_Mpc, Q_fraction_today, q_today, z_acc, DL_z1_Gpc, minimum_density, conservation_abs, J_min, J_max, H_at_a4 |
| [B00333](#b00333) | `ONL_DENEY1/dual_gear.csv` | 20 | ﻿k, steps, dt, relative_error, minimum, explicit_exchange_stable, exact_C, exact_Q |
| [B00334](#b00334) | `ONL_DENEY1/scalar_GR.csv` | 8 | ﻿g, init, a_final, H_final, bare_Lambda_floor, max_Friedmann_residual, conservation_abs, J_min, J_max |
| [B00335](#b00335) | `ONL_DENEY1/vacuum_thresholds.csv` | 3 | ﻿mass_GeV, label, scalar_threshold_GeV4, ratio_to_observed |
| [B00336](#b00336) | `ONL_DENEY1/clocks.csv` | 4 | ﻿scale, seconds, ratio_to_Planck |
| [B00337](#b00337) | `ONL_DENEY1/quantum_exchange.csv` | 8 | ﻿U, profile, max_transfer, max_entanglement_entropy_bits, max_mutual_information_bits, norm_error, current_min, current_max, energy_balance_error |
| [B00338](#b00338) | `ONL_DENEY1/cosmology_profiles.csv` | 30 | ﻿model, a, C, Q, H, q |
| [B00339](#b00339) | `ONL_DENEY1/inventory500.csv` | 500 | ﻿kapsam, no, konu, temel_denetim, deney1_kapsami |
| [B00340](#b00340) | `ONL_DENEY1/dynamic_5D.csv` | 6 | ﻿K0, g, a_final, R_initial, R_final, d_s_initial, d_s_final, constraint_max, conservation_max |
| [B00341](#b00341) | `ONL_DENEY1/quantum_trajectories.csv` | 168 | ﻿U, profile, t, nQ, nC, entropy |
| [B00342](#b00342) | `ONL_DENEY1_R2/limits.csv` | 6 | ﻿eps, a_minus_1_direct, a_minus_1_ONL, relative_error, gamma, mass_scaled_energy, E_minus_p_over_m |
| [B00343](#b00343) | `ONL_DENEY1_R2/dimension.csv` | 39 | ﻿sigma, theta, R, ds |
| [B00344](#b00344) | `ONL_DENEY1_R2/uncertain_sources.csv` | 96 | ﻿sample, g, phase, profile, mu |
| [B00345](#b00345) | `ONL_DENEY1_R2/floquet.csv` | 243 | ﻿k, profile, g, spectral_radius, mu, symplectic_error, NQ1, NC1, E1, I1_bits, NQ10, NC10, E10, I10_bits |
| [B00346](#b00346) | `ONL_DENEY1_R2/dual_gear.csv` | 9 | ﻿freq, n, mid_error, split_error, mid_sympl, split_sympl |
| [B00347](#b00347) | `ONL_DENEY1_R2/adaptive.csv` | 9 | ﻿method, parameter, expm, accepted, rejected, min_step, max_step, error, symplectic_error |
| [B00348](#b00348) | `ONL_DENEY1_R2/alpha_scale.csv` | 15 | ﻿k_over_me, phase, Q_over_me, Pi, alpha_eff_inv, delta_alpha |
| [B00349](#b00349) | `ONL_DENEY1_R2/quartic_qft.csv` | 81 | ﻿d, lambda_, profile, cycle, E_exc, I_bits, norm_error, tail_bound_proxy |
| [B00350](#b00350) | `ONL_DENEY1_R2/inventory500.csv` | 500 | ﻿kapsam, no, konu, temel_denetim, deney1_kapsami, R2_kapsami |
| [B00351](#b00351) | `ONL_DENEY1_R2/repeated_cycles.csv` | 30 | ﻿k, profile, cycle, NQ, NC, exc_energy, mutual_info, monodromy_convergence |
| [B00352](#b00352) | `ONL_DENEY1_R2/cycle_path.csv` | 3001 | ﻿theta, a, H, rho_Q, rho_DM, rho_DE, rho_b, rho_other, p_other, J, rho_total, NEC_total |
| [B00353](#b00353) | `ONL_DENEY1_R2/floquet_refined.csv` | 1203 | ﻿k, profile, mu, symplectic_error |
| [B00354](#b00354) | `ONL_DENEY1_R2/sectors.csv` | 9 | ﻿lam, b, other_min, other_max, NEC_other_min, transfer_min, transfer_max, DM_exact_error, other_conservation_max, Q_start, Q_cycle1, Q_cycle2, Q_cycle3, DM_end |
| [B00355](#b00355) | `ONL_DENEY1_R3/ONL_pole_precision.csv` | 8 | k, direct, stable, ref, relative_error |
| [B00356](#b00356) | `ONL_DENEY1_R3/propagator_EFT.csv` | 6 | p_over_M, r, exact, EFT, relative_error, analytic_error |
| [B00357](#b00357) | `ONL_DENEY1_R3/auxiliary.csv` | 36 | g, eta, q, C, Veff, C_hessian, dC_dQ, Veff_second, residual |
| [B00358](#b00358) | `ONL_DENEY1_R3/adaptive_order.csv` | 14 | p_over_M, tolerance, r, order, exact_relative_error, decision |
| [B00359](#b00359) | `ONL_DENEY1_R3/cycle_NEC.csv` | 4 | conformal_amplitude, weighted_NEC, negative_square, residual |
| [B00360](#b00360) | `ONL_DENEY1_R3/spectral_dimension.csv` | 30 | compact_dimensions, sigma_over_R2, spectral_dimension |
| [B00361](#b00361) | `ONL_DENEY1_R3/poles.csv` | 6 | m_over_M, discriminant, light_mass_squared, heavy_mass_squared, light_residue, heavy_residue |
| [B00362](#b00362) | `ONL_DENEY1_R3/vacuum.csv` | 14 | N, mass_GeV, abs_threshold_GeV4, ratio |
| [B00363](#b00363) | `ONL_DENEY1_R3/conformal_xi.csv` | 7 | D, xi |
| [B00364](#b00364) | `ONL_DENEY1_R3/selfconsistent_GR.csv` | 11 | g, eta, H_initial, H_final, H_min, efolds, max_constraint_error, max_H_increase, C_final, Q_final |
| [B00365](#b00365) | `ONL_D1_R5/scenarios.csv` | 12 | s, bounce_fraction_planck, a_turn, time_to_turn_Gyr, bounce_to_today_Gyr, time_to_next_bounce_Gyr, full_cycle_Gyr, a_bounce, rho_bounce_J_m3, energy_per_present_comoving_m3_J, dust_fraction_bounce, dotH_bounce_s-2, curvature_time_s, quadrature_difference_Gyr |
| [B00366](#b00366) | `ONL_D1_R5/scales.csv` | 5 | scale, time_s, energy_J, energy_eV, length_m, characteristic_density_J_m3 |
| [B00367](#b00367) | `ONL_D1_R5/coupled.csv` | 9 | s, k, turn_Gyr, a_turn, Q_fraction_of_dust, max_constraint_residual |
| [B00368](#b00368) | `ONL_D1_R6/clock.csv` | 4 | Fermi_r_m, metric_correction, delta_tau_s_for_0.6s |
| [B00369](#b00369) | `ONL_D1_R6/coupled.csv` | 20 | k, Gyr, N, Q_dust_fraction, Q_total_fraction, phase_deg, H_over_H0, analytic_x_error |
| [B00370](#b00370) | `ONL_D1_R6/phase.csv` | 11 | a, time_from_today_Gyr, Q_fraction, phase_deg |
| [B00371](#b00371) | `ONL_D1_R6/adler.csv` | 7 | K, Delta, period_N, one_turn_future_Gyr |
| [B00372](#b00372) | `ONL_D1_R7/endpoint_check.csv` | 24 | a_bounce, s, endpoint, reached, scaled_constraint_error, final_scaled_H |
| [B00373](#b00373) | `ONL_D1_R7/results.csv` | 12 | a_bounce, b, s, a_turn, age_Gyr, turn_Gyr, next_bounce_Gyr, period_Gyr, positive_rho_at_bounce_Jm3, enthalpy_at_bounce_Jm3, Hdot_bounce_s2, cs2_today, cs2_turn, cs2_bounce, a_enthalpy_zero, quad_difference_Gyr |
| [B00374](#b00374) | `ONL_D1_R9/auxiliary_mass.csv` | 324 | a, beta, chi, m, one_minus_v2, trace_fraction, rho, p, H, dH, energy_transfer_J_over_H, constraint, rhoN, continuity_relative_error |
| [B00375](#b00375) | `ONL_D1_R9/collision.csv` | 24 | k, q, s_over_E2, Ecm_over_E, direct, relative_error, direct_relative_error |
| [B00376](#b00376) | `ONL_D1_R9/graviton.csv` | 27 | m1, m2, p, angle, t, s, numerator, relative_error, ward_scaled |
| [B00377](#b00377) | `ONL_D1_R10/three_level.csv` | 9 | r, gQ, gC, gap, PC_dark, PC_transfer_max, analytic_error, norm_error |
| [B00378](#b00378) | `ONL_D1_R10/matching.csv` | 16 | mu, g, C_RR, C_Rphi2, C_phi2phi2, det, min_eig, ratio |
| [B00379](#b00379) | `ONL_D1_R10/loop.csv` | 36 | g_over_m, p2_over_m2, deltaK, Z, relative_linear_error |
| [B00380](#b00380) | `ONL_D1_R10/trace.csv` | 7 | epsilon, trace_over_rho, relative_trace_squared, gamma |
| [B00381](#b00381) | `ONL_D1_R10/barrier.csv` | 21 | E, B, T, log10_T, WKB, exact_over_WKB, abs_log_error |
| [B00382](#b00382) | `ONL_D2_R1/regression500.csv` | 500 | domain, no, regression_status, same_record |
| [B00383](#b00383) | `ONL_D2_R1/heat.csv` | 5 | t, circle, split, difference |
| [B00384](#b00384) | `ONL_D2_R1/spectrum.csv` | 60 | mu, kappa, n, lambda1, exact, relative_error, lambda2, odd_exact |
| [B00385](#b00385) | `ONL_D2_R1/scattering.csv` | 25 | alpha, k, R, T |
| [B00386](#b00386) | `ONL_D2_R1/tests.csv` | 114 | ﻿test, description, actual, reference, scaled_error, pass_, limitation |
| [B00387](#b00387) | `ONL_D2_R1/inventory500.csv` | 500 | ﻿domain, no, topic, prior_method, prior_status, new_method, status, test_ids, note, regression_status, same_record |
| [B00388](#b00388) | `ONL_D2_R1/precision.csv` | 7 | epsilon, direct, chart, reference, naive_error, chart_error, standard_reciprocal_error |
| [B00389](#b00389) | `ONL_D2_R1/curvature.csv` | 12 | kappa, eps, integral, limit |
| [B00390](#b00390) | `ONL_D2_R2/coherence.csv` | 45 | p, theta, energy, dephased_energy |
| [B00391](#b00391) | `ONL_D2_R2/spectrum.csv` | 360 | mu, kappa, g, branch, n, exact, numeric, relative_error |
| [B00392](#b00392) | `ONL_D2_R2/scattering.csv` | 252 | mu, kappa, g, k, T, R, exact, error |
| [B00393](#b00393) | `ONL_D2_R2/tests.csv` | 491 | id, family, error, tolerance, passed |
| [B00394](#b00394) | `ONL_D2_R2/inventory500.csv` | 500 | ﻿domain, no, topic, prior_method, prior_status, new_method, status, test_ids, note, regression_status, same_record, R2_test_families, R2_status |
| [B00395](#b00395) | `ONL_D2_R2/curvature.csv` | 12 | kappa, epsilon, integral, exact |
| [B00396](#b00396) | `ONL_D2_R3/adaptive_projection.csv` | 12 | id, case, n, selected, tol, bound, actual_error, dense_cost_proxy_ratio |
| [B00397](#b00397) | `ONL_D2_R3/all_tests.csv` | 499 | id, family, case, error, tolerance, passed |
| [B00398](#b00398) | `ONL_D2_R3/combined_tests.csv` | 990 | id, family, error, tolerance, passed, revision, case |
| [B00399](#b00399) | `ONL_D2_R3/common_limit.csv` | 32 | id, case, epsilon, angle, stable, reference, naive, naive_relative_error |
| [B00400](#b00400) | `ONL_D2_R3/coupled_deterministic.csv` | 48 | id, case, n, lam, steps, state_error, norm_drift |
| [B00401](#b00401) | `ONL_D2_R3/coupled_stochastic.csv` | 20 | id, case, n, steps, paths, reference_steps, rms_path_error, norm_drift, mean_population |
| [B00402](#b00402) | `ONL_D2_R3/deterministic_convergence.csv` | 12 | id, case, order, finest_error |
| [B00403](#b00403) | `ONL_D2_R3/direction_integral.csv` | 12 | id, case, a, omega, winding, nonlinear_mean, linear_mean |
| [B00404](#b00404) | `ONL_D2_R3/dynamic_dimension.csv` | 123 | id, time, r, N, tail, tol, previous_tail |
| [B00405](#b00405) | `ONL_D2_R3/dynamic_dimension_tests.csv` | 123 | id, family, case, error, tolerance, passed |
| [B00406](#b00406) | `ONL_D2_R3/dynamic_selection.csv` | 30 | id, case, costs, switch_cost, optimal, greedy, fixed, path |
| [B00407](#b00407) | `ONL_D2_R3/fixed_source.csv` | 8 | id, case, source, x, y, z, local_sum, local_product |
| [B00408](#b00408) | `ONL_D2_R3/graph_coupled.csv` | 24 | id, m, mode, steps, error, norm_drift, center_population |
| [B00409](#b00409) | `ONL_D2_R3/graph_tests.csv` | 30 | id, family, case, error, tolerance, passed |
| [B00410](#b00410) | `ONL_D2_R3/infinite_adaptive.csv` | 20 | id, case, ratio, tol, N, tail, previous_tail, fixed_N, fixed_error |
| [B00411](#b00411) | `ONL_D2_R3/inventory500.csv` | 500 | ﻿domain, no, topic, prior_method, prior_status, new_method, status, test_ids, note, R2_test_families, R2_status, R3_test_ids, R3_status, R2_or_R3_status, regression_status, same_record |
| [B00412](#b00412) | `ONL_D2_R3/mixed_refinement.csv` | 4 | id, case, first, last |
| [B00413](#b00413) | `ONL_D2_R3/moving_chart.csv` | 12 | id, case, dimension, nonlinearity, error_without_connection, nfev_direct, nfev_chart, reference, transformed |
| [B00414](#b00414) | `ONL_D2_R3/multi_source.csv` | 18 | id, case, n, sources, rank, energy, dephased_energy, min_eigen |
| [B00415](#b00415) | `ONL_D2_R3/source_selection.csv` | 100 | id, case, kind, work, fixed_work, costs, selected, precision |
| [B00416](#b00416) | `ONL_D2_R3/stochastic_exact.csv` | 15 | id, case, sigma, steps, paths, em_rmse, milstein_rmse, exact_mean, analytic_mean |
| [B00417](#b00417) | `ONL_D2_R3/stochastic_order.csv` | 3 | id, case, em_order, milstein_order |
| [B00418](#b00418) | `ONL_D2_R3/tests.csv` | 346 | id, family, case, error, tolerance, passed |
| [B00419](#b00419) | `ONL_D2_R4/geometry.csv` | 11 | d, samples, mean_cos, mean_cos2, exact_cos2, mean_2D_projection, exact_2D_projection, prob_angle_80_100, mc_prob, projection_z |
| [B00420](#b00420) | `ONL_D2_R4/radial.csv` | 44 | d, epsilon, integral, radial_inverse_square_coefficient, point_extension_allowed |
| [B00421](#b00421) | `ONL_D2_R4/spectrum.csv` | 121 | d, l, eigenvalue, multiplicity, parity, rescaled |
| [B00422](#b00422) | `ONL_D2_R4/checks.csv` | 106 | test, d, error, tolerance, passed |
| [B00423](#b00423) | `ONL_D2_R4/dynamics.csv` | 72 | d, nonlinearity, noise, steps, paths, rms_vs_1024, max_norm_error |
| [B00424](#b00424) | `ONL_D2_R4/infinite.csv` | 12 | r, tol, N, tail, previous_tail |
| [B00425](#b00425) | `ONL_D2_R5/infinite_tail.csv` | 16 | r, tol, N, tail_norm |
| [B00426](#b00426) | `ONL_D2_R5/spectrum.csv` | 189 | d, l, multiplicity, g, a, c, b, lambda_min, lambda_max, relative_scaled_error |
| [B00427](#b00427) | `ONL_D2_R5/star_spectrum.csv` | 48 | j, branch, eigenvalue, center_weight |
| [B00428](#b00428) | `ONL_D2_R5/checks.csv` | 426 | test, error, tolerance, pass |
| [B00429](#b00429) | `ONL_D2_R5/dynamics.csv` | 10 | stochastic, steps, rms_error, norm_error, center_probability_truncated |
| [B00430](#b00430) | `ONL_D2_R6/rigged.csv` | 5 | epsilon, test_function_integral, L2_norm |
| [B00431](#b00431) | `ONL_D2_R6/fock.csv` | 5 | N, full_CCR_defect, interior_defect |
| [B00432](#b00432) | `ONL_D2_R6/infinite_chain.csv` | 18 | T, N, error_vs_128, analytic_bound, integrated_residual_approx |
| [B00433](#b00433) | `ONL_D2_R6/inventory500_R6.csv` | 500 | domain, no, topic, prior_method, prior_status, new_method, status, test_ids, note, R2_test_families, R2_status, R3_test_ids, R3_status, R2_or_R3_status, regression_status, same_record, R6_evidence, R6_status |
| [B00434](#b00434) | `ONL_D2_R6/order.csv` | 20 | a_deg, b_deg, path_difference, angle_deg |
| [B00435](#b00435) | `ONL_D2_R6/projectors.csv` | 56 | n, rank, speed, residual_norm, correction_norm, leakage, bound, corrected_leakage |
| [B00436](#b00436) | `ONL_D2_R6/checks.csv` | 740 | family, error, tolerance, passed |
| [B00437](#b00437) | `ONL_D2_R6/rotating_metric.csv` | 20 | d, omega, g00, direct_determinant, factorized_determinant, direct_norm, factorized_norm |
| [B00438](#b00438) | `ONL_D2_R6/stochastic.csv` | 36 | sigma, steps, method, RMS_error, mean_norm_sq |
| [B00439](#b00439) | `ONL_D2_R6/berry.csv` | 24 | colatitude_deg, steps, phase_rad, exact_mod_2pi, error |
| [B00440](#b00440) | `ONL_D2_R6/pulse.csv` | 55 | angle_deg, duration_s, rate_rad_s, hamiltonian_eV, transition, FS_angle_deg |
| [B00441](#b00441) | `ONL_D2_R6/noncommuting_stochastic.csv` | 7 | steps, RMS_vs_fine, RMS_order_difference, max_norm_sq_error |
| [B00442](#b00442) | `ONL_D2_R6/all_checks.csv` | 933 | family, error, tolerance, passed |
| [B00443](#b00443) | `ONL_D2_R6/multi_source.csv` | 15 | n, sectors, speed, transport_norm, sum_speed_sq, HS_sq |
| [B00444](#b00444) | `ONL_D2_R6/rank_jump.csv` | 24 | n, rank_before, rank_after, norm_jump, loss_if_shrinking |
| [B00445](#b00445) | `ONL_D2_R6/extra_checks.csv` | 85 | family, error, tolerance, passed |
| [B00446](#b00446) | `ONL_D2_R6/nonlinear.csv` | 24 | omega, nonlinear, connection, error, norm_error, nfev |
| [B00447](#b00447) | `ONL_D2_R6/moments.csv` | 108 | internal_dimension, external_dimension, depth, rank, expected |
| [B00448](#b00448) | `ONL_D2_R6/joint.csv` | 108 | n, lambda_nl, steps, omega, RMS_lab_error, max_norm_sq_error |
| [B00449](#b00449) | `ONL_D2_R6/joint_checks.csv` | 108 | family, error, tolerance, passed |
| [B00450](#b00450) | `ONL_D2_R7/exhaustive.csv` | 160 | test, n, delta, switch_weight, cost, optimum, loss, passed |
| [B00451](#b00451) | `ONL_D2_R7/moving.csv` | 24 | n, rate, nonlinear, seed, error, bound, omitted_transport_error, switches, passed |
| [B00452](#b00452) | `ONL_D2_R7/history.csv` | 6912 | scenario, n, steps, seed, nonlinear, tolerance, switch_weight, full_runtime_s, full_gate_pairs, method, step, rank, switches, local_loss, certificate, gate_pairs |
| [B00453](#b00453) | `ONL_D2_R7/benchmark.csv` | 72 | scenario, n, steps, seed, nonlinear, tolerance, switch_weight, full_runtime_s, full_gate_pairs, method, rank_avg, rank_max, switches, cost, gate_pairs, runtime_s, error, bound, norm_balance_error, delta, passed |
| [B00454](#b00454) | `ONL_D2_R8/adaptive_tests.csv` | 396 | task, n, seed, step, method, rank, switches, cost, error, bound, passed, runtime_ns, baseline_cost |
| [B00455](#b00455) | `ONL_D2_R8/all_catalog_tests.csv` | 1051 | group, algorithm, case, method, status, passed, elapsed_ns, detail |
| [B00456](#b00456) | `ONL_D2_R8/extra_tests.csv` | 108 | group, algorithm, case, method, status, passed, elapsed_ns, detail |
| [B00457](#b00457) | `ONL_D2_R8/inventory.csv` | 101 | group, algorithm, tests, passed, status, failures |
| [B00458](#b00458) | `ONL_D2_R8/inventory_final.csv` | 101 | group, algorithm, tests, passed, status, failures |
| [B00459](#b00459) | `ONL_D2_R8/method_checks.csv` | 81 | method, case, error, bound, passed |
| [B00460](#b00460) | `ONL_D2_R8/monte_carlo.csv` | 20 | case, plain, controlled, plain_var, controlled_var |
| [B00461](#b00461) | `ONL_D2_R8/portfolio_optimum.csv` | 80 | case, cost, exhaustive, passed |
| [B00462](#b00462) | `ONL_D2_R8/sorting_benchmark.csv` | 36 | case, n, span, chosen, elapsed_ns, passed, tim_ns, numpy_ns, count_ns |
| [B00463](#b00463) | `ONL_D2_R8/tests.csv` | 943 | group, algorithm, case, method, status, passed, elapsed_ns, detail |
| [B00464](#b00464) | `ONL_D2_R9/dynamic_metric_bounds.csv` | 78 | omega, g, t, leak, bound, integral_R |
| [B00465](#b00465) | `ONL_D2_R9/checks.csv` | 868 | group, test, case, error, tolerance, passed |
| [B00466](#b00466) | `ONL_D2_R9/leakage.csv` | 63 | d, g_scale, t, coupling_norm, computed, analytic |
| [B00467](#b00467) | `ONL_D2_R9/star_metric.csv` | 21 | d, g_scale, coupling_norm, aggregate_distance, leaf0_distance, leaflast_distance, leaf_pair_distance |
| [B00468](#b00468) | `ONL_D1_YENI/auxiliary_jet.csv` | 36 | g, eta, q, C, V, dV, Vpp, dC |
| [B00469](#b00469) | `ONL_D1_YENI/mass_time_scaling.csv` | 8 | vev_ratio, mass_GeV, proper_time_ratio, one_minus_beta, trace_ratio |
| [B00470](#b00470) | `ONL_D1_YENI/Fock_GR_Galerkin.csv` | 15 | n, g, t_to_a2, H_initial, H_final, norm_error, constraint_error, continuity_error, edge_probability, min_NEC |
| [B00471](#b00471) | `ONL_D1_YENI/stochastic_density.csv` | 36 | r, sigma, pQ, pC, pMiddle, purity, energy, noise_energy |
| [B00472](#b00472) | `ONL_D1_YENI/GR_jet_evolution.csv` | 11 | g, eta, H_final, dH_dg, efolds, defolds_dg, finite_diff_max_error, H_min, max_H_increase |
| [B00473](#b00473) | `ONL_D1_YENI/replay/ONL_DENEY1/semiclassical_finite.csv` | 9 | ﻿n, g, t_to_a2, H_initial, H_final, rho_initial, rho_final, max_norm_error, max_constraint_error, max_conservation_error, max_Fock_edge_probability |
| [B00474](#b00474) | `ONL_D1_YENI/phase_reassessment.csv` | 11 | a, f, phase_deg, old_phase_deg |
| [B00475](#b00475) | `ONL_D1_YENI/one_way.csv` | 15 | n, k, forward, backward, abs_diff |
| [B00476](#b00476) | `ONL_D1_YENI/spectral_precision.csv` | 108 | m, g, p, stable, reference, relative_error |
| [B00477](#b00477) | `ONL_D1_YENI/barrier_jet.csv` | 21 | E, B, log10_T, log_derivative_B, underflow_float |
| [B00478](#b00478) | `ONL_D1_YENI/Wilson_multimode.csv` | 64 | mu, g, modes, rank, det, min_eig |
| [B00479](#b00479) | `ONL_D1_YENI/loop_jet.csv` | 36 | g, p2, deltaK, dK_dp2, Z0, ratio_derivative_to_Z0 |
| [B00480](#b00480) | `ONL_D1_YENI/infinite_schur.csv` | 48 | r, x, N, tail_error, bound |
| [B00481](#b00481) | `ONL_D1_YENI/checks.csv` | 1294 | group, test, error, tolerance, passed |
| [B00482](#b00482) | `ONL_D1_YENI/structure_checks.csv` | 8 | d, coupling, internal_distance, rank_projection_defect, rot_generators |
| [B00483](#b00483) | `ONL_D1_YENI/heat_kernel.csv` | 30 | compact_dimensions, u, spectral_dimension |
| [B00484](#b00484) | `ONL_D1_YENI/cycle_reassessment.csv` | 12 | a_bounce, s, period_Gyr, NEC_bounce_scaled, NEC_turn, cs2_turn, cs2_bounce, root_residual_scaled |
| [B00485](#b00485) | `ONL_D1_YENI/inventory500.csv` | 500 | domain, no, topic, old_status, old_regression_same, new_R9_per_topic_status |
| [B00486](#b00486) | `ONL_D1_YENI/stochastic_energy.csv` | 5 | sigma, initial_energy, final_energy, noise_exchange, trace |
| [B00487](#b00487) | `ONL_D1_YENI/all_checks.csv` | 1558 | group, test, error, tolerance, passed, batch |
| [B00488](#b00488) | `ONL_D1_YENI/dynamic_source.csv` | 144 | r, t, rate, theta, p_out, bound, transport_error, direct_defect_abs_error, stable_defect |
| [B00489](#b00489) | `ONL_D1_YENI/extra_checks.csv` | 264 | group, test, error, tolerance, passed |
| [B00490](#b00490) | `ONL_D1_YENI/vacuum_recheck.csv` | 14 | N, mass_GeV, threshold, target, ratio, float_residual, relative_error |
| [B00491](#b00491) | `ONL_D1_YENI/relativistic_recheck.csv` | 24 | k, q, s_over_E2, relative_error, archive_error |
| [B00492](#b00492) | `ONL_D1_YENI/positive_spectral_completion.csv` | 108 | m_over_M, g, p_over_M, old, new, relative_difference, residue1, residue2, mass2_1, mass2_2, old_inverse_x2, new_inverse_x2 |
| [B00493](#b00493) | `ONL_D1_LITERATUR/loop_scales.csv` | 6 | M_GeV, matter_M4_over_ref, mixed_M6_over_Mpl2_ref, mixed_M8_over_Mpl4_ref |
| [B00494](#b00494) | `ONL_D1_LITERATUR/cutoff.csv` | 15 | a_initial, a_final, GB, late_limit |
| [B00495](#b00495) | `ONL_D1_LITERATUR/FLRW_flux.csv` | 32 | L, a_initial, a_final, OmegaLambda, GB, GB_boundary, Delta, Delta_squared_reconstructed, GB_asymptotic, rel_constraint_error |
| [B00496](#b00496) | `ONL_D1_LITERATUR/moving_mean.csv` | 20 | n, t, mean, derivative, connection, missing_connection_error |
| [B00497](#b00497) | `ONL_D1_LITERATUR/phase_history.csv` | 12 | a_transition, a_final, pre_fraction, post_residual_per_unit_jump |
| [B00498](#b00498) | `ONL_D1_LITERATUR/checks.csv` | 195 | group, case, error, tolerance, passed |
| [B00499](#b00499) | `ONL_D1_LITERATUR/filter.csv` | 12 | n, m, zero_mode, first_mode, max_mode |
| [B00500](#b00500) | `ONL_D1_LITERATUR/projection.csv` | 25 | n, shift_exponent, error |
| [B00501](#b00501) | `qec_kod_tarama/bayes.csv` | 18 | code, p2, policy, cycles, N, Ncal, time_mean_us, bare, logical, se |
| [B00502](#b00502) | `qec_kod_tarama/circuit.csv` | 81 | code, p2, policy, cycles, N, time_mean_us, bare, logical, strict, se |
| [B00503](#b00503) | `qec_kod_tarama/flag.csv` | 56 | flag, p2, policy, cycles, N, Ncal, time_mean_us, bare, logical, se |
| [B00504](#b00504) | `qec_kod_tarama/ideal.csv` | 336 | regime, t, pg, code, bare, ideal, optimal, raw, qmax_eta99, qmax_eta100 |
| [B00505](#b00505) | `qec_kod_tarama/readout.csv` | 40 | p, policy, q, r1, r2, mean_single, max_mean_1, max_mean_2, max_mean_4, max_mean_6 |
| [B00506](#b00506) | `qec_kod_tarama/readout_correlation.csv` | 8 | rho, policy, q, mean_reads, N, se |
| [B00507](#b00507) | `qec_kod_tarama/robust.csv` | 12 | rho, policy, cycles, N, Ncal, time_mean_us, bare, logical, strict_no_perfect_terminal, se |
| [B00508](#b00508) | `qec_kod_tarama/single_fault.csv` | 11 | flag, positions, gates, single_faults, unavoidable_bad, ambiguous_records, first_order_coefficient |
| [B00509](#b00509) | `qec_kod_tarama/ust_field.csv` | 96 | lambdaO, portal, t, gOm, var, code, full, optimal, sym, symoptimal, bare |
| [B00510](#b00510) | `onl_gr_linear_nonlinear/flrw.csv` | 7 | quartic_fraction_initial, t_a2, rho_ratio, H_ratio, w_log_average, max_constraint_relative, rho_ratio_tolerance_difference |
| [B00511](#b00511) | `onl_gr_linear_nonlinear/lorentz.csv` | 10 | epsilon, reference, direct, stable, stable_rel_error |

### 5.5. Ana 500 başlık ve 101 algoritma erişim noktaları

Aşağıdaki kaynaklar tam envanterdir; her bir satır B bloğunda özgün hassasiyetiyle bulunur. Raporlarda “kapsam” olarak tanımlanan kayıtlar çözülmüş problem değildir.

- [B00301](#b00301) — A07: `results.csv`
- [B00302](#b00302) — A10: `onl_secim_teorisi/100_area_audit.csv`
- [B00310](#b00310) — A14: `inventory.csv`
- [B00312](#b00312) — A15: `onl_gr_200/math100_GR_map.csv`
- [B00313](#b00313) — A15: `onl_gr_200/GR200.csv`
- [B00324](#b00324) — A16: `onl_qft_200/math100_QFT_map.csv`
- [B00325](#b00325) — A16: `onl_qft_200/QFT200.csv`
- [B00339](#b00339) — D1-01: `ONL_DENEY1/inventory500.csv`
- [B00350](#b00350) — D1-02: `ONL_DENEY1_R2/inventory500.csv`
- [B00387](#b00387) — D2-01: `ONL_D2_R1/inventory500.csv`
- [B00394](#b00394) — D2-02: `ONL_D2_R2/inventory500.csv`
- [B00411](#b00411) — D2-03a: `ONL_D2_R3/inventory500.csv`
- [B00433](#b00433) — D2-06: `ONL_D2_R6/inventory500_R6.csv`
- [B00455](#b00455) — D2-08: `ONL_D2_R8/all_catalog_tests.csv`
- [B00457](#b00457) — D2-08: `ONL_D2_R8/inventory.csv`
- [B00458](#b00458) — D2-08: `ONL_D2_R8/inventory_final.csv`
- [B00485](#b00485) — D1-F: `ONL_D1_YENI/inventory500.csv`

## 6. Makine okunabilir tam manifest ve geri yükleme

Aşağıdaki JSONL her arşiv üyesi ve ek kaynak için özgün yol, byte sayısı, SHA-256, kaynak türü ve B kimliğini içerir. `project-text-extract` özgün proje dosyasının SHA-256 özeti değil, bu turda alınan metnin özetidir.

