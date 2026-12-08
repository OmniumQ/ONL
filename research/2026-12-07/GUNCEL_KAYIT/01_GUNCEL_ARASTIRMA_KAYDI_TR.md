# ONL — Birleşik kaynak, araştırma ve kapanış kaydı

Tarih: 7 Aralık 2026 | Araştırmacı: Niyazi ÖCAL
Arşiv kimliği: ONL-COMPLETE-20261207-02

Bu metin konuşmaların kronolojik teknik derlemesidir; kelimesi kelimesine sohbet dışa aktarımı değildir. Mevcut özgün MASTER, raporlar, kodlar ve önceki ZIP dosyaları değiştirilmeden ayrı saklanır. Burada yeni deney yapılmaz. Sayısal sonuçlar özgün hesaplama dosyalarının bildirdiği sonuçlardır; bu arşivleme sırasında yeniden çalıştırılmamıştır.

## 1. Güncel yetki ve kapsam

Deney 1–10 KAPALI. UST, tarihsel QEC araştırmaları KAPALI. ONL ana matematiksel araştırması AÇIK, ancak yeni deney ve hesaplama otomatik başlatılmaz. Son araştırma kararı: İleri uygulamalara geçmeden ONL temel aritmetiğini kurmak. Önceki çalışmalar iptal edilmemiştir; olumlu ve olumsuz sonuçları referans olarak korunur. ONL-AR yeni deney olarak açılmamıştır.

## 2. Kurucu tanımlar ve ayrımlar

- ONL: Omnium Number Line. Tek merkez Ω₀; −0 ve +0 ayrı uzaysal merkezler değil, aynı merkezin yönlü içsel durumlarıdır. Kaynak Sayı bütün sayı türlerinin koşullu temsillerini kapsayan aday kurucu yapıdır; sayısal sıfır, sıradan sonsuzluk veya ücretsiz hesaplama oraklı değildir.
- ONL-UCM: Unified Computational Mathematics; doğrusal, doğrusal olmayan, birleşik, sembolik, analitik, sayısal, klasik, kuantumsal, Boole, değişmeli/değişmeli olmayan, geometrik, topolojik, çok boyutlu ve kaynak seçimli yöntemleri kapsayan araştırma mimarisi. 44 hesaplama biçimi araştırma kapsamı; her deneyde tamamının çalıştırıldığı anlamına gelmez.
- ONL-AS: Adaptif kaynak seçimi. ONL-UCM-P: doğrulanmış koşullu matematiksel kazanımlar. ONL-UCM-N: sınırlar, karşı örnekler, yanlış genellemeler, maliyetler. İkisi birlikte yeni model seçimine geri beslenir.
- SE (Source Element): Kaynak Element. Deney 8'de Omnium fiziksel nesne adı yerine SE tercih edildi; E₀ (0. Element) özel sıfır parametreli durum hipotezi. SE'nin uzay-zaman dokusu olduğu önerisi fiziksel olarak doğrulanmadı. Başlangıç yapısının var olduğu, niteliğinin bilinmediği kabul edildi; yokluk veya sıfır olarak tanımlanmadı.
- ONL-S: ONL Uzayı. Sonsuz, sınırsız, temel geometrisi/topolojisi/boyutu bilinmeyen; koşula göre çok hızlı mikroskobik dinamik dönüşüm hipotezi. Fiziksel boyut ile Hilbert boyutu ayrı. GR geçerlilik alanında korunur. QFT eğri uzay-zamanda da kurulabilir; yalnız Minkowski/Fock ile sınırlandırılmaz. Tam GR+QFT birleşimi kanıtlanmadı.
- ONL-NULL aritmetik sıfır DEĞİLDİR. Bir kaynak nesnesi N≠0, belirli koşul/ölçümde πχ(N)=0 olabilir; başka koşullarda farklı izdüşüm olasılığı modelle belirlenir. Lorentz null, veri tabanı NULL, bilinmeyen, aritmetik 0, sıfır operatörü, sıfır beklenti ve kaynak kimliği ayrı kavramlar. Her sıfırın içsel bilgi taşıdığı varsayılmaz.
- Kullanıcı: 0 çifttir, Kaynak Sayı tektir. 0=2·0 klasik sonuçtur. Kaynak'ın tekliği tek merkez olarak kabul edilir; aritmetik tekliği (2k+1) ayrıca tanım gerektirir.

## 3. Deneyler ve tarihsel kayıtlar

| Deney | Alan | Son durum | Korunan sonuç/sınır |
|---|---|---|---|
| 1 | GR+QFT | Kapalı | Koşullu EFT ve referans modelleri; tam birleşim yok |
| 2 | ONL matematiği, ONL-AS | Kapalı | Kaynak cebiri, hata/optimizasyon sertifikaları |
| 3 | Karmaşıklık, P–NP | Kapalı | Koşullu kaynak seçimi, alt sınırlar; P–NP çözülmedi |
| 4 | Langlands | Kapalı | Sonlu Hecke ve deformasyon modelleri; genel ispat yok |
| 5 | Riemann | Kapalı | Sonlu moment ve kuyruk denetimleri; RH ispatı yok |
| 6 | Hilbert 16 | Kapalı | Kısıtlı limit çevrim modelleri; genel problem çözülmedi |
| 7 | Navier–Stokes | Kapalı | Sonlu süreli koşullu artık/hata ve kaynak seçimi; düzenlilik ispatı yok |
| 8 | SE ve E₀ | Kapalı | Kuantum aday modelleri; fiziksel SE varlığı doğrulanmadı |
| 9 | ONL-S ve NULL | Kapalı | Geometrik ve spektral kaynak modelleri; fiziksel uzay-zaman türetilmedi |
| 10 | ONL Algorithms | Kapalı | ONL-SORT v1.0; aynı hedefte koşullu performans, özgünlük ve kuantum hızlanması kanıtlanmadı |

Amaç Millennium problemlerini çözdüğünü ilan etmek değil; problemlerden ve karşı örneklerden ONL matematiğini geliştirmek için bilgi çıkarmak. Klasik matematik ve fizik yasaları geçerlilik alanlarında korunur. Kapalı deneylerin sonuçlarını kullanmak onları yeniden açmak değildir.

## 4. Deney 9'dan ONL-NULL ve dengeye geçiş

D9 R3: H=[[A,g√ω G],[g√ω G,A+ωI]]; Schur indirgemesi H_eff(z)=A+ωg²G(zI−A−ωI)^−1G. Sabit z,A,G,g altında ω→∞ için A−g²G². Hızlı sektörün uyarılması azalırken bu seçili ölçeklendirmede etkin katkı korunabilir. Sabit kuplaj için aynı sonuç zorunlu değil. Geometrik aday a(t)=exp[(κ/ω)sin ωt], R=6[−κω sin ωt+2κ² cos² ωt], tam çevrim ortalaması 6κ²; küçük metrik farkına rağmen eğrilik etkisi kalır. Anlık eğrilik büyümesi, null enerji koşulu sorunu. İki model tam öz-tutarlı GR+QFT değil. R3 ham kod ve CSV'ler ayrı korunur. R4: Lorentz null vektörler, k=(1,1,0,0), l=(1,−1,0,0), g(k,k)=g(l,l)=0, g(k,l)=−2, g(ak+bl,ak+bl)=−4ab. Standart bilinen geometri; yeni fizik kanıtı değil.

Kullanıcı temel yapının bilinmemesini insanın biyolojik bilişsel kapasitesi ve hesaplama sınırlarıyla ilişkilendirdi; kuantum zihni/işlemciyle daha iyi anlaşılabileceğini hipotez olarak sundu. Kesin neden veya gelecekte çözüm garantisi değildir.

D9 kapandıktan sonra NULL bilgisi ana ONL-UCM'ye aktarıldı. Kaynak cebiri R(E)=K⊕E, (a,u)(b,v)=(ab,av+bu). İkinci mertebe R₂=K⊕E⊕Sym²(E), çarpım (ab,av+bu,aq+bp+u⊙v). Kesilmiş jetler, türevler, çapraz terimler. Sıfır izdüşümündeki bilgi kaybını önleme.

Ortak ölçüt π(A)=π(B) ⇏ A=B. F ancak π'nin her lifinde sabitse yalnızca π üzerinden hesaplanabilir. Bu bilinen faktörleşme ilkesinin ONL'deki kullanımıdır. 12 null vektör, 4096 kombinasyon, 3288 sıfır olmayan norm karesi, rank 4 tarihsel bildirimi tam ham veri olmadan doğrulanmış sayı olarak kullanılmamalı. B_ij=g(v_i,v_j), null v_i'nin tüm Boole seçimlerinde etkisizliği için B_ij=0 bütün j. Gram rankı ≤d.

S=0 tarihsel UST denge önerisi, yeni temsil S_ONL∈NULL, π(S_ONL)=0. İçsel u varsa S_ONL=(0,u). NULL etiketi gerçek cebirsel sıfırla özdeş değildir. Her denge durumu zorunlu olarak sıfır olmayan içsel bilgi taşımayabilir; eski denge integralinin evrensel fizik yasası olduğu kanıtlanmadı. Bell saf durum S_AB=0, S_A=S_B=ln2, I=2ln2. Korunum ve saflık kavramları aynı değildir.

Çok mertebeli kaynak seçimi: K_r(A)=(π(A),M₁,...,M_r), M'ler türev/moment/etkileşim. Sıfır birinci gözlem kaynak elemek için yeterli değildir. Ancak gereken mertebe hedefe bağlıdır; sonlu mertebe genel garanti vermez. Pauli X,Y için |0> durumunda ortalamalar 0, XY beklentisi i, komütatör 2i. Gauss modu X=(a+a†)/√2 için tek moment 0, çift moment (2n)!/(4ⁿn!). Boole s₁s₂s₃ için tek ve ikili sıfır etkiler üçlü etkileşimi gizler. Öklid normu sıfırsa v=0, izdüşüm sıfırsa bu zorunlu değildir.

Fibonacci: F~₀=ε, F~₁=1, F~ₙ=Fₙ+εFₙ₋₁ (n≥1); Cassini farkı (−1)ⁿ(1−ε−ε²). Skaler Fibonacci değişmez. Sonraki doğrulama arşivi 100 indeksi kontrol etti. Altın oran UST kurucu sabiti olarak yeniden kullanılmaz.

## 5. ONL-SIM — kaynak tabanlı indeksleme

Kullanıcı: birinci yıl başlarken tamamlanmış yıl 0; sayılan sıra ile geçen süre farklı. Model I=(S,o,n,r,θ,h,q,χ), r=n+1, x=o+(n+θ)h. n tamamlanan adım, r sıra, θ kesir, q dönem, o referans, h ölçü birimi/adım, χ sözleşme. Takvim etiketi ayrı; Miladi yıl 0 yok. Başlangıç 0, dönem sıfırlanması, NULL, bilinmeyen, toplam denge ayrılır.

Gerçek dünya örnekleri: CWE-193 off-by-one; OpenSSL CVE-2007-5135/CVE-2022-3602 sınır sorunları; GPS hafta sayacı 1024 haftada taşar, W=1024q+r, 619315200 s dönem; Mars Climate Orbiter birim hatası (aynı hata sınıfı değil); RFC8439 ChaCha20 blok 0 ve 1 rol ayrımı; AES blok kapsaması ceil(L/16), dolgu ayrı; kapalı uçlu ağ h=L/(N−1); tek yönlü cΔt; kübit dönüşünde bir eksik kapı sin²(π/(2N)). Blok/GPS/ağ 9193 doğrulanmış aritmetik test; önceki 9208 toplamı doğrulanmamış ek sayım içerir. Üretim OpenSSL/GPS donanım testi veya kriptografik kırma yok. ONL-SIM bilinen tür, sınır, referans ve indeksleme yöntemlerini ortak çatıya alır.

İlk ek arşivi ONL-UCM-ADD-20261207-01 olarak korunur. Daha güçlü yöntemlere karşı üstünlük gösterilmemiştir. Kullanıcının 'büyük açıklardan biri' değerlendirmesi araştırma motivasyonudur; yeni güvenlik açığı veya temel matematik hatası keşfi olarak kaydedilmez.

## 6. Algoritmalar: klasik referans R1 ve Deney 10

Önce ONL_ALGORITMA_R1: klasik algoritmaların kaynak gruplama, birleşik anahtar, paralel kenar indirgeme ve Pareto durumlarıyla optimize edilmesi. Sıralama, arama, Dijkstra, 0/1 knapsack. Kullanıcı bunun ONL'nin kurucu cebiri değil mevcut Boole/klasik paradigma olduğunu belirtti; asistan kabul etti. R1 yalnız klasik referans; hız oranları bağımsız ONL matematiği üstünlüğü değildir. Sentetik veriler; sıralama ucuz anahtarda yavaşlayabilir; hash ön işleme/bellek maliyeti; sıfır ağırlıklı kenar ile olmayan kenar ayrı; paralel kenar indirgeme yalnız mesafe hedefinde; Pareto bazı yoğun durumlarda yavaş.

Deney 10 ONL Algorithms açıldı. R0: Z/R[ε]/(ε³) kaynak A=a+bε+cε²; ilk farklı katsayıya göre toplam sıra, SIM kayıt indeksi eşitliği çözer. Rank r_i=Σ_{j≠i}1(A_j≺A_i), sıra r_i+1; O(n²). Klasik lex/rank sort benzerliği. R1–R8 aynı prototipe birleştirildi:
- R1 doğrusal jet Jχ(p)=p(χ)+p'(χ)ε+p''(χ)ε²/2.
- R2 H=Jχ(p)Jχ(q)+Jχ(q)².
- R3 Öklid ve Lorentz norm kareleri, kafes komşuluğu/topolojik bağlı bileşen.
- R4 2/4/8/16 boyutlu metrik denetimleri.
- R5 Boole aktivasyon ve Pauli komütatörleri.
- R6 dört girdili tersinir sıralama ağı, önceden klasik hesaplanan rank kodları, 13 kübit eşdeğeri; 8192 baz, 256 giriş, 1296 rank kodlu giriş, 8 süperpozisyon; gerçek QPU ve uçtan uca kuantum hızlanması yok.
- R7 bütünleşik ONL-SORT: eşit ön ek sınıflarını rafine et, tekil grubu bırak, tam eşitlerde girdi sırası. Anahtar (J,H,G_E,G_L,T,v,Q,i); öncelikler ve topoloji deney seçimi, evrensel değil.
- R8 aynı hedefte tam anahtarlı sorted (A), önbellekli kısa devre karşılaştırıcı (B), ONL gruplama (C). 4665 küçük ve 72 performans senaryosu, 224256 kayıt; 0 sıralama uyuşmazlığı. 1345536 yerine 857992 anahtar çağrısı (%36,23 azalma); B de aynı çağrı sayısı. Medyan A/C 1,20, B/C 1,55; en yüksek A/C 21,30; salt tamsayı sıralama 4,29–11,60 kat daha yavaş bildirildi. Sabit anahtar/boyut/kelime ve beklenen hash maliyetinde O(n log n), O(n) ek alan; karşılaştırmalı alt sınır aşılmadı. Bellek ölçülmedi. 44 yöntemin tümü uygulanmadı.

Deney 10 kapandı (R0–R8 kapalı). Çalışan prototip onl_sort.py ve orijinal kod/CSV/JSON dahil. Donanım yorumu: CPU/RAM klasik temsili ilave maliyet getirir, yoğun n-kübit durum vektörü 16·2ⁿ bayt (complex128). QPU tüm genlikleri okunabilir kılmaz, veri hazırlama/ölçüm/hata düzeltme maliyeti vardır. GPU/FPGA/ASIC/QPU/QRAM adayları, henüz performans iddiası değil. Klasik donanımın yavaşlıkta tek neden olduğu kanıtlanmadı.

## 7. ONL-LAW-001 — Birinci kurucu yasa

Kullanıcının önerisi: 0/0→0, 1/1→1, 2/2→2 ve Kaynak/Kaynak→Kaynak gibi kaynak özdeşliği; ayrıca aynı skaler girdiler koşula göre 2,5,6 veya farklı değerler üretebilir. Bu, klasik bölme eşitliği olarak değil, yeni koşullu kaynak işlem önerisi olarak kaydedildi. Standart kuantum mekaniği de aritmetik bölmeyi değiştirmez.

**ONL-LAW-001 — Dinamik Kaynak ve Koşula Bağlı Matematiksel İşlem Yasası.** Her matematiksel değer Kaynak Sayı'nın koşula bağlı temsili olarak ele alınır; sonuç kaynak, durum, koşullar ve operatörün bütünleşik etkileşimiyle belirlenir. R=D_Ω₀(A,B,χ,Ψ,O). Aynı girdiler farklı tam koşullarda farklı sonuç verebilir. Kaynak özdeşliğinin seçildiği özel koşulda A⊘χ_id A=A; Ω₀⊘χ_id Ω₀=Ω₀. Klasik koşulda a⊘χ_class b=a/b (b≠0). Bu özel kaynak özdeşliği, klasik terslemenin AA⁻¹=I özdeşliğinden farklı bir operatör tanımıdır. Koşullar belirli, sonuç keyfî olmayan, deterministik/olasılıksal kurallar açık, sınanabilir ve klasik alt sistem korunur. Kullanıcı tarafından ONL kurucu aksiyomu olarak kabul edildi; bağımsız evrensel yasa ispatı değildir.

## 8. ONL-MT — dinamik çarpım ve cebir

v0.1: a⊕χb=a+b+χ, a⊗χb=(a+χ)(b+χ)−χ. 0χ=−χ, 1χ=1−χ, a⊖χ b=a−b−χ; a⊘χ b=(a+χ)/(b+χ)−χ, b+χ≠0. Tχ(a)=a+χ izomorfizması. χ=0 klasik. Örnek 2⊗χ2 için χ=−1,0,1,2,3 → 2,4,8,14,22. 2⊘χ2 için χ=−5,−4,−1,0,1 → 6,5,2,1,0; χ=−2 tanımsız. Burada birim eleman koşulla yer değiştirir, sıfıra bölme çözülmez. Sabit koşulda halka/cisim özellikleri uygun tabanda korunur. Karışık koşul işlemleri genel olarak birleşmeli değil: (2⊗₀2)⊗₁2=14, 2⊗₀(2⊗₁2)=16. Tχ→η(a)=a+χ−η geçişi ile taşınan yapı uyumu; aynı koşula taşıma şartı. ONL-SIM ile koşul geçmişi korunur.

v0.2: Rτ=R[ε]/(ε²−τ), (a+bε)(c+dε)=(ac+τbd)+(ad+bc)ε. π(a+bε)=a. τ<0 kompleks cebir, τ=0 dual cebir, τ>0 R⊕R. Sabit τ için bilinen cebirler; sınıflar birbirine izomorf değil. ε≠0, π(ε)=0, π(ε²)=τ; τ≠0 için π çarpımsal homomorfizma değil. Klasik skaler altcebir korunur. τ>0 için ε=√τ Z Hermit temsil; τ=0 için sıfır olmayan Hermit nilpotent yok; τ<0 Hermit kare olamaz. B=c+dε terslenebilir iff c²−τd²≠0, B⁻¹=(c−dε)/(c²−τd²).

ONL_LAW001_MT arşivi: 9317 sabit koşul, 55902 koşul geçişi (46200 doğrudan karma birleşme uyuşmazlığı), 78125 genişletilmiş kaynak, 21875 birleşik, 3388 ikinci mertebe, 3584 matris, 847 bölüm (770 geçerli,77 tanımsız), 64 baz dönüşümü, 21 vakum hesabı olarak önceki raporda bildirildi. Ham JSON ve kod esastır. Kontrollü çarpım 2,2 girdilerinde χ=−1,0,1,2 çıktıları 2,4,8,14; eşit olasılık ortalama 7 varyans21; ağırlıklı (.1,.2,.3,.4) ortalama9 varyans20,2. XOR tersinir devre, klasik ön hesap, kuantum hızlanması yok. Serbest alan osilatör modu Yχ=X²+2χX+(χ²−χ)I, E(Yχ)=1/2+χ²−χ, Var(Yχ)=1/2+2χ²; χ=0 ve1 eşit ortalama, 5 kat varyans. Tam etkileşimli QFT değil. Kullanıcı ONL'nin öncelikli bağlamını kuantum hesaplama/QFT olarak belirtti; GR ve klasik hesap geçerlilik alanında korunur.

## 9. ONL-QD — kuantumsal kaynak bölümü

Kullanıcının vurgusu: ONL-NULL 0 değildir; klasik sıfıra bölme değil, kuantumsal kaynak düzeyinde bölüm araştırılsın. N≠0 ve Tr(ρN)=0 mümkündür. N=Z için N⁻¹=N, N²=I, |+> ortalama 0. A=aN,B=bN ⇒ AB⁻¹=(a/b)I (b≠0). Rτ modelinde A=a+bε, B=cε ⇒ AB⁻¹=b/c+aε/(cτ), cτ≠0. Gerçek sıfır operatörü terslenemez; tekil kaynaklar ayrıca denetlenir.

ONL-QDρ(A,B)=Tr(ρ AB⁻¹), B terslenebilir. Sağ bölüm X B=A; sol bölüm B X=A, farklı olabilir. |+y> için E(X)=E(Z)=0, XZ⁻¹=−iY, ZX⁻¹=iY; beklentiler ±i, Hermit olmayan bölüm doğrudan reel gözlemlenebilir değil.

Sabit operatörler ve değişken durum: L>0, k=L+1, B=diag(1,−1/k,1/k,−1), A=I−kB², Q=AB⁻¹=diag(−L,−L,L,L). p=((1−α)/(k+1), k(1−α)/(k+1), kα/(k+1), α/(k+1)), α∈[0,1], |ψ>=√p. E(A)=E(B)=0; E(Q)=E(B⁻¹)=L(2α−1), Var(Q)=L²−E(Q)². L=6 için α=0,1/4,1/2,7/12,2/3,11/12,1 → −6,−3,0,1,2,5,6. Tek ölçümde yalnız ±6; 5 beklentidir, deterministik ölçüm sonucu değildir. Koşul tasarlanır, bilinmeyen bilgi üretilmez. Aynı terslenebilir operatörün kendi gerçek tersine bölümü I kalır.

Ters filtre K=B⁻¹/k, R=√(I−K²), U=[[K,R],[R,−K]], üniter. Yardımcı kübit 0 ile başarı P=(k²−k+1)/k², L=6 için 43/49. Filtre normalize terslenmiş durumu hazırlar, bölüm beklentisini doğrudan ölçmez. Gerçek QPU yok. Kaynak hazırlama ve koşul sayısı maliyetleri vardır.

Özgün ONL_QUANTUM_DIVISION kod/CSV/JSON: 31213 cebirsel örnek, 29498 geçerli,1715 tekil; 78 sıfır izdüşümlü payda/koşul çiftinin72'si terslenebilir; 636 kuantum durumunda hem 0/0 hem 1/0 görünümünde kaynak bölümü; sayısal farklar ~10⁻¹⁵. Bunlar standart operatör cebiri ve Born kuralı ile sonlu boyutlu aday model; aritmetik sıfıra bölme çözümü veya yeni QFT kanunu değildir.

## 10. ±6 spektral sınıfları ve ONL-SIM

Q=diag(−6,−6,6,6) için R=(Q+6I)/12=diag(0,0,1,1), spektral projektör. Negatif sektör indeks0/sıra1, pozitif sektör indeks1/sıra2; E(R)=α. Beklenen indeks kesin sıra değildir. Spektrum→indeks dönüşümü iki sınıfı ayırır; sınıf içindeki elemanları ayırmaz. ONL-SORT bağlantısı aday, Deney 10 tekrar açılmadı. Sıfır spektral referans, NULL/Kaynak ile özdeş değil. Bu, daha önceki sıra/miktar ayrımıyla ilişkili standart spektral matematik örneğidir.

## 11. Son metodolojik karar — ONL-AR

Kullanıcı: En baştan +,−,×,÷ işlemlerini ONL kapsamında kurmalıydık; ileri hesaplar ortak bir temel üzerine oturmalı. Asistan önceki metodolojik eksikliği kabul etti. ONL-AR (ONL Arithmetic / ONL Temel Aritmetiği) bir sonraki ana araştırma yönü olarak belirlendi, tamamlanmış aksiyomatik sistem değil. Eski araştırmaların yararlı kısıtları korunur.

Kurulum sırası: (1) tek kaynak merkezi, (2) sayı türleri, (3) ONL-NULL, (4) sıfır/birim/tek/çift, (5) eşitlik/özdeşlik, (6) toplama, (7) çıkarma, (8) çarpma, (9) bölme, (10) sıra ve indeks, (11) işlem öncelikleri, (12) tersler, (13) değişme/birleşme/dağılma, (14) koşul geçişleri, (15) doğrusal, (16) doğrusal olmayan, (17) değişmeli olmayan cebir, (18) diferansiyel/integral, (19) geometri/topoloji, (20) kuantum kaynak matematiği, (21) ONL-UCM bütünleşmesi. İki katman: klasik aritmetik korunur; kaynak aritmetiği ⊕,⊖,⊗,⊘ koşula bağlı. Eşitlik sayısal, kaynak, yapısal, koşullu, kuantumsal olarak ayrılır. Her işlem için tip, alan, sonuç uzayı, birim/sıfır, ters ve klasik izdüşüm koşulları belirtilmeli. İleri sonuçların otomatik olarak tutarlı hale geleceği iddia edilmez.

## 12. Arşivde korunacak epistemik sınırlar

ONL-NULL, ONL-SIM, ONL-LAW-001, ONL-MT, ONL-QD, ONL-AR ve ONL-SORT ortak araştırma mimarisi; kullanılan çok sayıda yöntem bilinen matematiksel yöntemdir. Özgünlük ve evrensel performans iddiası bağımsız inceleme gerektirir. Klasik aritmetik 0'a bölme, Millennium problemleri, fiziksel SE ve tam GR+QFT, gerçek QPU hızlanması çözümlenmiş/kanıtlanmış olarak kaydedilmez. Veri dosyalarının bütünlüğü matematiksel doğruluğun veya fiziksel gerçekliğin ispatı değildir. Eski kayıtlar kendi tarihindeki ifadelerle korunur; güncel durum ve sınırlamalar bu ekte önceliklidir.
