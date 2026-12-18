# ONL-X2 / R2 — Yüksek mertebeli birleşik kaynak teorisi

Araştırma sahibi: Niyazi ÖCAL · 6 Aralık 2026. Referans: ONL-X1 raporu §2,5–9; ONL-X2 R1 raporu §1–3; ONL-MASTER tek merkez ve içsel lif ilkeleri. R2 yeni bir aday gerçekleştirimdir, ONL aksiyomlarının zorunlu sonucu değildir. Deney 3 kapalı; kullanıcı ileride matematiksel gerekçe oluştuğunda yeniden açmanın önerilmesini istedi. Bu turda P–NP, UST, QEC ve diğer kapalı deneylere dönülmedi. Yeni X2 araştırması yalnız dört hedefe odaklanır.

## 1. Ortak Hilbert uzayı ve yüksek mertebeli cebir

E=ℓ²(N;C); tam tensör Fock uzayı H=⊕_{p≥0}E^{⊗p}, simetrik alternatif H_s=⊕Sym^p(E). Derece sıfır C'dir; Ω₀ geometrik tek merkez, derece sıfır vakum sektörü bir içsel temsil tercihidir. H_s, H'nin kapalı altuzayıdır. Mod projeksiyonu Q_N ilk N moda, kesit P_{N,k}=⊕_{p=0}^k Q_N^{⊗p} (yüksek derecelerde 0). D_nc=Σ_{p=0}^k N^p, D_s=binom(N+k,k). Geometrik boyut, aktif temel mod sayısı, toplam rank ve derece farklı parametrelerdir.

Bir a_p∈E^{⊗p} için L(a_p)z=a_p⊗z, derece yükselten sol çarpım. ||L(a_p)||=||a_p|| (vakumda eşitlik). Simetrik gerçekleştirim L_s=S L S, ||L_s||≤||a_p||; bunlar normalize edilmiş simetrik çarpım operatörleri, √(p+1) katsayılı standart sınırsız bozon yaratma operatörleri değildir. Tam uzayda L(a)L(b)=L(a⊗b); simetrikte simetrik ürünle uygun karşılık. P_{N,k} kesilmiş cebiri temsil eder; yalnız yükselten çarpımlarda derece kesme ideali korunur. Öz-eşlenik Hamiltonyenler L+L* içerir, bu yüzden nilpotent cebir ile Hamiltonyen operatör cebiri özdeş değildir.

C(a)=Σ_{p≥1}(L(a_p)+L(a_p)^*) için Σ||a_p||<∞ ise seri operatör normunda yakınsar ve C(a) sınırlı öz-eşleniktir. a'_p=Q_N^{⊗p}a_p, p≤k; diğerleri 0. 
$$\|C(a)-C(a')\|\le 2\sum_{p>k}\|a_p\|+2\sum_{p\le k}\|(I-Q_N^{\otimes p})a_p\|=:\Delta_a.$$
Dinamik a(t) için t'ye göre ölçülebilir ve düzgün toplanabilir üst sınırlar gerekir. Her p içindeki düşük ranklı tensör yaklaşımı b_p kullanılırsa 2Σ||a'_p-b_p|| eklenir. Sonlu boyutta ortonormal matricization için kesilen SVD tekil değerlerinin kare toplamının karekökü bu tensör norm hatasını verir; genel çoklu tensor-train kesmesinde her kesimin birikimi ayrıca kontrol edilmelidir. Yeni hesaplamada düşük-rank SVD yapılmamış, mod/derece projeksiyonu uygulanmıştır.

## 2. Değişmeli olmayan kuplaj

A,B sınırlı öz-eşlenik; iγ[A,B] öz-eşlenik (γ reel). Birleşik yavaş kuplaj C(t)=Σ C(a^(r)(t))+iγ[A(t),B(t)]. Yaklaşık A',B' için
$$\|[A,B]-[A',B']\|\le 2\|A-A'\|\|B\|+2\|A'\|\|B-B'\|.$$
İspat: fark=[A−A',B]+[A',B−B']; üçgen ve altçarpımsallık. Δ_C≤ΣΔ_a+2|γ|(Δ_A||B||+||A'||Δ_B).

Ortog. P, Q=I−P:
$$P[A,B]P-[PAP,PBP]=PAQBP-PBQAP.$$
İspat: iki çarpımda I=P+Q ekle. Norm ≤2||QAP||||QBP|| (A,B öz-eşlenik). Bu sınır geçici dış sektör etkileşiminin geri dönüşünü ölçer. R2 yaklaşık dinamiği P[A',B']P kullanır; [PA'P,PB'P] kullanılsa bu sınır |γ| ile çarpılıp sürüklenme artığına eklenir. Guard band ile önce gerçek çarpım sonra kesme uygulanır; her iki A,B sonlu derece artırıyorsa yeterli dış sektör tam olarak bilinir. Bu özdeşlik genel bir tensör ağının düşük rank garantisi değildir.

## 3. Sınırsız öz-eşlenik üretici ve etkileşim resmi

h e_j= j e_j (j=1,2,...) öz-eşlenik diagonal tek-mod operatörü; H0=dΓ(h). Kelime w=(j1,...,jp) için H0 e_w=λ_w e_w, λ_w=Σ j_l; vakum λ=0. Maksimal D(H0)={z:Σ λ_w²|z_w|²<∞}; diagonal gerçek çarpan öz-eşleniktir, sonlu destek çekirdektir. Sınırsızdır; P_{N,k} ile komüt eder. Sınırlı C(t), B_f,C_f öz-eşlenik, F(t,z), G(t,z) global Lipschitz (ve t'de ölçülebilir, sıfırda düzgün sınırlı); gerçek Hilbert uzayı olarak yorumlanır. Dε=-i(B_f cos(t/ε)+C_f sin(t/ε)); aynı Brownian, G Hilbert–Schmidt. Tam mild denklem
$$dX=[-iH_0X+F(t,X)+D_\varepsilon(t)X]dt+G(t,X)dW.$$
Mild anlamda serbest grup S(t)=exp(−itH0) ile varyasyon-sabitleri. Z=S(−t)X, \hat F(t,z)=S(−t)F(t,S(t)z), \hat G benzer, \hat D=S(−t)D S(t). Bunların Lipschitz sabitleri H0 normuna bağlı değildir. Picard ve Itô izometrisi ile sonlu T'de güçlü çözüm etkileşim resminde ve mild varlık-teklik asıl uzayda. Sınırsız üretici doğrudan Itô türevine sokulmamıştır. Genel zamana/duruma bağlı sınırsız üretici, keyfi domain değişimi, sınırsız yaratma operatörü ve stokastik U dönüşümü bu ispatın dışında.

## 4. Sınırsız üreticiyle hızlı dinamik

B_f,C_f, D(H0)'ı korusun, [H0,B_f],[H0,C_f] çekirdekte tanımlı ve sınırlı uzantıya sahip olsun (örnek sonlu destekli prefix katsayılarında doğrudan). K0(t)=−iε[B_f sin(t/ε)+C_f(1−cos(t/ε))].
$$\frac d{dt}(S(-t)K_0S(t))=\hat D(t)+iS(-t)[H_0,K_0(t)]S(t).$$
Güçlü integral ve çekirdekten uzatma ile
$$\hat K(t)=\int_0^t\hat D(s)ds,\quad \|\hat K(t)\|\le k_\varepsilon=\varepsilon(M_0+T M_c),$$
M0=||B_f||+2||C_f||, M_c=||[H0,B_f]||+2||[H0,C_f]||. M1=||B_f||+||C_f||. Örnek için [H0,L(a_p)]=L(h_p a_p) (h_p enerji toplamı), [H0,L*]=−L(h_p a_p)*; norm ≤2Σ||h_p a_p||. Bu yüzden sonsuz H0 normu yerine sonlu komütatör sabiti görünür. ε→0 sabit genlik; büyüyen genlik/hızlı difüzyon veya özel komütatör pompalaması dahil değildir.

## 5. Genel R2 birleşik stokastik hata teoremi

Yaklaşık etkileşim-resmi süreç Y, sabit-rank aralıklarda dY=b dt+σ_Y dW, rank geçişi Y^+=P^+Y^- (ya da aynı norm çerçevesinde verilen reset). Önceki R1 bağıntıları Z=(I−\hat K)\hat X−Y ile aynen uygulanır; burada \hat X=S(-t)X. r=\hat F(t,Y)−b(t,Y), s=\hat G(t,Y)−σ_Y(t,Y); r2=RMS(r), s2=RMS_HS(s). M=sup RMS(\hat X), F*=sup RMS(\hat F(t,\hat X)), G*=sup RMS_HS(\hat G(t,\hat X)). α tek taraflı Lipschitz, L ve β global Lipschitz; k=k_ε.
$$R_*=r_2+k[(L+M_1)M+F_*],\quad S_*=s_2+k(\beta M+G_*).$$
$$e=E\|Z\|^2,\quad e'\le c e+R_*^2+2S_*^2,\quad c=2\alpha+1+2\beta^2.$$
İspat: d((I−\hat K)\hat X)=(I−\hat K)d\hat X−\hat D\hat X dt; hızlı terim kısmen iptal olur. Sürüklenmede \hat F(\hat X)−\hat F((I−\hat K)\hat X)−\hat K(\hat F+\hat D\hat X)+r, difüzyonda benzeri. Young ve Itô izometrisi R1'deki gibi. Aralıklarda Grönwall; E_a RMS üst sınırı, h=t_b−t_a:
$$E_b^-\le\sqrt{e^{ch}E_a^2+\int_{t_a}^{t_b}e^{c(t_b-s)}(R_*^2+2S_*^2)ds},\quad E_j^+\le E_j^-+J_j,$$
J_j=RMS(Y^+−Y^-), E0=RMS(X0−Y0). Son bound ||X_T−S(T)Y_T||_L²≤E_T+kM. Deterministik C¹ üniter geometrik dönüşüm U(t) her iki sistemi aynı şekilde taşırsa norm korunur ve uygun geometrik bağlantı eklenir; rank değişimi ayrı reset. Dinamik tensör katsayıları ve doğrusal olmayan terimler aynı F'de eşzamanlıdır.

Özel F=−i(C(t)z+N(t,z)), yaklaşık P F'(t,Y) için sabit P H0 ile komüt eder. r2≤(Δ_C+κ_C)RMS(Y)+RMS(N(Y)−P N'(Y)), κ_C=||(I−P)C'P||. Difüzyon artığı s2=RMS_HS(G(Y)−PG'(Y)); hareketli P için ek ||Pdot Y||. Δ_C'nin açılımı cebir derece/mod/tensör ve değişmeli olmayan kuplaj kesmelerini içerir. Bu R2 dört hedefinin ortak formülüdür; norm alt sınırlarının hesaplanabilirliği varsayıma bağlıdır.

## 6. Genel yakınsama ve daha keskin özel sertifika

Sabit, iç içe P_n→I strongly, [H0,P_n]=0, normda düzgün yakınsayan C_n→C, global Lipschitz difüzyon/nonlinear yaklaşımları (tam çözüm boyunca L² artıkları sıfıra giden) olsun. Önce ortalama tam çözüm ile P_n'li ortalama çözümü karşılaştır. Artıkları tam çözüm boyunca yaz: (I−P_n)\hat F(t,\hat X), (I−P_n)\hat G(t,\hat X). Strong projeksiyon yakınsaması ve HS normunda dominated convergence ile bu terimlerin L²(Ω×[0,T]) integralleri sıfıra gider; katsayı farkları da varsayım gereği. Grönwall RMS→0 verir. ε→0 uniform sabitler altında ayrı ortalama sınırı ile birleştirilebilir. Dolayısıyla ||Q_n C P_n||→0 şartı gerekli değildir: bir unilateral shift için sınır normu sabit kalsa da sabit başlangıç durumunda yakınsama olabilir. Dinamik ranklar için R1/R2 sıçrama toplamının da sıfıra gitmesi gerekir. Genel bütün dinamik tensör rankları için uniform yakınsama iddiası yoktur.

Örneklerde norm koruyucu deterministik Hamiltonyen + bileşen bazında N_j(z)=g |z_j|²/(1+|z_j|²) z_j, Lipschitz L_N≤1.5g. Skaler faz gürültüsü dX=...−σ²X/2 dt+iσX dW (Itô); faz eşdeğerliği nedeniyle X=e^{iσW_t}x_det ve Y=e^{iσW_t}y_det aynı gürültüyle, rank projeksiyonu fazla komüt eder. RMS deterministik norm hatasına tam eşittir. Genel stokastik modelin bağımsız sayısal simülasyonu yapılmadı. Birim veya alt-birim normda ||N||≤g. Yavaş C(t) için C0=sup||C||. Etkileşim resminde yavaş üniter propagatör ile Duhamel ve \hat K parçalı integral:
$$E_{avg}\le e^{L_NT}k_\varepsilon[1+T(2C_0+M_1+g)].$$
Türevler için yavaş propagatör normu 1, \partial_s U(t,s) normu≤C0, tam hızlı z'≤C0+M1+g; Grönwall sadece nonlinear farkı büyütür. Kaynak kesmesi ve katsayı kesmesi için yavaş propagatör, residual ve rank jump:
$$E_{cut}\le e^{L_NT}\big[\|x_0-y_0\|+\int_0^T(\Delta_C+\kappa_C)ds+\sum_j J_j\big].$$
Örnekte diagonal nonlinear aktif uzayı koruyor, faz gürültüsü hata üretmiyor; bu nedenle ek nonlinear/difüzyon artık yok. Başlangıç vakum. Tam birleşik özel bound E_avg+E_cut. Bu özel sertifika genel stokastik teoremin yerine geçmez.

Rank küçülmesi için daha keskin sınır: önceki sabit P_old içinde R=P_old−(P_old∧P_new) (koordinat projeksiyonları komüt eder), S=P_old−R. R bölgesinin kendi H0, diagonal N, öz-eşlenik C blokları norm değiştirmez. d||R y||/dt≤||R C'(t) S|| ||Sy||≤||R C'S||. Böylece
$$J\le \min\{1,\|Ry(t_a)\|+\int_{t_a}^{t_b}\|RC'(s)S\|ds\}.$$
Seçilen örneklerde önceki genişleme başında R y=0 yapısal olarak; kuplaj bound'ı ile J≤0.065761 (tam), 0.053969 (simetrik) vs eski norm bound 1. Gözlenen J=.01070776 ve .00863343. Bunlar R1'den farklı modelde, norm koruyan özel koşullarda; R1'in genel stokastik sıçrama teoreminin yerine evrensel olarak kullanılmaz.

## 7. Hesaplamalar

run.py, Python 3 / NumPy / SciPy, OPENBLAS_NUM_THREADS=1. T=.4, h_j=j, g=.25, γ=.4, ω=7, σ=.5 (ortak faz), frekans f=1/ε=20,80,320. Tam kuplaj H(a0)+cos(7t)H(ac)+sin(7t)H(as)+iγ[A,B] (H(a)=L(a)+L(a)*); a0 derece 1 ve 2, ac derece 2, as derece 3; tüm katsayılar betikte. B_f,C_f hızlı, 1–2 derece. Sonlu mod desteği üç; sonsuz dereceli asıl model analitik, H0 gerçekten sınırsız. İnce referans N=3,k=6: tam 1093, simetrik 84 boyut; kaba k=5: 364,56. Referans dahil hepsi sonlu sayısal kesitlerdir, gerçek sonsuz çözüm değil. Approx N2,k2; N3,k3; N3,k4; adaptive (N2,k1)→(N3,k3)→(N2,k2) .1,.3 anlarında. DOP853 rtol=2e−10 atol=2e−12, max_step .025 veya .7/f. Sınır κ guard-band matrisinin blok normları ile hesaplanır; derece 3 band ve komütatör ara derece için yeterli. SVD normları double precision, interval arithmetic değil. İlk çalıştırmada CSV'ler yazıldı, JSON serialization NumPy int64 hatası oluştu; JSON dönüşümü düzeltildi ve bütün hesaplamalar yeniden başarılı çalıştırıldı. Son kod ve sonuçlar birlikte.

24 son nokta karşılaştırması (2 tür ×4 kesit ×3 frekans), 24/24 sonlu referans farkı analitik sonsuz-model hata üst sınırından küçük. Bunlar 24 bağımsız stokastik deney değildir; aynı yaklaşık çözüm üç frekansla karşılaştırılmıştır. Maksimum oran .07601609, k5-k6 referans farkı maksimum 4.82348e−5, norm hatası 3.23075e−14, faz özdeşliği hata 1.04083e−17. K5-k6 farkı yakınsama göstergesidir, kesin sonsuz-kesit veya zaman integrasyonu hata sertifikası değildir. Analitik teorem varsayımları altında sonsuz model için geçerlidir; sayısal kıyas yalnız sonlu referansla yapılmıştır. Komütatör sınır özdeşliği 8/8; seçilmiş tam Fock örneklerinde düzeltme sıfır, simetrik örneklerde .017,.0226667,.0255,.0272. Bu sıfır özel A,B ve kesitlere bağlıdır, genel iddia değildir. C0=.9098066256, M0=.4785677655, M1=.3392838828, M_c=.9003332408 (analitik üst sınırlar). results.csv 24 satır; residuals.csv 12 aralık kaydı; commutators.csv 8 ayrı özdeşlik karşılaştırması; summary.json.

## 8. Karar ve sonraki aşama

Dört R2 hedefi belirli açık varsayımlar altında birleştirildi. Genel sınırsız zamana/duruma bağlı üreticiler, keyfi dinamik tensör rank optimizasyonu, nonlineer topoloji/metrik, bağımsız çok boyutlu Wiener sayısal denetimi, Lean ve özgünlük incelemesi açık. Hata üst sınırı en fazla .076 oranla halen gevşek; kaynak seçiminin optimal olduğu gösterilmedi. Sonraki R3 adayı: state-dependent a posteriori leakage, norm koruyan yapıda enerji/degree ağırlıklı hata, ölçülebilir adaptif seçim ve gerçek maliyet karşılaştırması. Deney 3'e ancak genel Boole polinomu/NP-tam karar problemlerinde doğruluğu koruyan, kaynak maliyeti ve bit hassasiyeti dahil yeni algoritmik mekanizma gösterildiğinde dönülmesi önerilir. Bu bir ileride otomatik yürütme taahhüdü değildir. Bu turda Deney 3 açılmamıştır. Standart arka plan: full Fock bounded prefix creation, https://eprints.whiterose.ac.uk/151324/1/A.Daletskii_Plektons_RMP_AAM.pdf ; etkileşim resmi ve sınırsız Hamiltonyenler https://pmc.ncbi.nlm.nih.gov/articles/PMC9167226/ . Burada bağımsız literatür önceliği iddiası yoktur.
