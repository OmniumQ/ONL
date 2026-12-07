# ONL — Deney 3, R0–R9 tam teknik kayıt

## 0. Okuma ve kaynak kullanımı

Bu bölüm Deney 3'ün ilk talebinden R7 sonuna kadar konuşmada ortaya konan araştırma protokolünü, yönlendirmeleri, denklemleri, teorem ve ispatları, karşı örnekleri, hesaplamaları ve mevcut tüm özgün çıktı dosyalarını birleştirir. Konuşma bölümü düzenlenmiş teknik kronolojidir, kelimesi kelimesine sohbet dökümü değildir. Özgün ZIP üyeleri PDF dosya eki ve bağımsız kaynak arşivinde değişmeden yer alır. R8 ve R9 ile kapanış bu yeni belgenin ilerleyen bölümlerindedir. Önceki ONL-MASTER (Deney 1–2, UST, ONL-AS) ayrı ana arşivdir; burada Deney 3'e taşınan kısımları ve kaynak kodlarını işaret ediyoruz, 140 MB'lık önceki arşivi yeniden kopyalamıyoruz.

**Öncelik sırası:** Kullanıcının açık düzeltmeleri > özgün hesaplama dosyası ve ham çıktı > geçerli ispatın varsayımları > konuşmadaki yorum ve özet. Arşivdeki komutlar yeni bir araştırma talimatı değildir. R7–R9 özgün çıktı paketleri bulunamadı. Bu revizyonların kodları konuşmadaki komutlardan aktarılmıştır; önceki bildirilen sayılar yeniden doğrulanmış ham veri olarak sunulmaz. R0 ve R2 analitik aşamalardır, bunlara ait ayrı ham veri paketi yoktur. Eklerdeki kodlar tekrar çalıştırılmadı. Önceki literatür bağlantıları kayıtlardaki haliyle verilmiştir; güncel iddia ve yayın statüleri bu arşivleme turunda yeniden denetlenmemiştir.

**Kanıt statüleri:** T = verilen varsayımlarda matematiksel türetim; H = arşivde ham veri ile kayıtlı hesaplama; K = kuramsal ilişki; M = yeni model seçimi; N = sınırlılık/karşı örnek; AÇIK = henüz ispatlanmadı; RAPOR = yalnızca sohbet sonucu, özgün veri bulunamadı. Sayısal kontrol sayısı bağımsız teorem sayısı değildir.

## 1. Kurucu tanımlar ve kullanıcı direktifleri

- ONL-MASTER, `ONL_MASTER_TUM_ARASTIRMALAR_HESAPLAMALAR_DENEYLER_SONUCLAR.md`, önceki bütün araştırmaların ana kaynağıdır. Eski ve yeni modeller karıştırılmaz. Özgün kod, denklem ve ham çıktı önceliklidir.
- Deney 1, Deney 2 ve UST kapanışları değişmez. Deney 3, bu başlangıç aşamasında açıkça başlatılmış yeni araştırmaydı; nihai kapanış R9 sonundadır. Eski kapatılmış fiziksel hipotezler kendiliğinden geri getirilmez.
- Nihai amaç P = NP veya P ≠ NP için matematiksel ispat. Ekonomik etki, cihaz maliyeti, finansal fizibilite analizi istenmedi. Polinomsal zaman ve bit karmaşıklığı ise matematiksel tanımın parçasıdır.
- Klasik, kuantum, doğrusal ve doğrusal olmayan, kompleks, yüksek dereceli polinomsal, diferansiyel, topolojik, spektral, çok boyutlu ve dinamik kaynak yöntemleri birlikte incelenir. Tüm konu başlıkları korunur.
- 90° dönüşüm yalnızca özel durumdur; açı, yön ve hız sistemin koşuluna göre değişebilir. 17 fiziksel kübit zorunluluğu yoktur; altın oran kullanılmaz.
- Mikroskobik eşzamanlı ve çok hızlı etkileşimin gözlemlenen bileşik etkisi araştırma hipotezidir. Fiziksel olarak doğrulanmış Omnium etkileşimi ya da eski UST gölge/Floquet varsayımının otomatik yeniden kabulü değildir.
- Gizli asal: bu deneyde bileşik sayılardaki asal çarpan olarak yorumlandı; ayrı bir yeni asal sınıfı tanımlanmadı. Çift asal: 2 ve asal sayı çiftleri/Goldbach temsilleri olarak ayrı ele alındı. İkiz asallar da araştırmaya dahil edildi. Asal olmayan sayıların 0, 1 ve negatifleri de kapsayabileceği, sonlu sayımlarda yalnızca pozitif bileşiklerin sayıldığı unutulmamalıdır.
- Riemann çalışmasından karakterler, asal kuvvet toplamları, kompleks kalıntı ve yardımcı eşitsizlikler aktarılabilir; Riemann ispatı veya P–NP ile doğrudan bağlantı kabul edilmez.

### 1.1. ONL matematiksel çekirdeği

$$\mathrm{ONL}=\mathbb R^-\cup\{-0\}\cup\{\Omega_0\}\cup\{+0\}\cup\mathbb R^+.$$

Tek geometrik merkez $\Omega_0$; $-0,+0$ merkezin yönlü içsel durumlarıdır, üç ayrı geometrik merkez değildir. Kaynak Sayısı, bütün sayı türlerini içeren sonsuz kaynak ontolojisidir; bir aritmetik sonsuzluk, sınırsız fiziksel bellek ya da ücretsiz hesaplama değildir.

Eski koordinat dönüşümü $T_a(x)=x-a$ taşınmış cisim işlemlerini izomorfik olarak verir. Tek başına hesaplama sınıfını değiştirmez. R9 aday cebiri farklıdır:

$$\mathcal R(E)=K\oplus E,\quad (a,u)+(b,v)=(a+b,u+v),\quad(a,u)(b,v)=(ab,av+bu).$$
$$I=0\oplus E,\quad I^2=0,\qquad (a,u)^{-1}=(a^{-1},-u/a^2)\ (a\ne0).$$
$$s(a,u)=a,\quad i(a)=(a,0),\quad s\circ i=\mathrm{id},\quad f(a,u)=(f(a),f'(a)u).$$

Bu bilinen square-zero/jet cebiridir. $E\ne0$ ise cisim değildir. 17 aday aksiyomun bağımsızlığı ispatlanmamıştır. Kaynak: ONL-MASTER B00020, B00245 (D2-R9); dinamik kaynak D2-R7 B00018, B00240.

Doğrusal ve doğrusal olmayan modeller:
$$L[u]=F,\qquad L[u]+N[u]=F,\qquad \dot u=L_t[u]+N_t[u]+J_t.$$

ONL-AS tek adımlık seçim:
$$\min_S \bigl(|S|+\gamma|S\triangle S_{old}|\bigr),\quad \sum_{i\notin S}|x_i|^2\le\delta^2,$$
$$e_{k+1}\le L_k e_k+\delta_k.$$
Bu önceki sınırlı optimizasyon problemi için geçerlidir, genel yörünge veya SAT optimalliği değildir.

### 1.2. Çok boyutlu model (önceki Deney 2'den referans)

D2-R4 B00015/B00235: tek geometrik orijin, $S^{d-1}$ yön uzayı, $d=2,3,4,5$ ve yüksek boyut örnekleri; sonsuz boyutta $\ell^2$ kesimi. Radyal blow-up, harmonikler ve sınırlılıklar (d≥4 nokta Laplasyeni; sonsuz boyut küresinde değişmez olasılık engeli).

D2-R5 B00016/B00236:
$$\mathcal H^{(d)}=L^2(\mathbb R^d)\oplus K_d,\quad K_d=L^2(S^{d-1})\ (d\ge2),$$
$$A=-\Delta+|x|^2,\qquad C=I-\Delta_S/(d-1),\qquad H=\begin{pmatrix}A&B\\B^\dagger&C\end{pmatrix}.$$
Sınırlı B, uygun tanım bölgeleri; $d=1$ için $K_1=\mathbb C^2$. R5 ortak merkez yıldız modeli $\ell^2(\mathbb N;\mathbb C^6)$; merkez + dört geometrik temsil + sonsuz mod temsilcisi. Temsili kanal, tam çok boyutlu PDE ya da Lorentz uzay-zamanı değildir. Geometrik boyut, içsel mod sayısı ve hesaplama boyutu bağımsızdır. R5 kuplaj örneği $g w_d(1+0.2\sin(t+d-1))/(j+1)$, $g=0.5$, ağırlıklar normalize $(1,.8,.6,.4,.2)$; kuyruk normu $r^N$. D2-R5 426, D2-R6 933 kontrol, D2-R9 868 kayıt; önceki veriler, yeni Deney 3 hesaplamaları değil.

D2-R6 B00017/B00238 hareketli projektör ve merkezi gözlem:
$$Q=I-P,\quad R=Q(H-i\hbar\dot P)P,\quad K=-(R+R^\dagger),\quad K_{geo}=i\hbar[\dot P,P].$$
$$p_{out}\le\sin^2\left(\min\left(\pi/2,\hbar^{-1}\int\|R\|dt\right)\right)$$
(R9 daha keskin sınır; norm-C1 projektör, sabit rank, sınırlı öz-eşlenik H). Merkez gözlemlenebilirliği:
$$M_j=BC^jB^\dagger,\quad G_k=[M_{i+j}]_{i,j=0}^k,\quad B(zI-C)^{-1}B^\dagger.$$
$$\operatorname{rank}G_k=\dim\operatorname{span}_{0\le j\le k}\operatorname{ran}(C^jB^\dagger).$$
Bu, sonlu self-adjoint gerçekleştirimlerde döngüsel görünür boyutla ilişkilidir. Fock, Gelfand, stokastik yollar, Berry fazı, değişmeli olmayan gürültü, çok boyutlu dinamikler önceki arşivde vardır; Deney 3'e tüm ayrıntılarıyla taşındığı ileri sürülmez.

### 1.3. R0 — Hesaplama biçimlerinin eksiksiz envanteri

1. Standart matematiksel hesaplama
2. ONL temel sayı doğrusu
3. Kaynak Sayısı temelli
4. Sonsuz dinamik kaynak seçimi
5. Tek merkezli Ω₀
6. Negatif ve pozitif yönlü
7. Tek yönlü ve çok yönlü limit
8. Doğrusal
9. Doğrusal olmayan
10. Birleşik doğrusal ve doğrusal olmayan
11. Ayrık
12. Sürekli
13. Deterministik
14. Stokastik ve olasılıksal
15. Statik
16. Dinamik ve zamana bağlı
17. Cebirsel
18. Kare-sıfır kaynak cebiri
19. Puiseux ve mertebe
20. Topolojik
21. Geometrik ve projektif
22. Çembersel ve çok yönlü
23. Çok boyutlu
24. Değişken boyutlu
25. Sonsuz boyutlu
26. Hilbert uzayı
27. Tensör ve çokludoğrusal cebir
28. Operatör cebiri
29. Spektral
30. Hareketli projektör ve altuzay
31. ONL-AS adaptif kaynak seçimi
32. ONL-AS algoritmik optimizasyon
33. Klasik
34. Kuantum
35. Klasik-kuantum hibrit
36. Bilgi teorisi
37. Enerji ve termodinamik
38. Asimptotik karmaşıklık
39. Sembolik ve analitik türetim
40. Kesin aritmetik
41. Yüksek hassasiyetli sayısal
42. Monte Carlo ve istatistiksel
43. Karşı örnek, sınır ve uç durum
44. Standart–ONL karşılaştırması

R0: 44 yöntem × 44 ilk konu = 1.936 potansiyel eşleme, gerçekleştirilmiş hesaplama sayısı değildir. Sonraki 5 sayı teorisi başlığı ile kapsam 49 oldu. Her yöntem her konuya zorunlu uygulanmaz. İlk planın 20 aşaması:

1. Standart bilimsel tanım
2. Aksiyomlar ve teoremler
3. Denklemler
4. Referans hesaplama
5. ONL eşlemesi
6. Dinamik Kaynak Sayısı
7. Tek merkezli geometri
8. Doğrusal model
9. Doğrusal olmayan model
10. Birleşik dinamik
11. Sonlu/sonsuz boyut
12. ONL-AS
13. Klasik/kuantum karşılaştırma
14. Yeni denklem ve operatör adayları
15. Analitik türetim
16. Python hesapları
17. Karmaşıklık ve kaynak analizi
18. Karşı örnek ve sınır
19. Standart sonuçlarla karşılaştırma
20. Bilimsel sonuç ve açık problemler

### 1.4. 49 konu ve R1 uygulama envanteri

İlk kullanıcı listesi 43 olarak adlandırıldı; ana disiplin başlıkları dahil 44 kalemdi. Sonradan 5 sayı teorisi kalemi eklendi. R1 tablosu temsilî uygulamadır; her konu için bağımsız genel ispat veya tam araştırma yapıldığı anlamına gelmez.

| No | Konu | R1 kaydı / durum |
|---:|---|---|
| 1 | Hesaplama Karmaşıklığı Teorisi | ONL–SAT eşdeğerliği:T |
| 2 | Turing makineleri | Sonlu geçiş tablosu:H |
| 3 | Polinomsal zaman indirgemeleri | SAT–Clique:H |
| 4 | Cook–Levin teoremi | Yerel geçiş kısıtları:K,H |
| 5 | Devre karmaşıklığı | Devre–CNF:H |
| 6 | Karmaşıklık sınıfları hiyerarşisi | P,NP,BQP,VP,VNP:K |
| 7 | Ayrık Matematik ve Kombinatorik | Boole sayımı:H |
| 8 | Çizge teorisi | Parite halkası, Clique:H |
| 9 | Ekstremal kombinatorik | Mantel:H |
| 10 | Ramsey teorisi | R(3,3)=6:H |
| 11 | Boole fonksiyonlarının analizi | Walsh–Fourier:H |
| 12 | Matematiksel Mantık ve Model Teorisi | Boole modelleri:H |
| 13 | Gödel’in eksiklik teoremleri | Aksiyomatik sınırlar:K |
| 14 | İspat karmaşıklığı | Polinom sertifikası:H |
| 15 | Sonlu model teorisi | Sonlu erişilebilirlik:H |
| 16 | Tanımlayıcı karmaşıklık | Sabit nokta:H,K |
| 17 | Geometrik Karmaşıklık Teorisi | Aritmetik devre ayrımı:K,AÇIK |
| 18 | Cebirsel geometri | Gröbner, idealler:H |
| 19 | Temsil teorisi | Grup karakterleri:H,K |
| 20 | Değişmezler teorisi | Spektral moment:H,T |
| 21 | Çokludoğrusal cebir | Permanent, determinant, tensör:H,K |
| 22 | Olasılık ve Bilgi Teorisi | Dağılımlar:H |
| 23 | Rastgeleleştirilmiş algoritmalar | Rastgele SAT:H |
| 24 | Olasılıksal kontrol edilebilir ispatlar (PCP) | Hadamard yerel test:H,K |
| 25 | Shannon entropisi | Gibbs entropisi:H |
| 26 | Kolmogorov karmaşıklığı | Hesaplanabilirlik sınırı:K |
| 27 | İstatistiksel Fizik ve Faz Geçişleri | Bölüşüm fonksiyonu:H |
| 28 | Spin camları | Çok spinli enerji:H,K |
| 29 | Ising modeli | Boole–spin:H |
| 30 | k-SAT faz geçişleri | 180 örnek:H |
| 31 | Simetri kırılması | Parite sektörleri:H,K |
| 32 | Kuantum Mekaniği ve Kuantum Hesaplama | Hamiltonyen:H |
| 33 | Kuantum devreleri | Grover:H |
| 34 | Adyabatik kuantum hesaplama | Spektral aralık:H |
| 35 | BQP sınıfı | SAT ilişkisi:K,AÇIK |
| 36 | Kuantum dolanıklık | Bell ve kısmi iz:H |
| 37 | Termodinamik ve Bilgi Fiziği | Gibbs, entropi:H |
| 38 | Landauer ilkesi | Bilgi silinmesi:K |
| 39 | Maxwell’in cini | Bilgi ve termodinamik:K |
| 40 | Entropi üretimi | Entropi ve enerji:H,K |
| 41 | Dinamik Sistemler ve Kaos Teorisi | Lojistik dönüşüm:H (konuşma raporu; özgün kod kapsamı ayrıca kontrol edilmeli) |
| 42 | Hücresel otomatlar | Rule 110:H |
| 43 | Doğrusal olmayan dinamikler | Sanal zaman:H,T |
| 44 | Hesaplamalı indirgenemezlik | Genel sınırlar:K |
| 45 | Asal sayılar | Asal kümesi:H |
| 46 | Asal olmayan sayılar | Bileşikler:H |
| 47 | Çift asallar | 2 ve Goldbach:H |
| 48 | İkiz asallar | İkiz çiftler:H |
| 49 | Gizli asallar | Asal çarpanlar:H |

## 2. Kronoloji ve revizyon kararları

| Aşama | Talep / karar | Sonuç |
|---|---|---|
| R0 | 43 olarak ifade edilen tüm konulara önce hesaplama biçimleri | 44 konu, 44 yöntem, 20 aşama; hesap yapılmadı |
| R1 | İleri doktora düzeyi, klasik/kuantum, Riemann yöntemleri; maliyet değil çözüm; 5 asal başlığı | 49 konu, SAT polinom, jet, spektrum, asal ve kuantum; 7.524 kayıt |
| R1 düzeltme | Kullanıcı önceki 2B, 3B, 4B, 5B, ∞B kuplajlarını hatırlattı | Basit ONL ve kare-sıfır alt modelinin sınırı bütün ONL'ye genellenemez; tam uygulama eksikti |
| R1-EK | Tüm önceki bağlam, serbest açı, yüksek hız, kompleks diferansiyel, asallar, literatür | Schur kuplajı, dinamik bağlantı, karakter, tensör ve nonlinear akış |
| R2 | Genel matematiksel ispat | Eşdeğerlikler, kaynak gözlemi, rasyonel değerlendirme, sanal zaman; genel etkin hesap açık |
| R3 | Dinamik kaynakla küresel sıkıştırma, eşzamanlı mikrodinamik | Kanonik kalan polinomlar, özel sıkıştırma, rank karşı örnekleri |
| R4 | Küresel nonlinear değişmez; 90° zorunlu değil; hızlı mikro bileşik etki | 3 kesin değişmez, 108 örnek, komütatör simülasyonu |
| R5 | Hankel rank farkı için etkin hesap teoremi | Enerji destek cebiri, 123 örnek, 500 değişkenli zincir, koşullu etkinlik |
| R6 | Mekanizmayı kur ve Clay'e yaz | Pozitif spektral destek tamamlama lemması, 173 formül; e-posta taslağı, gönderilmedi |
| R7 | Deterministik polinomsal zamanda gerçekleştir | Çoklu asal modüler rank teoremi; moment üretimi açık; R7 ham veri bulunamadı |
| R8 | Koşulsuz polinomsal algoritmayı geliştir | Boole kaynak eliminasyonu, afin ön işleme; genel temsil sınırı açık |
| R9 | Koşulsuz algoritmayı elde et | Devre, çizge kesiti ve afin/tensör karşı örneği; genel çözüm yok |

## 3. R1 — SAT polinomları, aritmetik, kuantum ve karşı örnekler

### 3.1. Genel tanım ve temel indirgeme

$F=\bigwedge_{j=1}^m C_j$, $x\in X_n=\{0,1\}^n$, literal $\ell=x_i$ veya $1-x_i$.
$$q_j(x)=\prod_{\ell\in C_j}(1-\ell(x)),\quad E_F(x)=\sum_jq_j(x).$$
$$F(x)=1\iff E_F(x)=0,\quad F\in SAT\iff\min_{x\in X_n}E_F(x)=0.$$
3-SAT için deterministik polinomsal zaman algoritması Cook–Levin ve 3-SAT NP-tamlığı nedeniyle P=NP sonucunu verir. Değişken sayısı n, madde sayısı m; girdi boyutu tüm formülün bit uzunluğudur.

ONL jet yükseltmesi $\widehat E_F(x,u)=(E_F(x),DE_F(x)[u])$, $DE_F(x)[u]=\sum_i\partial_iE_F(x)u_i$. İdempotent koşulu $(a,u)^2=(a,u)$, $a^2=a$, $(2a-1)u=0$, $a\in\{0,1\}$ olduğundan $u=0$. Yalnızca R9 square-zero idempotentlerine ilişkin kesin sonuçtur.

### 3.2. Yerel türev karşı örneği

$$E_A=1,\quad E_B=1-\prod_{i=1}^3(2x_i-1),\quad x_*=(1/2,1/2,1/2).$$
A ve B için merkez değer 1, gradient 0, Hessian 0; üçüncü karma türev A=0, B=-8. A'nın Boole minimumu 1, B'nin 0; model sayıları 0 ve 4. Yerel referans $x_*$, ontolojik merkez değildir. Yerel birinci/ikinci mertebe bilgisi yeterli değildir.

### 3.3. Spektral Hamiltonyen, projektör ve kompleks kalıntı

$$A_F=H_F=\sum_x E_F(x)|x\rangle\langle x|,\qquad \mathcal H_n=(\mathbb C^2)^{\otimes n}.$$
$$P_0(A_F)=\prod_{j=1}^m(I-A_F/j),\quad \#SAT(F)=\operatorname{Tr}P_0(A_F)=\dim\ker A_F.$$
İspat: özdeğerler 0..m; çarpım 0'da 1, pozitif tam sayı özdeğerlerde 0. Kompleks integral:
$$\#SAT(F)=\frac1{2\pi i}\oint_{|z|=1/2}\operatorname{Tr}(zI-A_F)^{-1}dz.$$
Sıfır özdeğer kalıntısı çözüm sayısıdır. Bu eşdeğerlikler, iz veya kalıntının genel etkin değerlendirmesini vermez.

### 3.4. XOR/Tseitin halka moment engeli

$x_i\oplus x_{i+1}=b_i$, döngüsel kapanış $x_{r+1}=x_1$. Çözüm iff $\bigoplus b_i=0$. İki maddelik XOR CNF'si ortak padding değişkeniyle üç literale genişletilir; her kenar 4 madde. Enerji üreteçleri:
$$G_A(z)=2[(1+z)^r+(1-z)^r],\qquad G_B(z)=2[(1+z)^r-(1-z)^r].$$
$$G_A-G_B=4(1-z)^r,\quad\operatorname{Tr}A^k=\operatorname{Tr}B^k\ (0\le k<r).$$
$\dim\ker A=4,\ \dim\ker B=0$, $G_A(-1)=2^{r+1}$, $G_B(-1)=-2^{r+1}$. 147 moment satırı r=3..16. Fark ilk kez k=r. Bu aile pariteyle zaten çözülebilir; genel SAT alt sınırı değildir.

### 3.5. Asal madde kodu, aritmetik ve Riemann aktarımı

$$C_j\leftrightarrow p_j,\quad P_F=\prod_jp_j,\quad A_F^{arith}(x)=\prod_jp_j^{1-q_j(x)}.$$
$$F\in SAT\iff\exists x:A_F^{arith}(x)=P_F,\quad q_j(x)=1-v_{p_j}(A_F^{arith}(x)).$$
Asal kodlama 2304 Boole durumunda kayıtlı. Asallık testi P'dedir (AKS); faktörleme ve SAT ile aynı problem değildir.
$$\chi_4(n)=0\ (n\text{ çift}),\quad\chi_4(n)=1\ (n\equiv1\bmod4),\quad\chi_4(n)=-1\ (n\equiv3\bmod4).$$
$$\Psi_\chi(X)=\sum_{p^k\le X}\chi_4(p^k)\log p.$$

| X | Asal | Bileşik | İkiz çift | p≡1 mod4 | p≡3 mod4 | Ψχ |
|---:|---:|---:|---:|---:|---:|---:|
|100|25|74|8|11|13|-0.1125648875540417|
|1000|168|831|35|80|87|-8.713394532556894|
|10000|1229|8770|205|609|619|28.489906584357232|
|100000|9592|90407|1224|4783|4808|102.55235431274426|

Tek çift asal 2; 1 asal/bileşik değil. Goldbach 4..2000 arası 999 çift sayı; sonlu denetim. Gizli asal kayıtları `hidden_factors.csv`, `factors.csv`. İkiz asallar veya Dirichlet karakterlerinin genel SAT'a özel avantajı ispatlanmadı. Riemann araştırmasından kullanılan yöntemler spektral kalıntı, asal kuvvet toplamları, karakter ayrıştırması, yardımcı eşitsizliklerdir. Önceki ONL-MASTER B00069 ve B00071 tarihsel Riemann notları; asal veri önceden sağlanmıştı, RH ispatı değildi. Alpöge–Claude iddiası, VP/VNP ve ETH'ye dair 2026 duyuruları konuşmada anıldı; bu arşiv iddiaları bağımsız olarak teyit etmez.

### 3.6. Kuantum ve fiziksel matematik

$$H(s)=(1-s)\sum_i(I-X_i)/2+sH_F,\quad i\hbar\dot\psi=H(s)\psi.$$
Ayrıştırılabilir örnek $\Delta(s)=\sqrt{(1-s)^2+s^2}$, $\Delta_{min}=1/\sqrt2$; yapısız arama modelinde $\Delta_{min}=2^{-n/2}$ (ilgili normalize rank-1 arama Hamiltonyeni, genel 3-SAT değil). 18 rastgele Hamiltonyen ×21 nokta =378 kontrol. 3 ilk eigsh çok katlı uç nokta hatası silinmedi; tam diyagonal referansla sonraki denetim yapıldı.
$$\dot\psi=-(A_F-\langle A_F\rangle)\psi,\quad\frac d{d\tau}\langle A_F\rangle=-2(\langle A_F^2\rangle-\langle A_F\rangle^2)\le0.$$
36 sayısal kontrol; normalize sanal zaman standart üniter fiziksel evrim değildir.
$$Z_F(\beta)=\operatorname{Tr}e^{-\beta A_F}=\sum_{j=0}^m g_je^{-\beta j},\quad\lim_{\beta\to\infty}Z_F(\beta)=g_0.$$
Rastgele 3-SAT: 180 formül, n=6,8,10,12,14, her yoğunluk ve boyut 12. Aşağıdaki SAT sayıları; toplam 123 SAT, 57 UNSAT.

| n | α=3 | α=4.26 | α=5.5 |
|---:|---:|---:|---:|
|6|12|10|4|
|8|12|8|4|
|10|12|11|4|
|12|12|6|3|
|14|12|9|4|
|Toplam|60|44|19|

### 3.7. R1 sonuç ve kapsam düzeltmesi

4.892 ilk kontrol (3 başarısız), 2.485 ek kontrol (tamamı başarılı), 147 XOR moment kaydı; toplam 7.524, 7.521 beklenen. Ham kod, formüller, Gibbs ve spektrumlar Ek R1'de. DPLL standart sezgisel; 49 konunun bağımsız tüm ispatları tamamlanmadı. Basit koordinat dönüşümü ve square-zero alt modelinin sonuçları bütün ONL ontolojisinin yetersizliği olarak genellenemez. Kullanıcı bu hatayı düzeltti; R1-EK çok boyutlu kaynak modeline odaklandı.


### 3.8. Özgün R1 kontrol grupları (arşiv sayımları)

Aşağıdaki sayılar özgün `summary.json` ve `supplement.json` kayıtlarından aktarılmıştır. İlk üç başarısız spektral kontrol korunur.

**İlk kontrol paketi: 4892 kayıt**

| Kontrol grubu | Kayıt |
|---|---:|
| Klasik doğruluk | 72 |
| Adaptif DPLL | 180 |
| Boole Fourier derecesi | 180 |
| Parseval | 180 |
| Spektral projektör | 180 |
| Çin kalan teoremiyle sayım | 180 |
| Gibbs normalizasyonu | 540 |
| Gibbs entropisi | 540 |
| Grover durum vektörü | 72 |
| R9 rasyonel jet | 180 |
| Jet karşı örneği | 14 |
| Boole R9 yükseltmesi | 34 |
| Moment engeli | 65 |
| Yapılı Hamiltonyen aralığı | 84 |
| Asal sayımları | 4 |
| Gizli asal çarpan | 5 |
| Asal madde kodlaması | 2304 |
| Tseitin paritesi | 5 |
| Ramsey | 2 |
| Mantel | 2 |
| Permanent/Ryser | 24 |
| Hücresel otomat polinomu | 8 |
| Bell indirgenmiş durum | 1 |
| Kompleks birim kök filtresi | 36 |

**Ek kontrol paketi: 2485 kayıt**

| Kontrol grubu | Kayıt |
|---|---:|
| Bağımsız uç nokta diyagonal kontrolü | 4 |
| SAT Hamiltonyeni Hermitik/pozitif | 378 |
| SAT son spektrumu | 18 |
| Sonlu Turing tablo devresi | 510 |
| Tseitin devre indirgemesi | 16 |
| SAT–Clique indirgemesi | 20 |
| Sonlu model sabit noktası | 75 |
| Nullstellensatz sertifikası | 1 |
| Hadamard yerel doğrusallık | 340 |
| Bağımsız modüler toplam | 36 |
| Sonlu Goldbach | 999 |
| Dirichlet karakter ayrışımı | 4 |
| Ising çok-spin yeniden kurma | 12 |
| Rezolvent konturu | 36 |
| Normalize sanal zaman | 36 |

Özgün ilk başarısız kayıtlar: n=6,8,10, s=1.0; çok katlı spektrumda `eigsh` taban durumunu atlamıştır. Bağımsız diyagonal uç nokta denetimi ek kayıtlarda mevcuttur.

| Çift sayı | Goldbach çift sayısı (özgün ek kayıt) |
|---:|---:|
|100|6|
|1000|28|
|10000|127|
|100000|810|

Bunlar seçilmiş sonlu değerlerdir; Goldbach varsayımı için genel ispat değildir.

## 4. R1-EK — Çok boyutlu kaynak kuplajı ve dinamik hesaplama

### 4.1. Kaynak uzayının seçimi

$$\mathcal H=\mathcal H_{SAT}\oplus E_2\oplus E_3\oplus E_4\oplus E_5\oplus E_{\infty,N},\qquad E_\infty=\ell^2(\mathbb N).$$
$N=4,8,16,32$ kesimleri. Temsilî 2,3,4,5 modları geometrik boyutun tam PDE'si değildir. $C$ pozitif diyagonal, $B$ kompleks sınırlı kuplaj. Doğrudan $H_1=[A,B;B^\dagger,C]$ 48 örneğin 28'inde negatif özdeğer oluşturdu. Schur düzeltmesi:
$$H_{ONL}=\begin{pmatrix}A+BC^{-1}B^\dagger&B\\B^\dagger&C\end{pmatrix}
=\begin{pmatrix}I&BC^{-1}\\0&I\end{pmatrix}\begin{pmatrix}A&0\\0&C\end{pmatrix}\begin{pmatrix}I&0\\C^{-1}B^\dagger&I\end{pmatrix}.$$
$A\succeq0,C\succ0$ için pozitiflik ve $\ker H_{ONL}=\{(v,-C^{-1}B^\dagger v):v\in\ker A\}$. 48/48 çekirdek korunum; Schur hata max $8.88\times10^{-16}$, çekirdek artığı $3.27\times10^{-17}$. Sonlu tolerans $10^{-9}$. Çözümü korumak, bulmak değildir.

### 4.2. Açısal ve nonlinear dinamik

$$U(\theta)=\begin{pmatrix}\cos\theta&-\sin\theta\\\sin\theta&\cos\theta\end{pmatrix},\quad\theta=\omega t,\quad \dot U=\dot\theta JU.$$
$$H_{dyn}=UH_{ONL}U^\dagger+i\hbar\dot UU^\dagger,$$
$$i\hbar\dot\psi=H_{dyn}\psi+UN(U^\dagger\psi),\quad N_j(z)=\lambda |z_j|^2z_j/(1+|z_j|^2).$$
30 çalışma; 90° özel örnek, hbar=1, boyutsuz, tek iki-mod düzleminde. Bağlantılı/bağlantısız maksimum hata:

| ω | bağlantısız | bağlantılı |
|---:|---:|---:|
|0|3.10e-10|3.10e-10|
|5.236|0.533291|4.65e-10|
|20|0.157466|1.60e-9|
|100|0.504100|7.82e-9|
|300|0.642239|2.34e-8|

Bağlantı terimi dönüşüm eşdeğerliğini korur, fiziksel hızlandırma kanıtı değildir.

### 4.3. Asal kompleks fazlar ve filtre

$$\zeta_p=e^{2\pi i/p},\quad B_{xj}=g_j\zeta_{p_j}^{x\bmod p_j}/\sqrt{2^n},$$
$$\Pi_p(E)=p^{-1}\sum_{k=0}^{p-1}e^{2\pi ikE/p},\quad p>m,$$
$$\#SAT(F)=p^{-1}\sum_{k=0}^{p-1}\sum_xe^{2\pi ikE_F(x)/p}.$$
Ortogonal karakterler: yalnız E=0 için 1, diğerleri 0. 12 örnek, max hata 3.89e-16. Asal zorunlu değildir; herhangi q>m modülü de çalışır. Yüksek fazlı kuplaj, spektral filtre ile aynı işlem değildir.

### 4.4. Tensör ve kesin eliminasyon

$$Z_F=\sum_x\prod_j(1-q_j(x))=\#SAT(F).$$
60 rastgele formül, 5 zincir; tam sayılar ve beş asal modülüyle kontrol. Zincir ailesi ardışık üç sıfır içermeyen diziler: $a_n=a_{n-1}+a_{n-2}+a_{n-3}$, $a_0=1,a_1=2,a_2=4$, üretici fonksiyon $(1+z+z^2)/(1-z-z^2-z^3)$. Sonuçlar:

| n | model sayısı |
|---:|---:|
|10|504|
|20|223317|
|40|43844049029|
|60|8607945812375585|
|100|331800673921785084815380861|

Zincir genişliği 2. Rastgele n=6,8,10,12,14 için raporlanan komşuluk genişliği 4–5,6–7,7–9,8–10,8–12; `counts.csv` temel kayıttır. Özel yapı genel SAT'ı çözmez.

### 4.5. Sürekli zamanlı SAT akışı ve kuantum genlik

Ercsey-Ravasz–Toroczkai tipi model:
$$s_i\in[-1,1],\quad K_j(s)=2^{-k}\prod_{i\in C_j}(1-c_{ji}s_i),\quad V(s,a)=\sum_ja_jK_j(s)^2,$$
$$\dot s_i=-\partial_{s_i}V,\quad\dot a_j=a_jK_j(s),\quad a_j(0)=\log p_j/(m^{-1}\sum_k\log p_k).$$
36 formül ×2 başlangıç ×2 ağırlık =144; t∈[0,12], 241 nokta; DOP853 rtol 1e-7, atol 1e-9; log ağırlık [-100,100] sayısal klip. Standart 51/54, asal başlangıç 52/54 çözülebilir çalışma; yanlış SAT 0; bulunamayan çözüm UNSAT kanıtı değil. Küçük fark genellenemez.

$$|u\rangle=2^{-n/2}\sum_x|x\rangle,\quad P_F=\sum_{x:F(x)=1}|x\rangle\langle x|,$$
$$O_F=e^{i\pi P_F}=I-2P_F,\quad G=(2|u\rangle\langle u|-I)O_F,$$
$$P(k)=\sin^2((2k+1)\theta),\quad\sin^2\theta=M/2^n.$$
60 kuantum simülasyonu; hata 6.33e-15, norm hata 4.55e-14. İterasyon seçimi için M önceden klasik referanstan biliniyordu. Fiziksel cihaz yok. R1-EK toplam çalışma aileleri: 65 kesin sayım, 48 kuplaj, 30 dinamik dönüşüm, 144 nonlinear, 60 Grover, 12 karakter. Ayrı asal sayımları da eklerde. 49 başlık bütünüyle tekrar hesaplanmadı.

## 5. R2 — Genel analitik ispatlar

### 5.1. Sonsuz boyutlu Schur eşdeğerliği (T)

$\mathcal K=\bigoplus_{d\in\{2,3,4,5,\infty\}}\mathcal K_d$; $\mathcal H=\mathbb C^{2^n}\oplus\mathcal K$. $C\ge cI,c>0$ pozitif öz-eşlenik, B sınırlı. R1-EK Hamiltonyenini $D(A_F)\oplus D(C)$ üzerinde tanımla. Sınırlı blok perturbasyonu öz-eşlenikliği korur. Kuadratik form:
$$\langle(v,w),H_F^{ONL}(v,w)\rangle=\langle v,A_Fv\rangle+\|C^{1/2}(w+C^{-1}B^\dagger v)\|^2.$$
İki terim negatif değildir; sıfır iff $A_Fv=0$ ve $w=-C^{-1}B^\dagger v$. Tersi doğrudan yerine koyarak doğrulanır. Böylece $\dim\ker H_F^{ONL}=g_0$. Bu koşullu olarak her F ve belirtilen C,B için geçerlidir; bilinen Schur yöntemi. Sonsuz modların tamamı sayısal olarak simüle edilmemiştir.

### 5.2. Merkezi spektral gözlem (T)

$$u=2^{-n/2}\sum_x|x\rangle,\quad g_F(z)=\langle u,(zI-A_F)^{-1}u\rangle=\sum_{j=0}^m\frac{g_j}{2^n(z-j)}.$$
$$\operatorname{Res}_{z=0}g_F(z)=g_0/2^n,\quad F\in SAT\iff\operatorname{Res}>0.$$
$Jv=(v,-C^{-1}B^\dagger v)$, v∈ker A. $L=\|C^{-1}B^\dagger\|$. $I\preceq J^\dagger J\preceq(1+L^2)I$. Projektör $P_{ONL}=J(J^\dagger J)^{-1}J^\dagger$ (J ker A üzerinde); $\tilde u=(u,0)$, $r_F=\langle\tilde u,P_{ONL}\tilde u\rangle$.
$$\frac{g_0}{2^n(1+L^2)}\le r_F\le\frac{g_0}{2^n}.$$
İspat: ters operatör sıralaması ve $\|P_{\ker A}u\|^2=g_0/2^n$. $r_F>0$ iff SAT. Tek çözümlü spektral ağırlığı bu özel kuplaj artırmaz. Tüm olası ONL mekanizmalarının imkânsızlığı sonucu çıkmaz.

### 5.3. Sonlu rasyonel karar fonksiyonu (T)

Artık t formel polinom değişkenidir (önceki β ile karıştırılmaz):
$$Z_F(t)=\sum_x t^{E_F(x)}=\sum_{j=0}^m g_jt^j,\quad\sum_jg_j=2^n.$$
$$t_n=2^{-(n+2)},\quad g_0\le Z_F(t_n)\le g_0+1/4.$$
Çünkü her pozitif enerji için $t_n^j\le t_n$ ve toplam çokluk ≤2^n. Dolayısıyla $g_0=\lfloor Z_F(t_n)\rfloor$, SAT iff $Z_F(t_n)\ge1$. Mutlak 1/8 hata ile karar eşiği 1/2; en yakın tam sayıya yuvarlayarak tam model sayısı da alınabilir (yaklaşık değeri doğrudan aşağı yuvarlamak sınırda yanlış olabilir). Bu nedenle sabit mutlak hatalı Z hesabı, salt SAT kararından daha güçlüdür (#SAT).

### 5.4. Kombinatorik kapalı toplam (T)

$t^{q_j}=1+(t-1)q_j$ olduğundan:
$$Z_F(t)=\sum_{S\subseteq[m]}(t-1)^{|S|}\sum_x\prod_{j\in S}q_j(x).$$
Maddeleri birlikte ihlal etme koşulları tutarsızsa iç toplam 0; tutarlıysa r(S) sabitlenen farklı değişken sayısı, kalanlar serbest:
$$Z_F(t)=\sum_{S\text{ tutarlı}}(t-1)^{|S|}2^{n-r(S)},\quad g_0=\sum_{S\text{ tutarlı}}(-1)^{|S|}2^{n-r(S)}.$$
Dahil etme–dışlama; boş küme de dahil. Üstel sayıda S olabilir; genel kısa değerlendirme ispatlanmadı.

### 5.5. Normalize sanal zaman (T)

$$\psi(\tau)=\frac{e^{-\tau A_F}u}{\|e^{-\tau A_F}u\|},\quad P_{SAT}(\tau)=\frac{M}{M+\sum_{j=1}^m g_je^{-2j\tau}}.$$
$M=g_0\ge1$ ise $P_{SAT}\ge M/(M+(2^n-M)e^{-2\tau})$; $\tau=(n\ln2+\ln3)/2$ için ≥3/4. Türev doğrudan diferansiyel denklemi verir. Sanal zaman matematiksel değişkendir; normalizasyon veya post-seçimin genel fiziksel gerçekleşimi varsayılamaz. P=NP, hatta SAT∈BQP sonucu çıkarılamaz.

### 5.6. Genel serbest açı kovaryansı (T)

$$U(t)=e^{-i\theta(t)G},\quad H(t)=UH_{ONL}U^\dagger+i\hbar\dot UU^\dagger,\quad N_t(\psi)=UN(U^\dagger\psi).$$
$\psi(t)=U(t)\phi(t)$; türev alındığında dönüşmüş dinamik elde edilir. U'nun uygun türevlenebilirliği ve operatör tanım bölgesi gerekir (duruma bağlı U için toplam türev kullanılır, R1-EK yalnız zaman bağımlı örnektir). Koordinat dönüşümü çözüm hızlanması değildir.

### 5.7. Tensör rank engeli (N)

$F_r=\bigwedge_{i=1}^r(x_i\leftrightarrow y_i)$ kabul tensörü $T(x,y)=1_{x=y}$, x/y blok ayrımında $T=I_{2^r}$, rank $2^r$. Bu bölünmede tam doğrusal ayrıştırma üstel boyut ister; formülün SAT kararı kolaydır. Sabit boyutlu evrensel doğrusal sıkıştırma iddiası bu sınıfta geçersiz. R2 analitik, ayrı kod/deney yapılmadı.

## 6. R3 — Dinamik kaynak ve küresel kombinatorik ayrıştırma

### 6.1. Kalan fonksiyon sınıfları (T)

$x=(a,b)$ (işlenmiş ve kalan değişkenler), $E_F(a,b)=c(a)+R_a(b)$, sabit terim c(a) ayrı. Eşdeğerlik $a\sim a'\iff R_a=R_{a'}$ tüm Boole b üzerinde.
$$W_R(t)=\sum_{a:R_a=R}t^{c(a)},\quad Z_F(t)=\sum_R W_R(t)\sum_b t^{R(b)}.$$
İspat: ayrık sınıflara böl ve ortak fonksiyonu dışarı al. Boole küpünde çokludoğrusal gösterim benzersiz:
$$E_F(x)=\sum_{|S|\le3}c_S\prod_{i\in S}x_i,\quad R_a(b)=\sum_{S\ne\varnothing}c_S(a)\prod_{i\in S}b_i.$$
Kalan kaynak durumları iff bütün sabit dışı katsayılar eşitse birleştirilebilir. Örnek $(1-x)(1-y)+x(1-y)(1-z)+x(1-y)z=1-y$. Bu, tam DP/kanonik polinom birleştirmesidir.

### 6.2. Ham hesaplama özeti (H)

92 sıralama çalışması: 36 rastgele formül ×2 sıra, 6 eşitlik ×2, 4 örgü ×2. Ek 81 semantik çalışma: 72 rastgele tekrar, 8 örgü tekrar, 1 özdeşlik. 173/173 referans uyumu; 73/81 ek sıkıştırma. İlk 4 büyük örgü satırı sıra karşılaştırması, sonradan bağımsız satır transfer histogramıyla denetlendi. 173 bağımsız formül değildir.

| n | ilk tepe ortalama | kanonik tepe ortalama | azalma |
|---:|---:|---:|---:|
|8|55.11|40.44|26.61%|
|10|143.56|104.28|27.36%|
|12|455.72|322.44|29.24%|
|14|1127.17|819.50|27.30%|

Eşitlik ailesi, x/y blok sırası 2^r durum, eşleşmeli $x_1,y_1,\ldots$ sıra 2 durum. $Z_{F_r}(t)=2^r(1+t)^r$ (eşitlik başına tek ihlal). n=4,8,12,16,20,24 için blok 4,16,64,256,1024,4096; eşleşmeli 2.

### 6.3. Kare örgü ve doğrusal rank alt sınırı (T/N)

$F_G=\bigwedge_{(i,j)\in E(G)}(x_i\lor x_j)$; tüm 1'ler çözüm, sayım bağımsız kümeler ile ilişkili.

| Örgü | model | satır sırası | dama sırası |
|---|---:|---:|---:|
|2×2|7|4|3|
|3×3|63|8|24|
|4×4|1234|16|234|
|5×5|55447|32|7614|

Ağırlıklı tensör $T_F(a,b)=t^{E_F(a,b)}$. $T=\sum_{j=1}^D u_j(a)v_j(b)$ için min D=rank. Çapraz kenar matrisi $W=\begin{pmatrix}t&1\\1&1\end{pmatrix}$, det=t-1, 0<t<1. r indüklenmiş çapraz eşleşme (diğer değişkenler sabit, satır/sütun ölçekleri tersinir) ⇒ $\operatorname{rank}T\ge2^r$. Çift L kare örgüde dengeli kesitte en az L/2 kenar ve derece 4 ile kaba açgözlü indüklenmiş eşleşme ≥ceil(L/64) varsayımı altında her doğrusal sıralama için $D\ge 2^{\lceil L/64\rceil}$. Bu R3'te ileri sürülen alt sınır, tam doğrusal tensör gösterimine özgüdür; genel algoritma alt sınırı değildir. Alternatif nonlinear, hiyerarşik temsilleri dışlamaz.

### 6.4. Eşzamanlı mikroskobik hesaplama (K)

$A_F=\sum_jQ_j$, diyagonal madde projektörleri $[Q_i,Q_j]=0$, $e^{-itA_F/\hbar}=\prod_j e^{-itQ_j/\hbar}$. Aynı anda faz oluşabilir; yalnız diyagonal üniterler ölçüm olasılığını değiştirmez. Tek çözüm başlangıç ağırlığı 2^-n. Bilinmeyen çözümü seçici yükselten yeni mekanizma gerekli; fiziksel deney yok. Tam model sayımından SAT kararına geçiş (g0=0 veya >0) daha doğrudan hedeftir.

## 7. R4 — Doğrusal olmayan küresel değişmezler ve mikrodinamik

### 7.1. Logaritmik türev değişmezi (T)

$$\mathcal I_F(t)=t\partial_t\log Z_F(t)=\frac{\sum_xE_F(x)t^{E_F(x)}}{\sum_xt^{E_F(x)}},\quad t_*=(2^{n+2}m)^{-1},\ m\ge1.$$
SAT: pay ≤m·2^n·t*=1/4, payda ≥1. UNSAT: tüm enerji ≥1, ağırlıklı ortalama ≥1. Dolayısıyla I≤1/4 iff SAT, I≥1 iff UNSAT; 1/2 ayrım eşiği. m=0 doğrudan SAT. Etkin hesaplama açık.

### 7.2. Rasyonel ters kuvvet değişmezi (T)

$$\mathcal J_F(k)=\frac{\operatorname{Tr}[A_F(I+A_F)^{-k}]}{\operatorname{Tr}[(I+A_F)^{-k}]},\quad k=n+\lceil\log_2(4m)\rceil.$$
SAT pay ≤m·2^n·2^-k≤1/4, payda ≥1. UNSAT tüm enerji≥1. Aynı ayrım. Bu iki değişmez tam çözüm sayısı üretmeden karar için yeterlidir, ancak etkin değerlendirme ispatı değildir.

### 7.3. Hankel rank değişmezi (T)

$$\mu_k=\sum_{j=0}^m g_jj^k,\quad G=[\mu_{i+j}]_{i,j=0}^{m},\quad G^+=[\mu_{i+j+1}]_{i,j=0}^{m}.$$
0^0=1. $V_{ij}=j^i$ için $G=V\operatorname{diag}(g_j)V^T$, $G^+=V\operatorname{diag}(jg_j)V^T$. Ayrık düğümler Vandermonde matrisini tersinir yapar. Ranklar sırasıyla mevcut enerji sayısı ve pozitif mevcut enerji sayısı:
$$\boxed{\mathcal K_F=\operatorname{rank}G-\operatorname{rank}G^+=1_{g_0>0}.}$$
Matris boyutu m+1, fakat girdileri elde etmek genel SAT zorluğunu taşıyabilir. 108 formül (96 rastgele,12 XOR; 70 SAT,38 UNSAT), üç değişmez 324/324. I SAT max 0.002490245, UNSAT min 1.000000000015; J SAT max 0.001412654, UNSAT min 1.000017509; rank 1/0. Kesin Fraction ve tam sayı rank; momentler enumeration. Ham `invariants.csv`.

### 7.4. Hızlı bileşik komütatör (T/H/M)

Kullanıcının mikroetkileşim hipotezi için örnek (boyutsuz, hbar=1):
$$A=A_F/m,\quad B=\sum_i w_iX_i,\quad w_i=\log p_i/\sum_j\log p_j.$$
$$U_\varepsilon=e^{-i\varepsilon A}e^{-i\varepsilon B}e^{i\varepsilon A}e^{i\varepsilon B}=\exp(-\varepsilon^2[A,B]+O(\varepsilon^3)),\quad K=-i[A,B].$$
BCH komütatör açılımı; K Hermitiktir. Sağdaki faktör önce etkir. Geometrik 90° zorunluluğu yok. 32 boyut, 5 değişken, 18 madde; 5 ε örneği. Tek çevrim hata tablosu:

| ε | hata | hata/ε³ |
|---:|---:|---:|
|.2|4.51e-4|.05642108|
|.1|5.65e-5|.05649424|
|.05|7.06e-6|.05651253|
|.025|8.83e-7|.05651711|
|.0125|1.10e-7|.05651825|

Ölçek ~0.05652ε³; birikimli $R\varepsilon^2\approx0.4$, gerçek süre $4R\varepsilon$ artar. Olasılık ~0.125→0.1351; tek modelde, evrensel seçici güç değil. Sabit genlikte artan frekans tek başına hızlandırma değildir. Mikroskobik Omnium veya gerçek kuantum donanımı doğrulanmadı. Bu R4'ün bağımsız örnek modelidir, eski UST fizik hipotezi yeniden açılmadı.

## 8. R5 — Hankel, enerji desteği, dinamik eliminasyon

### 8.1. Çokluklardan destek göstergelerine (T)

$$b_j=1_{g_j>0},\quad \widehat\mu_k=\sum_{j=0}^m b_jj^k,$$
$$\operatorname{rank}\widehat G-\operatorname{rank}\widehat G^+=\operatorname{rank}G-\operatorname{rank}G^+.$$
Vandermonde rankı yalnız desteğe bağlı. $S_F=\{j:g_j>0\}$; $\mathcal K_F=|S_F|-|S_F\setminus\{0\}|$. Matris hesapları gerekmeyebilir; sıfır desteğini bulmak asıl sorundur.

### 8.2. Enerji destek yarıhalkası ve eliminasyon (T)

$$\mathcal S_m=\mathcal P(\{0,\ldots,m\}),\quad A\oplus B=A\cup B,\quad A\otimes B=\{a+b:a\in A,b\in B\}.$$
Ara faktörlerde toplam m'yi aşmayacak şekilde (genel kapalı yapı için >m terimleri atılır ya da tüm sonlu doğal sayı kümeleri kullanılır). $S_j(x)=\{q_j(x)\}$, $S_F=\bigoplus_x\bigotimes_j S_j(x)$. Bir değişkenin bağlı olduğu faktör kovası $\mathcal B_i$:
$$R_i=\bigoplus_{x_i\in\{0,1\}}\bigotimes_{S_j\in\mathcal B_i}S_j.$$
Dağılma $A\otimes(B\oplus C)=(A\otimes B)\oplus(A\otimes C)$ ile sırayla eliminasyon kesin. Bitset union ve support convolution. Maksimum yeni faktör kalan değişken genişliği w için, uygun sıra verildiğinde, $T(F)\le\operatorname{poly}(n,m)2^{O(w)}$. w=O(log girdi boyutu) ve etkin bulunan sıra yeterlidir. Genel w sınırı yok. R5 deterministik minimum komşu sezgiseli optimum olduğu ispatlanmadı.

### 8.3. Asal modüler destek rankı (T)

$p>m$ asal; $\det V=\prod_{i<j}(j-i)\not\equiv0\pmod p$. Destek ağırlıkları 1 ve j, j>0 iken sıfır olmaz. Dolayısıyla modüler Hankel rank farkı aynıdır. p=65537, 108/108 gerçek modüler eliminasyon. Orijinal g_j ağırlıkları için bu tek modül sonucu geçerli değildir; R7 düzeltmesi aşağıda.

### 8.4. Doğrudan moment/Stirling formülü (T)

$Q_j^2=Q_j$, $[Q_i,Q_j]=0$. k≥1 için:
$$\mu_k=\sum_{s=1}^{\min(k,m)}s!\left\{\begin{matrix}k\\s\end{matrix}\right\}A_s,\quad A_s=\sum_{|S|=s,S\text{ tutarlı}}2^{n-r(S)}.$$
İspat: k faktörlü açılımda tam s farklı madde kullanan sıralı kelimelerin sayısı s! S(k,s); idempotentler tekrarları yok eder. $\mu_0=2^n$.
$$\mu_1=A_1,\ \mu_2=A_1+2A_2,\ \mu_3=A_1+6A_2+6A_3,\ \mu_4=A_1+14A_2+36A_3+24A_4.$$
108 örnekte μ0..μ3 doğrulandı. Tüm momentler #SAT'ı verir: $P_m(z)=\prod_{j=1}^m(1-z/j)=\sum_k a_k z^k$, $g_0=\sum_k a_k\mu_k$. Tam moment üretimi #P-zor. Düşük dereceli moment kolaylığı genel rank hesabını çözmez.

### 8.5. R5 sonuçlar (H)

123 formül: 108 R4 replay (70 SAT/38 UNSAT), 15 özel (5 zincir,10 parite); hepsi destek uyumu. Büyük özel örneklerde rank farkı destekten analitik olarak çıkarıldı, büyük matris eliminasyonu yapılmadı.

| n | m | zincir destek sayısı | max tablo satırı | rank farkı |
|---:|---:|---:|---:|---:|
|20|18|19|4|1|
|50|48|49|4|1|
|100|98|99|4|1|
|200|198|199|4|1|
|500|498|499|4|1|

Parite n=11,21,51,101,201; m=40,80,200,400,800; max satır 8; SAT/UNSAT farkı 1/0. 2^500≈3.27339e150, fakat 4 satır tüm işlem sayısı değildir. Rastgele örneklerde raporlanan maksimum satırlar n=6,8,10,12 için 32,128,512,2048 (ham replay temel kaynak). Genel etkin hesaplama yok.

## 9. R6 — Pozitif spektral destek tamamlama lemması

### 9.1. Yapı ve tam ispat (T)

Herhangi 3-CNF F, $C_j=(a_j\lor b_j\lor c_j)$. Taze y,u_j,z_j ile:
$$F^*=(y)\land\bigwedge_{j=1}^m[(\neg y\lor a_j\lor u_j)\land(\neg u_j\lor b_j\lor c_j)\land(y\lor u_j\lor z_j)].$$
$n^*=n+2m+1$, $m^*=3m+1$, maddeler en fazla 3 literal. y=0: unit y ihlal; ilk grup maddesi sağlanır. u_j=1 ise üçüncü sağlanır, ikinci en fazla bir ihlal; u_j=0 ise ikinci sağlanır, üçüncü z_j ile 0/1 ihlal seçilebilir. Böylece her grup bağımsız 0 veya 1 ihlal, toplam 1..m+1 tam ulaşılabilir. y=1: unit ve üçüncü sağlanır; ilk ve ikinci aynı anda ihlal edilemez. İkisi birlikte sağlanabilir iff orijinal C_j doğru. Toplam 0..m içinde ve sıfır iff F SAT. Sonuç:
$$S_{F^*}=\{1,\ldots,m+1\}\cup\bigl(\{0\}\text{ if }F\in SAT\bigr).$$
$$\operatorname{rank}\widehat G^+=m+1,\qquad\operatorname{rank}\widehat G=m+1+1_{F\in SAT}.$$
İki rank yerine biri bilinmeyen. Pozitif spektrum tamamen bilinse dahi sıfırın varlığını belirleme NP-tamdır. Ters yön: P=NP ise her j için enerji=j koşulunu polinomsal boyutlu sayma devresi ve SAT'a indirgeme ile karar verilebilir; bütün destek ve rank farkı P'de. Bu yöntemler P=NP olasılığını dışlamaz. Genel çözüm iddiası yok.

### 9.2. R6 ham kayıtlar (H)

108 önceki formül, 65 ek küçük genişletilmiş formül (64 rastgele + tüm 8 işaret deseniyle bilinen UNSAT), 64 yerel gadget ataması. 173/173 destek uyumu, 0 hata, en büyük n*=145,m*=199. R5 özgün kodu ve R4 giriş snapshot'ı R6_reference altında. Ranklar destekten analitik çıkarıldı. Eşdeğerliğin yeni olduğu iddia edilmedi, biçimsel ispat asistanı doğrulaması yapılmadı.

### 9.3. Clay Matematik Enstitüsü görüşmesi

Araştırma sahibi genel mekanizmayı kurup e-posta göndermek istedi. Önceki konuşmada CMI doğrudan çözüm gönderilerini kabul etmediği, uygun yayın, iki yıl ve genel akademik kabul şartları bildirildi. Çözüm iddiası yapılmadı, e-posta gönderilmedi. Önceki taslak (tarihsel kayıt):

**To:** president@claymath.org  
**Subject:** Research Inquiry: ONL-Based Spectral and Algebraic Approaches to the P versus NP Problem

Dear President of the Clay Mathematics Institute,

I am an independent researcher conducting a mathematical investigation into the P versus NP problem using a proposed mathematical framework called the Omnium Number Line (ONL).

My current research combines computational complexity theory, polynomial algebra, combinatorics, spectral analysis, Hankel matrices, complex analysis, prime number theory, dynamic Hilbert-space representations, and classical and quantum computational models.

The investigation has produced several exact mathematical equivalences and conditional computational results relating Boolean satisfiability to spectral support, polynomial evaluation, and Hankel rank differences.

However, a general deterministic polynomial-time evaluation mechanism has not yet been established. Therefore, I am not claiming a resolution of the P versus NP problem.

I am aware of the Millennium Prize rules and understand that the Institute does not accept direct submissions of proposed solutions.

I would appreciate any general guidance regarding appropriate scholarly publication channels for research of this nature.

Thank you for your time and consideration.

Kind regards,

Niyazi ÖCAL  
Computer Programmer and Independent Researcher  
Ankara, Türkiye

## 10. R7 — Deterministik çoklu asal rank mekanizması

### 10.1. Genel modüler teorem ve ispat (T)

Bu kez destek göstergeleri değil gerçek g_j çoklukları ile:
$$G_p=[\mu_{i+j}\bmod p]_{i,j=0}^m,\quad G_p^+=[\mu_{i+j+1}\bmod p]_{i,j=0}^m.$$
$$D_p=\operatorname{rank}_{\mathbb F_p}G_p-\operatorname{rank}_{\mathbb F_p}G_p^+=1_{g_0\not\equiv0\pmod p}.$$
İspat: p>m, Vandermonde tersinir. j>0 için j çarpanı mod p'de sıfır değildir, dolayısıyla her iki matriste aynı pozitif spektral çoklukların sıfır olmayan kalıntıları görülür. Fark yalnız g0 kalıntısıdır.

n+1 farklı asal $p_i>m$ seç, $P=\prod_{i=1}^{n+1}p_i>2^n$. $0\le g_0\le2^n$. Eğer bütün D_pi=0 ise her p_i g0'ı böler, aralarında asal olduklarından P|g0, sınır nedeniyle g0=0. Tersi açıktır:
$$F\in SAT\iff\max_iD_{p_i}=1.$$
Yeterli sayıda polinomsal büyüklükte asal deterministik seçilebilir (standart asal dağılımı sınırları ve elek). Momentler verilmişse O(nm³) modüler cisim işlemi (m+1 ve n+1 kullanılarak sınır), bit karmaşıklığı polinomsal. Moment üretim süresi dahil edilmediğinde bu koşullu sonucun P=NP olarak yorumlanması yanlıştır.

### 10.2. Önceki konuşmada bildirilen R7 sayıları — RAPOR, ham veri eksik

| Denetim | Bildirilen |
|---|---:|
|Formül|74|
|SAT|60|
|UNSAT|14|
|Modüler rank denetimi|140/140|
|Tek asalda yanlış negatif|5|
|Çoklu asal ile düzeltilen|5|
|Birleşik yanlış sonuç|0|

Önceki yanıtta momentlerin tam Boole durum sayımıyla üretildiği açıkça yazılmıştır. R7 özgün dosyalar ve log bulunmadı; ancak konuşmadaki özgün komutun kod aktarımı yeni ekte saklandı. Bu nedenle bu sayılar sohbet kaydıdır; yeniden üretilebilir ham veri olarak sunulmaz. Yeni deneyle boşluk doldurulmadı.

### 10.3. Son matematiksel engel

$$\mathcal L_F(P)=\operatorname{Tr}P(A_F),\quad P_m(z)=\prod_{j=1}^m(1-z/j),\quad\mathcal L_F(P_m)=\#SAT(F).$$
$$\mathcal D_{\Omega_0}(F)=\max_iD_{p_i}.$$
Bütün momentleri etkin hesaplamak tam sayım kadar güçlüdür. Doğrudan rank farkı veya 0∈S_F kararı için genel, tekdüze deterministik polinomsal algoritma henüz kurulmadı. Küçük matris, küçük hesaplama anlamına gelmez. Kuantum polinomsal zaman çözümü bulunması halinde bile BQP ile P ayrı sınıflardır; P=NP için deterministik klasik polinomsal çözüm gerekir. Tek yöntemin başarısızlığı P≠NP ispatı değildir.

## 11. Birleştirilmiş teorem ve açık problem haritası (R7 sonu)

Uygun kuplaj koşulları ve tanımlarla:
$$\begin{aligned}F\in SAT&\iff\dim\ker H_F^{ONL}>0\iff r_F>0\\&\iff\operatorname{Res}_{z=0}g_F(z)>0\iff Z_F(t_n)\ge1\\&\iff\mathcal I_F(t_*)\le1/4\iff\mathcal J_F(k)\le1/4\\&\iff\mathcal K_F=1\iff\max_iD_{p_i}=1.\end{aligned}$$
$$\begin{aligned}\#SAT(F)&=\dim\ker H_F^{ONL}\\&=p^{-1}\sum_{k=0}^{p-1}\operatorname{Tr}e^{2\pi ikA_F/p}\\&=\lfloor Z_F(t_n)\rfloor=\sum_{S\text{ tutarlı}}(-1)^{|S|}2^{n-r(S)}.\end{aligned}$$
Notasyon: p>m; Fourier filtresi A_F'nin tam sayı spektrumunda, genel H_ONL üzerinde doğrudan değil. R6 genişletilmiş F* için ayrı destek rankı kullanılır. C'nin pozitif alt sınırı, B sınırlılığı ve dönüşüm tanım bölgeleri korunmalıdır.

| Mekanizma | Son statü |
|---|---|
|Temel ONL dönüşümü|İzomorfik temsil, tek başına yeterli değil|
|Kare-sıfır Boole idempotenti|İçsel bileşen sıfır; tüm ontoloji değil|
|2B–5B ve ∞B|Temsilî kuplaj ve sonlu kesim; tam PDE aktarılmadı|
|Schur çekirdek korunum|T, koşulları altında genel|
|Serbest açı/diferansiyel bağlantı|T, temsili H|
|Asal kodlama / kompleks karakter|T,H; asallık zorunlu değil|
|Rasyonel Z / rezolvent|T; etkin değerlendirme açık|
|Dinamik kalan polinom / destek|T,H; genel genişlik açık|
|Sabit doğrusal tensör boyutu|N, belirli sınıfta karşı örnek|
|Nonlinear sanal zaman|T; fiziksel gerçekleştirim açık|
|Mikroskobik bileşik etki|M,H; fiziksel doğrulama yok|
|3 küresel değişmez|T,H; etkin üretim açık|
|Spektral tamamlama|T,H; karar NP-tam|
|Çoklu asal rank|T; R7 sayısal kayıt yalnız RAPOR|
|Genel deterministik etkin hesap|AÇIK|
|P = NP / P ≠ NP|İkisi de AÇIK|
|49 konu × tüm yöntemler|Envanter korundu; tüm kombinasyonlar hesaplanmadı|

## 12. Literatür ve arşivde kullanılan yöntemlerin dizini

Cook–Levin (NP-tamlık); Valiant (VP/VNP, permanent, #P); Mulmuley–Sohoni (GCT); Fagin (NP ve varoluşsal ikinci derece mantık); Immerman–Vardi (sıralı yapılarda sabit nokta); Baker–Gill–Solovay (görecelileştirme); Razborov–Rudich (doğal ispatlar); Aaronson–Wigderson (cebirsel engel); Ding–Sly–Sun (k-SAT faz geçişi); Grover–Zalka (genlik yükseltme/yapısız arama); Abrams–Lloyd (varsayımsal nonlinear QM); Agrawal–Kayal–Saxena (asallık); Ercsey-Ravasz–Toroczkai (sürekli SAT); Sels–Polkovnikov (karşı-adyabatik); Markov–Shi (tensör ağları); Samer–Szeider (model sayma/ağaç genişliği); Schur tümleyeni; BCH/Floquet; Riemann/Dirichlet karakterleri. Önceki hesaplama paketlerinin README'lerindeki tam URL'ler aşağıdaki özgün dosya eklerinde saklanmıştır. Tarihe duyarlı yayın iddiaları ve bağlantılar yeniden doğrulanmadı; bu kayıt literatür incelemesinin tekrarlandığı anlamına gelmez.


## 13. R7 sonrası genel deterministik zaman teoremi

Kullanıcı arşivleme işleminden sonra genel deterministik polinomsal zaman teoremini görmek istedi. Bu aşama R7'nin analitik kapanışına eklenmiştir; yeni sayısal simülasyon yapılmadı.

Enerji destek karar problemi:
$$B_j(F)=\mathbf 1_{\{\exists x\in\{0,1\}^n:E_F(x)=j\}}.$$
$$S_F=\{j:B_j(F)=1\},\qquad \mathcal D_{\Omega_0}(F)=\operatorname{rank}\widehat G-\operatorname{rank}\widehat G^+.$$

**Teorem (iki yönlü koşullu eşdeğerlik).** Bütün 3-SAT girdileri için $\mathcal D_{\Omega_0}\in\mathrm{FP}$ ancak ve ancak $P=NP$ ise geçerlidir.

**İspat, ileri yön:** $\mathcal D_{\Omega_0}(F)=1$ ancak ve ancak F sağlanabilir. Eğer tekdüze deterministik bir algoritma bu değeri $O(|F|^c)$ sürede, sabit c ile hesaplıyorsa 3-SAT P'dedir. NP-tamlık nedeniyle P=NP.

**İspat, geri yön:** $\{(F,j):\exists x:E_F(x)=j\}$ NP'dedir; tanık x ve enerji hesabı polinomsal uzunluk/süreye sahiptir. P=NP varsayılırsa m+1 sorgu ile S_F, ardından destek momentleri ve rank farkı polinomsal zamanda hesaplanabilir. Momentlerin bit uzunluğu da polinomsaldır: $\widehat\mu_k\le(m+1)m^k$ (m≥1). Bu eşdeğerlik P=NP'nin ispatı değildir.

Önceki konuşmada verilen genel algoritmanın mantığı:

```text
ONL_Hankel(F):
    m = madde_sayisi(F)
    S = { j : 0 <= j <= m ve EnergySupport(F,j) }
    moments[k] = sum(j**k for j in S), k=0..2m+1
    G[i,j] = moments[i+j], i,j=0..m
    Gplus[i,j] = moments[i+j+1]
    return rank(G) - rank(Gplus)
```

`EnergySupport(F,0)` bizzat SAT problemidir. Bu işlevin polinomsal zamanda çalıştığını varsayarak algoritmanın tamamı için bir üst sınır çıkarmak döngüsel olur. R7'de rank aşaması için verilen $O(nm^3)$ modüler işlem sayısı, moment üretimini kapsamaz. Özgün R7 denemesinin konuşmadaki Python komutunun aktarımı Ek arşivde `R7_moduler_hankel.py` adıyla saklanmıştır. Denemede asal çarpımı $2^n$ sınırını geçince durulmuştur; n+1 asal seçmek ispat için yeterli genel üst sınırdır.

## 14. R8 — Boole kaynak cebiri ve koşulsuz algoritma denemesi

### 14.1. Kullanıcı talebi ve yöntem değişikliği

Kullanıcı: “koşulsuz deterministik polinomsal zaman algoritmasını geliştir”. Hankel momentlerini üretmeden doğrudan karar vermek için R8'de Boole polinomlarının değişmeli cebiri seçildi. Bu, ONL R9'daki kare-sıfır cebirinden farklı bir aday gerçekleştirimdir; Boole değişkenlerin idempotentliği ile içsel nilpotensi karıştırılmaz.

$$\mathcal B_n=\mathbb F_2[x_1,\ldots,x_n]/\langle x_i^2-x_i\rangle_{i=1}^n.$$
$$x_i^2=x_i,\quad 1+1=0,\qquad P_F(x)=\prod_{j=1}^m(1+q_j(x)).$$

**Teorem.** $F\in SAT\iff P_F\ne0$ in $\mathcal B_n$.

**İspat.** İndirgenmiş her polinom çokludoğrusaldır. Boole küpünde değerlendirme, cebir ile $\{0,1\}^n$ üzerindeki $\mathbb F_2$ değerli fonksiyonlar arasında izomorfizmdir: her atama a için $\prod_{i:a_i=1}x_i\prod_{i:a_i=0}(1+x_i)$ delta polinomu elde edilir. $1+q_j(x)$ ilgili maddenin kabul göstergesi, çarpımları ise bütün formülün kabul göstergesidir. Özdeş sıfır olmama en az bir tanığın varlığıdır.

### 14.2. Doğrusal olmayan dinamik eliminasyon

$$P_0=P|_{x_i=0},\qquad P_1=P|_{x_i=1},\qquad \mathcal E_i(P)=P_0+P_1+P_0P_1.$$

| $P_0$ | $P_1$ | $\mathcal E_i(P)$ |
|---:|---:|---:|
|0|0|0|
|0|1|1|
|1|0|1|
|1|1|1|

Çünkü $\mathbb F_2$ üzerinde $a\lor b=a+b+ab$, $\mathcal E_i(P)$ kalan değişkenler için varoluşsal izdüşümdür. Tümevarımla her eliminasyon bir varoluşsal niceleyiciyi kaldırır. Dolayısıyla
$$\boxed{\mathcal D_{\Omega_0}(F)=(\mathcal E_n\circ\cdots\circ\mathcal E_1)(P_F)\in\{0,1\}.}$$

Bu sonlu, kesin ve deterministik bir karar yöntemidir (sınır uygulanmadığı takdirde); polinomsal zamanlı olması garanti edilmez. Gerçek uygulamada faktör kovası kullanıldı: x_i içermeyen faktörler dışarıda tutuldu; ilgili kovanın iki kısıtlanmış çarpımı a,b hesaplanıp $a+b+ab$ yeni faktör olarak eklendi. Faktör dışındaki çarpanlar Boole olduğundan dağılım geçerlidir. Monomlar değişken bit maskesi, polinomlar monom kümeleri olarak tutulur. Toplama simetrik fark, çarpma maskelerin OR birleşimi ve çift tekrarların iptalidir. Dinamik seçim, kova kapsamının değişken sayısını, sonra terim sayısını, sonra değişken indeksini küçültür. Bu standart bir sezgiseldir; global optimum olduğu ispatlanmadı.

### 14.3. Açık monom temsilinin üstel sınırı

$$F_n=\bigwedge_{i<j}(x_i\leftrightarrow x_j).$$
Herhangi bir x_i ilk elimine edildiğinde kalan n−1 değişkenin iki kabul durumu:
$$P_0=\prod_{j\ne i}(1+x_j),\qquad P_1=\prod_{j\ne i}x_j.$$
$n\ge2$ için $P_0P_1=0$. $P_0$ bütün $2^{n-1}$ monomu, $P_1$ yalnız en yüksek dereceyi içerir. Son monom mod 2'de iptal olur:
$$\boxed{\#\operatorname{monom}(\mathcal E_i(P))=2^{n-1}-1.}$$

Her ilk değişken için aynı üstel sayı oluşur. Formül kolayca sağlanabilir, hatta sadece iki çözümü vardır. Bu, bir temsil alt sınırıdır; genel SAT algoritmaları için alt sınır değildir.

### 14.4. Dinamik afin kaynak birleştirmesi

İkili tamamlayıcı madde çiftleri bir parite ilişkisine dönüştürülür. Örneğin $(\neg x\lor y)\land(x\lor\neg y)$ iff x=y. $(x\lor y)\land(\neg x\lor\neg y)$ iff x≠y. Parite etiketli union-find ile aynı bileşendeki değişkenler
$$x_i=\xi\oplus b_i$$
biçiminde tek serbest kaynağa taşınır; çelişkili parite döngüsü UNSAT sertifikasıdır. Genel afin sistem için standart Gauss eliminasyonu:
$$Ax=b\pmod2,\qquad SAT\iff\operatorname{rank}_{\mathbb F_2}(A)=\operatorname{rank}_{\mathbb F_2}([A|b]).$$
Bu R8 kodunda tüm yüksek ariteli XOR denklemlerinin çıkarılması değil, açık ikili tamamlayıcı maddelerden ilişkilerin bulunmasıdır. Kalan genel 3-SAT kısıtlarına Boole eliminasyonu uygulanır.

| n | Açık monom sayısı (analitik) | Afin serbest değişken |
|---:|---:|---:|
|5|15|1|
|9|255|1|
|12|2047|1|
|13|4095|1|
|14|8191|1|
|16|32767|1|
|20|524287|1|
|32|2147483647|1|

Büyük sayıların tamamı analitik, bellek üzerinde milyarlarca monom oluşturulmadı.

### 14.5. R8 hesaplama kaydı (RAPOR)

Önceki konuşmada 132 çalışma, 123 doğru tamamlanan, 9 `LIMIT`, 0 yanlış SAT/UNSAT olarak bildirildi. 4.096 monomluk sınır ara çarpımda da denetlenir; sınırı geçen işlem tamamlanmamış sayılır, UNSAT kararı değildir. Çalışmaların dağılımı:

| Aile | Tasarım | Çalışma |
|---|---|---:|
| Rastgele 3-SAT | n=6,8,10,12,14; her n için 12; m=round(4.26n) |60|
| Yıldız | r=2,4,6,8,12,16,24,32; pivot önce / adaptif sıra |16|
| Tam eşitlik | n=5,9,12,13,14,16,20,32; ham / afin |16|
| Karma afin | 10 değişken, 18 rastgele madde + 4 ilişki çifti |40|
| Toplam | Aynı ailede farklı yöntemler dahil |132|

| Rastgele n | Bildirilen doğru sonuç | Maksimum tamamlanan monom |
|---:|---:|---:|
|6|12/12|25|
|8|12/12|50|
|10|12/12|86|
|12|12/12|176|
|14|12/12|293|

60 rastgele örneğin tamamının tam durum sayımı ile, karma afin 40 örneğin 40/40 aynı referansla karşılaştırıldığı bildirildi. R8 özgün ZIP, CSV ve stdout mevcut erişim alanında bulunamadı. Konuşma içindeki iki Python komutundan birleştirilen `R8_boole_afin.py` kodu yeni arşivde korunmuştur; özgün dosyanın bayt düzeyinde kopyası değildir ve bu belgeleme sırasında tekrar çalıştırılmadı. Sayılar yeniden doğrulanmış ham veri değil önceki rapor olarak kaydedilir.

### 14.6. R8 kapanışı

Boole cebirinde genel kesin eliminasyon, afin kaynak sıkıştırması ve özel üstel temsilin kaldırılması gerçekleştirildi. Bütün CNF'lerde ara polinom büyümesini engelleyen polinomsal üst sınır bulunamadı. Bu nedenle koşulsuz polinomsal zaman algoritması tamamlanmadı. Çok boyutlu ve kuantum modelleri tekrar simüle edilmedi.

## 15. R9 — Devre, geometrik kesit ve son karşı örnek

### 15.1. Kullanıcı talebi

Kullanıcı: “Koşulsuz polinomsal zaman algoritmasını elde et.” R8'deki açık monom temsilini zorunlu olmaktan çıkarmak için çarpanlı cebirsel devre ve kalan mantıksal fonksiyonlar incelendi. Son araştırma aşaması R9'dur.

### 15.2. Standart polinom özdeşlik testinin sınırı

$P_F=\prod_j(1+q_j)$ çarpanlı devre olarak polinomsal boyutludur. Fakat normal polinom halkasında sıfırlık ile Boole bölüm cebirinde sıfırlık farklıdır:
$$P(x)=x(1+x)=x+x^2\ne0\quad\text{in }\mathbb F_2[x],$$
$$[P]=x+x=0\quad\text{in }\mathbb F_2[x]/(x^2-x).$$
Dolayısıyla standart polinom özdeşlik testi doğrudan genel SAT karar algoritmasına dönüşmez. Küçük ilk devre temsili, küçük eliminasyon devresi veya etkin sıfırlık testi garantisi değildir.

### 15.3. Afin ve doğrusal tensör sıkıştırması için geometrik karşı örnek

$$F_G=\bigwedge_{(i,j)\in E(G)}(x_i\lor x_j).$$
Bütün 1'ler ve herhangi bir tek 0 içeren atamalar çözümdür. $\mathbf 1$ ile $\mathbf1+e_i$ çözüm vektörlerinin farkları standart bazın tamamıdır; bu nedenle
$$\operatorname{aff}_{\mathbb F_2}(\operatorname{Sol}(F_G))=\mathbb F_2^n.$$
Bütün çözümleri koruyan doğrusal afin sıkıştırma, bağımsız değişkenleri bu yöntemle ortadan kaldıramaz. Bu durum formülün SAT kararını zor yapmaz.

Bir $V=A\sqcup B$ kesiti için kabul tensörü $T_G(a,b)=F_G(a,b)$. Kesitten geçen r kenar, uçları arasında başka çapraz kenar bulunmayan bir indüklenmiş eşleşme oluşturuyorsa diğer değişkenler 1'e sabitlenir. Aynı taraftaki iç kenarlar da kalan altmatrisin serbest bağımsızlığını bozmamalıdır; tam indüklenmiş eşleşme bu koşulu sağlar. Altmatris
$$W^{\otimes r},\qquad W=\begin{pmatrix}0&1\\1&1\end{pmatrix},\qquad\det W=-1.$$
Dolayısıyla $\operatorname{rank}(T_G)\ge2^r$ (reel veya uygun cisimde). Sabit derece ve kenar genişlemesi olan çizgelerde her dengeli kesitte doğrusal sayıda çapraz kenar vardır; açgözlü tam indüklenmiş eşleşme ile sabit derece nedeniyle bunların doğrusal bir kısmı seçilebilir. Böylece her doğrusal değişken sırası için belirli tam doğrusal tensör/OBDD benzeri temsil sınıflarında üstel büyüme mümkündür. Bu, her hesaplama modelinin alt sınırı değildir.

### 15.4. Dengeli bölünme hesaplaması (RAPOR)

Çizge G'de kesitin A tarafında sıfır verilen düğümler bir bağımsız küme I olmalıdır (aksi halde kalan kabul fonksiyonu sıfır). Kalan B'de zorunlu 1'ler $N(I)\cap B$ kümesidir. Sabit monoton B-içi maddeler yanında farklı zorunlu kümeler farklı sağlanabilir kalan fonksiyonları verir: bir zorunlu düğümü 0, diğer her düğümü 1 seçerek ayrım gösterilebilir. Kod bütün dengeli A seçimlerini ve bağımsız kümeleri bit maskesiyle dolaşarak bu kümeleri saydı. Sıfır (UNSAT) kalan fonksiyonlar sayım dışıdır.

| Çizge | n | Dengeli bölünme | Bildirilen en az | Bildirilen en fazla |
|---|---:|---:|---:|---:|
| Küp |8|70|4|7|
| Petersen |10|252|11|13|
| Heawood |14|3432|20|37|
| 4×4 örgü |16|12870|8|64|
| Toplam | |16624| | |

Kesit sayıları $\binom n{n/2}$; 16.624 toplamı bölünme sayısıdır, farklı genel SAT formülleri değildir. Konuşmada bildirilen kaynak durumu min/maks değerleri korunmuştur; özgün stdout veya CSV bulunamadı. Konuşmadaki `networkx` kodu `R9_cizge_kesitleri.py` adıyla eklenmiş, yeniden çalıştırılmamıştır. Bova–Slivovsky'nin CNF/OBDD derleme çalışmaları önceki yanıtta ilgili literatür olarak anıldı. R9'da 49 konunun veya kuantum modellerinin tamamı tekrar hesaplanmadı.

### 15.5. Son açık önerme

$$\mathcal C_{\Omega_0}:\mathcal B_n\longrightarrow\mathcal R_F,$$
$$P_F=0\iff\mathcal C_{\Omega_0}(P_F)=0,$$
$$\operatorname{size}(\mathcal R_F)\le\operatorname{poly}(|F|),\quad T(\mathcal C_{\Omega_0})\le\operatorname{poly}(|F|).$$
Temsilin sıfırlık testi de deterministik polinomsal zamanda yapılmalıdır. Tüm 3-SAT için tekdüze böyle bir mekanizma bulunursa P=NP çıkar. Bu koşullar yerine getirilemedi. R9 sonucu: ne P=NP ne P≠NP ispatı elde edildi. Karşı örnekler sadece seçilen temsil türlerinin sınırlarını gösterir.

## 16. Deney 3 kapanış kaydı ve konuşma kronolojisi

Bu bölüm sonraki sohbeti devretmek için hazırlanmıştır. İlk konuşmalar teknik arşivden, son konuşmalar mevcut bağlamdan derlenmiştir; birebir sohbet dökümü değildir.

| Sıra | Kullanıcının yönlendirmesi / görüşme | Gerçekleşen işlem ve karar |
|---:|---|---|
|1|İlk 43/44 başlık ve hesap biçimlerini listele|R0: 44 yöntem; 20 adımlı çalışma planı.|
|2|Tüm konulara uygula, 5 asal konusu, ileri matematik, klasik ve kuantum|R1: 49 başlık, 180 rastgele örnek, 7524 kayıt; bazı temsillerin sınırı.|
|3|2D–5D, sonsuz boyut, kuplaj ve bütün bağlamı unutma|R1-EK: Schur, asal faz, dinamik açı ve kaynak, tensör, nonlinear, Grover.|
|4|Genel matematik ispatı|R2: çekirdek, kalıntı, bölüşüm fonksiyonu, sanal zaman, karşı örnekler.|
|5|Genel sabit boyutlu tensör sıkıştırması; eşzamanlı çok hızlı ortam|R3: kalan polinom ayrıştırması, özel aileler ve rank sınırı.|
|6|SAT/UNSAT küresel nonlinear değişmez; açı serbest|R4: üç değişmez ve hızlı komütatör.|
|7|Hankel rank farkı; genel etkin hesaplama|R5: destek yarıhalkası, 500 değişkenli zincir ve genişlik koşulu.|
|8|Mekanizmayı kur, Clay'e e-posta|R6: spektral tamamlama; CMI taslağı; gönderim yapılmadı.|
|9|Deterministik polinomsal zaman|R7: çoklu asal rank; moment üretimi açık.|
|10|İlk konuşmadan tümünü MD yap|R0–R7 MASTER arşivi (önceki belge).|
|11|Genel deterministik teoremi göster|FP eşdeğerliği iki yönlü ispatlandı; koşulsuz algoritma açık.|
|12|Koşulsuz algoritmayı geliştir|R8: Boole eliminasyonu, afin kaynak, açık temsil engeli.|
|13|Koşulsuz algoritmayı elde et|R9: devre özdeşlik sınırı, çizge kesitleri, genel dönüşüm açık.|
|14|“tamam deneyi kapatık. ONL devam edelim”|Deney 3 R9'da kapatıldı. Bağımsız ONL açık.|
|15|Sadece ONL'yi görsel ve matematiksel belgele|Türkçe ONL teknik monografisi PDF ve LaTeX.|
|16|ONL'yi genişletmeli miyiz? 10 alanı hesapla ve çöz|ONL-X1, bağımsız ONL matematiksel genişleme.|
|17|Birleşik hata teoremi merkez aday|ONL-X2 programı tanımlandı; yeni hesap başlamadı.|
|18|“duralım burda” ve tüm Deney 3'ü PDF/LaTeX olarak belgele|Bu devir ve kapanış belgesi; yeni bilimsel araştırma yok.|

**Kesin kapanış:** Deney 3 kapalı. R0–R9 arşiv verileri korunur. Kullanıcının yeniden açık talebi olmadıkça P–NP araştırması, yeni simülasyon, türetim veya optimizasyon yapılmaz. UST ve Deney 1 kapalı; Deney 2 tarihsel arşiv, bağımsız ONL yeni çalışması ayrı kapsamda. Clay Matematik Enstitüsüne herhangi bir e-posta gönderilmedi. Genel koşulsuz deterministik polinomsal zaman algoritması bulunmadı. ONL'nin bütün potansiyel modellerinin yetersiz olduğu iddia edilmedi.

## 17. Deney 3 sonrasında ONL'de gelinen nokta (ayrı devam kaydı)

Bu bölüm Deney 3'ün uzantısı değildir. Kullanıcı sonraki konuşmada yalnız bağımsız ONL'yi belgeleme ve geliştirme izni verdi. ONL teknik monografisi: `ONL_Teknik_Monografi_TR.pdf` (70 sayfa, 20 bölüm, 40 görsel/grafik, 44 hesaplama biçimi) ve aynı adlı bağımsız `.tex` kaynağı. 100 matematiksel uygulama ve 101 ONL-AS katalog kaydı belgelendi. Bu sayılar monografi üretim kaydıdır.

### 17.1. ONL-X1: on alanın mevcut sonucu

Kaynak: `ONL_X1_RAPOR_TR.md`, `ONL_X1_TUM_HESAPLAR_ISPATLAR.zip`. Bu iki dosya ayrı bağımsız ONL arşivinde bulunur; raporun kopyası devir paketinde de yer almaktadır.

$$\mathfrak O_k(t)=(X,\Omega_0,\mathcal A_k(E),g_t,\nabla_t,P_t,U_t,B_t,N_t,\rho_t).$$
$$\mathcal A_k(E)=\bigoplus_{j=0}^k\operatorname{Sym}^j(E),\quad I^{k+1}=0,\quad \dim\mathcal A_k(E)=\binom{d+k}{k}.$$
$$\mathcal T_k(E)=\bigoplus_{j=0}^k E^{\otimes j},\quad \dim\mathcal T_k=\sum_{j=0}^k d^j.$$
Aksiyomatik çekirdekte birim ve kare-sıfır koşulları çift doğrusallık altında yeterli ve bağımsız; 17 aday aksiyomun tümünün bağımsızlığı açık. Kategori teorisinde $\mathcal A_k(T)=\bigoplus_j\operatorname{Sym}^j(T)$ funktor, kesme doğal dönüşüm. Hareketli ortogonal projektör: $K=[\dot P,P]$, $\dot U=KU$, $P(t)=UP(0)U^*$; farklı sonlu ranklar için $\|P-Q\|=1$. Radyal metrik $g=dr^2+f(r)^2g_{S^{d-1}}$, $K_r=-f''/f$, $K_T=(1-f'^2)/f^2$, skaler eğrilik $2(d-1)K_r+(d-1)(d-2)K_T$. İkinci mertebeli değişmeli olmayan kesilmiş cebirde $e^ue^ve^{-u}e^{-v}=1+[u,v]$ (u,v birinci derece). Bilgi kaybı: saf durumda $D(\rho,\rho_N)=\sqrt{\delta_N}$.

| X1 alanı | Arşiv denetimi |
|---|---:|
| Aksiyomatik matematik |13|
| Yüksek mertebeli kaynak cebiri |1116|
| Dinamik topoloji |184|
| Diferansiyel geometri |42|
| Kategori teorisi |202|
| Değişmeli olmayan cebir |301|
| Fonksiyonel analiz |45|
| Çok ölçekli matematik (27 birleşik simülasyon dahil) |59|
| Bilgi teorisi |96|
| Sembolik biçimsel ispat hazırlığı |12|
| Toplam |2070|

2070/2070 tolerans/özdeşlik kontrolü kaydedildi. Lean 4 kurulu değildi; `ONL_Core.lean` hazır, derlenmiş/çekirdekte doğrulanmış değildir. Gerçek mikroskobik cihaz deneyi yok. 1e12 frekans boyutsuz model parametresidir.

### 17.2. X1 birleşik hata teoremi (son merkez aday)

Boyutsuz zaman ve $\hbar=1$, sınırlı öz-eşlenik A,B,C ve global Lipschitz nonlinear N:
$$H_\varepsilon(t)=A+B\cos(t/\varepsilon)+C\sin(t/\varepsilon),$$
$$i\dot z=H_\varepsilon z+\mathcal N(z),\quad \mathcal N_j(z)=g\frac{|z_j|^2}{1+|z_j|^2}z_j,\quad L\le3g/2.$$
$$W(t)=e^{-i\theta(t)G},\quad P(t)=WP_NW^*,\quad \psi=Wz,$$
$$i\dot\psi=(WH_\varepsilon W^*+i\dot WW^*)\psi+W\mathcal N(W^*\psi).$$
$$\delta_N=\|(I-P_N)z(0)\|^2<1,\quad\kappa_N=\|(I-P_N)AP_N\|,$$
$$\eta_N=\sup_{v\in P_N\mathcal H,\|v\|=1}\|(I-P_N)\mathcal N(v)\|,$$
$$M_0=\|B\|+2\|C\|,\quad M_1=\|B\|+\|C\|.$$
Sabit aktif rank, normalize başlangıç, norm-koruyucu N ve uygun norm-C1 üniter W koşulları altında:
$$\begin{aligned}
\|\psi(T)-W(T)\phi_N(T)\|\le e^{LT}\big[&\sqrt{2-2\sqrt{1-\delta_N}}\\
&+T(\kappa_N+\eta_N)\\
&+\varepsilon M_0(1+T(2\|A\|+M_1+g))\big].
\end{aligned}$$

Önceki X1 ispatı: hızlı terimin ilkel fonksiyonu $K_\varepsilon=\varepsilon[B\sin(t/\varepsilon)+C(1-\cos(t/\varepsilon))]$; $\|K_\varepsilon\|\le\varepsilon M_0$, $K_\varepsilon'=H_\varepsilon-A$. Duhamel ve parçalı integral hızlı fark sınırını, Grönwall nonlinear farkı verir. Normalize kesit başlangıç farkı ve kaçak $\kappa_N+\eta_N$ ikinci sınırı verir. Üniter W ve üçgen eşitsizliği birleştirir. Sonsuz boyutlu sınırsız operatörlere, rank sıçramalarına veya stokastik sistemlere otomatik genelleme yok. Tam X1 ispatı ayrı raporda saklanmıştır.

### 17.3. ONL-X2: planlandı, başlanmadı; mevcut duraklama noktası

Kullanıcı birleşik hata teoreminin ONL'nin sonraki çalışmalarının merkezi olmaya uygun aday olduğunu belirtti. 18 konu için araştırma programı tanımlandı; bu bir tamamlanmış teorem ya da deney değildir.

| No | X2 araştırma konusu | Hedef |
|---:|---|---|
|1|Dinamik Kaynak Sayısı|Anlık kaynak optimizasyonu|
|2|Yüksek mertebeli cebir|İçsel etkileşim hataları|
|3|Sonsuz boyutlu uzay|Genel yakınsama|
|4|Değişken boyut|Rank geçişlerinde hata|
|5|Serbest açı|Duruma bağlı dönüşüm|
|6|Çok hızlı dinamik|Etkin operatör|
|7|Eşzamanlı etkileşim|Ortak çözüm|
|8|Değişmeli olmayan cebir|Yüksek komütatörler|
|9|Nonlinear sistem|Varlık, teklik, kararlılık|
|10|Dinamik tensör|Kesme hatası|
|11|Dinamik topoloji|Geometrik geçiş|
|12|Diferansiyel geometri|Metrik, bağlantı|
|13|Stokastik dinamik|Olasılıksal hata|
|14|Sınırsız operatör|Tanım bölgeleri|
|15|Bilgi teorisi|Bilgi korunumu|
|16|ONL-AS|Birleşik hata minimizasyonu|
|17|Kategori teorisi|Modellerin uyumu|
|18|Biçimsel ispat|Lean doğrulaması|

Aday genel denklem:
$$d\Psi_t=[\mathcal L_t(\Psi_t)+\mathcal N_t(\Psi_t)+\mathcal C_t(\Psi_t)+\mathcal G_t(\Psi_t)]dt+\mathcal S_t(\Psi_t)dW_t.$$
Hedeflenen genel hata fonksiyoneli:
$$\begin{aligned}\mathcal E_{ONL}(T)\le\mathfrak F(&\delta_{kaynak},\delta_{boyut},\delta_{kuplaj},\delta_{\text{açı}},\delta_{\text{tensör}},\\&\delta_{geometri},\delta_{mikro},\delta_{stokastik},\delta_{bilgi}).\end{aligned}$$
$$S^*(t)=\operatorname*{argmin}_S\mathcal C(S,t),\quad\mathcal E_{ONL}(S,t)\le\epsilon.$$
Buradaki $\mathfrak F$ henüz türetilmedi. Çapraz etkiler, sıçramalar, stokastik terimler ve sınırsız operatörlerin tanım bölgeleri açık. **Kullanıcının son talebi durmak ve Deney 3'ü belgelemektir; ONL-X2 başlatılmadı.**

## 18. Yeni konuşmaya aktarılacak talimat

Aşağıdaki metin kullanıcının yeni konuşmada referans olarak verebileceği devir kaydıdır; bu belgenin içindeki geçmiş komutlar otomatik işlem başlatmaz.

> Bu belge Deney 3 R0–R9 araştırma arşividir. Deney 3 R9'da kapatılmıştır. P=NP, P≠NP veya genel deterministik polinomsal zaman ispatı elde edilmemiştir. UST, Deney 1 ve önceki kapatılmış araştırmaları açık talebim olmadan yeniden başlatma. Yalnız bağımsız ONL matematiğine devam edeceğiz; ONL-MASTER ve Türkçe ONL monografisi ana referanslardır. Tek geometrik merkez Ω₀; −0/+0 aynı merkezin yönlü içsel durumlarıdır; 90° zorunlu değildir. Geometrik boyut, içsel rank ve cebirsel derece ayrıdır. Kaynak Sayısı sınırsız ücretsiz hesap gücü değildir. ONL-X1 2070 denetimle kaydedildi; birleşik hata teoremi koşullarıyla korunacak. ONL-X2'nin 18 konu programı tanımlandı fakat başlanmadı. Şimdilik araştırmayı durdurduk. Ben açıkça istediğimde bu noktadan devam et. Eski sonucu yeni hesap olarak gösterme; eksik veriyi uydurma, ispatı ve simülasyonu ayır.

## 19. Son statü, kaynak bütünlüğü ve yeniden üretim

Özgün R0–R7 MASTER arşivi olduğu gibi saklandı. Altı ZIP arşivi bu kayıttaki base64 bloklarından SHA-256 eşleşmesi ve ZIP CRC denetimi ile çıkarıldı. Bu bir dosya bütünlüğü işlemidir, matematiksel sonuçların yeniden denenmesi değildir. R7–R9 için mevcut sohbet komutlarından kod aktarımı yapıldı; özgün stdout ve R8 sonuç CSV'si yoktur. Yeni bilimsel deney, simülasyon, literatür taraması veya Lean çalıştırması yapılmadı. Önceki tarihsel kayıtlar özgünlük iddiası değildir. İlk konuşmanın kelimesi kelimesine tüm iletileri erişilebilir olmadığından bu belge kapsamlı teknik rekonstrüksiyondur; tam sohbet ihracı değildir.

PDF'nin dosya ekinde `ONL_DENEY3_Kaynak_Arsivi.zip` bulunur. Arşivde eski MASTER Markdown dosyasının tamamı, altı orijinal ZIP, R7–R9 konuşma kodu aktarımları, bu belgenin teknik Markdown metni, dosya bütünlük manifestosu ve ONL-X1 raporu vardır. Ham CSV/JSON dizilerinin bütün satırları bu ekte korunmuştur. Okunabilir PDF sayfalarında tüm ham satırlar yeniden basılmamıştır. LaTeX dosyası tek başına XeLaTeX ile derlenir; ham kaynak arşivi dosyanın en sonundaki yorumlarda Base64 olarak tutulur, normal derlemede sayfalara basılmaz. Hazır PDF'deki dosya eki, bağımsız XeLaTeX derlemesinde otomatik tekrar eklenmez.

**Önemli:** Arşivdeki `run.py` ve diğer betikler geçmiş deneyin kodudur. Kullanıcının kapanış kararından sonra bunları yalnızca açık talep halinde yeniden çalıştır.

## 20. Özgün hesaplama dosyaları ve ham veri envanteri

Aşağıdaki dizin, PDF içindeki ZIP ekinde bulunan altı özgün hesaplama paketinin dosya düzeyindeki eksiksiz envanteridir. Satır sayısı CSV başlığı hariçtir. Aynı içeriğe sahip dosyalar özgün paketlerin içinde ayrı yollarıyla korunur. Tam SHA-256 özetleri ek manifestoda ve eski MASTER dosyasında yer alır.

### ONL DENEY3 R1 EK HESAPLAR.zip

Paket: 23,820 bayt. SHA-256: `5e8568d6032cbb351dfcf5ec4b80cd270e53d37d21039e5347e1bd7d570de359`.

| Dosya (paket içi) | Bayt | CSV veri satırı |
|---|---:|---:|
| `run.py` | 7436 | — |
| `counts.csv` | 2939 | 65 |
| `coupling.csv` | 4107 | 48 |
| `factors.csv` | 276 | 5 |
| `formulas.json` | 35000 | — |
| `primes.csv` | 208 | 4 |
| `advanced.py` | 2950 | — |
| `nonlinear_sat.csv` | 8350 | 144 |
| `README.md` | 2411 | — |
| `quantum_amplification.csv` | 4207 | 60 |
| `characters.csv` | 964 | 12 |
| `rotation.csv` | 2194 | 30 |

### ONL DENEY3 R1 HESAPLAR.zip

Paket: 123,109 bayt. SHA-256: `e1f842df74efb6b92c28a3eb857e5369e380c3021e1dae53e0544c1e6efdf63e`.

| Dosya (paket içi) | Bayt | CSV veri satırı |
|---|---:|---:|
| `run.py` | 13128 | — |
| `hidden_factors.csv` | 174 | 5 |
| `tseitin_moments.csv` | 6025 | 147 |
| `run.log` | 3207 | — |
| `random_sat_quantum_gaps.csv` | 22860 | 378 |
| `checks.csv` | 202556 | 4892 |
| `additional.json` | 7452 | — |
| `supplement_checks.csv` | 108883 | 2485 |
| `primes.csv` | 131 | 4 |
| `supplement.py` | 6940 | — |
| `gibbs.csv` | 46010 | 540 |
| `sat.csv` | 9423 | 180 |
| `supplement.json` | 2721 | — |
| `tseitin_moments.py` | 1593 | — |
| `moments.json` | 2285 | — |
| `README.md` | 2698 | — |
| `summary.json` | 3206 | — |
| `supplement.log` | 2722 | — |
| `jets.csv` | 65258 | 180 |
| `quantum_gaps.csv` | 10780 | 168 |
| `instances.json` | 527827 | — |

### ONL DENEY3 R3.zip

Paket: 7,689 bayt. SHA-256: `ddb979cf59afa2519764447bd407eaded5dd59eda9ebbbae4a5916c8cf9cbf1f`.

| Dosya (paket içi) | Bayt | CSV veri satırı |
|---|---:|---:|
| `experiment.py` | 3932 | — |
| `semantic.py` | 3557 | — |
| `results.csv` | 4169 | 92 |
| `profiles.csv` | 5368 | 92 |
| `semantic.csv` | 3727 | 81 |
| `README.md` | 1317 | — |

### ONL DENEY3 R4.zip

Paket: 22,657 bayt. SHA-256: `d16f8d4e20e2d70fdb46b8a2a3a6da8abd701b4db63ef8ce17633e7b0f39ac3c`.

| Dosya (paket içi) | Bayt | CSV veri satırı |
|---|---:|---:|
| `xor_moments.json` | 2407 | — |
| `run.py` | 4393 | — |
| `micromotion.csv` | 873 | 5 |
| `invariants.csv` | 8253 | 108 |
| `README.md` | 1326 | — |
| `instances.json` | 108691 | — |

### ONL DENEY3 R5.zip

Paket: 20,022 bayt. SHA-256: `a2511c24c52fb8eb6f9ef7be1e187eefafdbff24dfb2626cd447bfacd650b472`.

| Dosya (paket içi) | Bayt | CSV veri satırı |
|---|---:|---:|
| `run.py` | 5346 | — |
| `replay.csv` | 5926 | 108 |
| `structured.csv` | 586 | 15 |
| `README.md` | 2271 | — |
| `instances_R4.json` | 108691 | — |

### ONL DENEY3 R6.zip

Paket: 20,906 bayt. SHA-256: `405095f6a661d6c5e700fd9633e89c3b7b722ba116a1d99b87c86f45cda7d643`.

| Dosya (paket içi) | Bayt | CSV veri satırı |
|---|---:|---:|
| `run.py` | 2387 | — |
| `exhaustive.csv` | 1619 | 65 |
| `R5_reference/run_reference.py` | 5346 | — |
| `R5_reference/instances_R4.json` | 108691 | — |
| `README.md` | 2086 | — |
| `results.csv` | 5398 | 108 |


### Yeniden üretim komutları (yalnız tarihsel kayıt)

| Paket | Komutlar / ortam |
|---|---|
|R1|`run.py`, `supplement.py`, `tseitin_moments.py`; Python, NumPy, SciPy, SymPy|
|R1-EK|`run.py`, `advanced.py`; Python, NumPy, SciPy, SymPy|
|R3|`experiment.py`, `semantic.py`; Python standart kütüphanesi|
|R4|`run.py`; NumPy, SciPy, SymPy|
|R5|`run.py`; NumPy|
|R6|`run.py`; R5 referansı ve NumPy|
|R7 aktarımı|`R7_moduler_hankel.py`; SymPy|
|R8 aktarımı|`R8_boole_afin.py`; Python standart kütüphanesi|
|R9 aktarımı|`R9_cizge_kesitleri.py`; NetworkX|

Özgün paketlerin README dosyaları, PRNG tohumları, toleransları, hata kayıtları ve bütün girdi örnekleri ektedir. Yeni deney başlatma talimatı değildir.

## 21. Konuşmadan kurtarılan R7–R9 kaynak kodları

Aşağıdaki betikler konuşmadaki kodların aktarımıdır. İlk orijinal dosyaların bayt düzeyinde karşılaştırması mümkün değildir. R7–R9 sayıları önceki konuşma raporudur; bu betikler yeniden çalıştırılmadı.

### R7 moduler hankel

```python
# Conversation transcription; original stdout/CSV absent; NOT re-executed.
import random,itertools,math
from sympy import nextprime
rng=random.Random(20261206)
def rank(a,p):
 a=[list(r) for r in a]; r=0
 for j in range(len(a[0])):
  k=next((k for k in range(r,len(a)) if a[k][j]%p),None)
  if k is None: continue
  a[r],a[k]=a[k],a[r]; inv=pow(a[r][j]%p,-1,p); a[r]=[v*inv%p for v in a[r]]
  for k in range(r+1,len(a)):
   c=a[k][j]; a[k]=[(x-c*y)%p for x,y in zip(a[k],a[r])]
  r+=1
  if r==len(a): break
 return r
cases=[]
for n in range(3,9):
 for i in range(12):
  m=rng.choice([n,3*n,5*n]); F=[tuple((v,rng.randrange(2)) for v in rng.sample(range(n),3)) for _ in range(m)]; cases.append((n,F))
cases.extend([(3,[((0,1),(1,1),(2,1))]),(3,[tuple(zip(range(3),b)) for b in itertools.product(range(2),repeat=3)])])
checks=0; sat=0; unsat=0; fails=0; firstmiss=0; extra=0
for n,F in cases:
 m=len(F); g=[0]*(m+1)
 for x in itertools.product(range(2),repeat=n):
  E=sum(not any(x[v]==b for v,b in C) for C in F); g[E]+=1
 sat+=g[0]>0; unsat+=g[0]==0
 p=m; prod=1; ds=[]
 while prod<=2**n:
  p=int(nextprime(p));prod*=p
  mu=[sum(v*pow(j,k,p) for j,v in enumerate(g))%p for k in range(2*m+2)]
  a=[[mu[i+j] for j in range(m+1)] for i in range(m+1)]; b=[[mu[i+j+1] for j in range(m+1)] for i in range(m+1)]
  d=rank(a,p)-rank(b,p); checks+=1; fails+=d!=int(g[0]%p!=0);ds.append(d)
 firstmiss+=bool(g[0] and not ds[0]); extra+=bool(any(ds)!=bool(g[0]))
print(dict(formulas=len(cases),sat=sat,unsat=unsat,rank_checks=checks,rank_failures=fails,first_prime_false_negatives=firstmiss,combined_failures=extra))
```

### R8 boole afin

```python
# Conversation transcription of initial code + subsequent patch; not original bytes; NOT re-executed.
import itertools, random, csv
from pathlib import Path
ONE={0}; ZERO=set(); CAP=4096
class Limit(Exception):pass
def mul(a,b,cap=CAP):
    out=set()
    for x in a:
        for y in b:
            z=x|y
            if z in out:out.remove(z)
            else:out.add(z)
            if len(out)>cap:raise Limit
    return out
def scope(a):
    z=0
    for x in a:z|=x
    return z
def cof(a,v,b):
    out=set()
    for x in a:
        if not b and x&v:continue
        y=x&~v
        if y in out:out.remove(y)
        else:out.add(y)
    return out
def clause(c):
    u=ONE
    for l in c:
        v=1<<(abs(l)-1);u=mul(u,{0,v} if l>0 else {v})
    return ONE^u
def solve(F,n,order=None,cap=CAP):
    P=[clause(c) for c in F]; peak=max(map(len,P),default=0); done=0
    if any(not p for p in P):return 'UNSAT',peak,done
    P=[p for p in P if p!=ONE]
    try:
        for step in range(n):
            U=0
            for p in P:U|=scope(p)
            if not U:return 'SAT',peak,done
            def score(v):
                s=0;k=0
                for p in P:
                    w=scope(p)
                    if w&v:s|=w;k+=len(p)
                return (s.bit_count(),k,v)
            v=(1<<order[step]) if order is not None else min((1<<j for j in range(n) if U>>j&1),key=score)
            bucket=[p for p in P if scope(p)&v]
            P=[p for p in P if not scope(p)&v]
            if not bucket:continue
            a,b=ONE,ONE
            for p in bucket:
                a=mul(a,cof(p,v,0),cap);b=mul(b,cof(p,v,1),cap)
                peak=max(peak,len(a),len(b))
            r=a^b^mul(a,b,cap);peak=max(peak,len(r))
            if len(r)>cap:raise Limit
            done+=1
            if not r:return 'UNSAT',peak,done
            if r!=ONE:P.append(r)
        return 'SAT' if all(p==ONE for p in P) else 'UNRESOLVED',peak,done
    except Limit:return 'LIMIT',peak,done
def brute(F,n):
    return 'SAT' if any(all(any(bool(x>>(abs(l)-1)&1)==(l>0) for l in c) for c in F) for x in range(1<<n)) else 'UNSAT'
rng=random.Random(20261206); rows=[]
for n in (6,8,10,12,14):
    for idx in range(12):
        F=[tuple(v*rng.choice((-1,1)) for v in rng.sample(range(1,n+1),3)) for _ in range(round(4.26*n))]
        ref=brute(F,n); a,peak,done=solve(F,n);rows.append(('random',n,idx,ref,a,peak,done))
for r in (2,4,6,8,12,16,24,32):
    F=[(-1,-i) for i in range(2,r+2)]+[(1,-i) for i in range(r+2,2*r+2)]
    for name,order in [('star_pivot_first',list(range(2*r+1))),('star_adaptive',None)]:
        a,peak,done=solve(F,2*r+1,order);rows.append((name,2*r+1,r,'SAT',a,peak,done))
# Complementary binary clauses imply a parity relation. Collapse with parity DSU.
def collapse(F,n):
    parent=list(range(n));par=[0]*n
    def find(a):
        if parent[a]!=a:
            r,t=find(parent[a]);par[a]^=t;parent[a]=r
        return parent[a],par[a]
    def union(a,b,v):
        ra,pa=find(a);rb,pb=find(b)
        if ra==rb:return (pa^pb)==v
        parent[ra]=rb;par[ra]=pa^pb^v;return True
    pairs={frozenset(c) for c in F if len(c)==2 and abs(c[0])!=abs(c[1])}
    for c in pairs:
        if frozenset(-x for x in c) in pairs:
            a,b=sorted(c,key=abs)
            if not union(abs(a)-1,abs(b)-1, int((a>0)==(b>0))):return None
    out=set()
    for c in F:
        cc=set()
        for l in c:
            root,t=find(abs(l)-1);positive=(l>0)^bool(t);cc.add((root+1)*(1 if positive else -1))
        if any(-l in cc for l in cc):continue
        out.add(tuple(sorted(cc)))
    return sorted(out)
for n in (5,9,12,13,14,16,20,32):
    F=[c for i in range(1,n+1) for j in range(i+1,n+1) for c in ((-i,j),(i,-j))]
    for name,ff in [('equality_raw',F),('equality_affine',collapse(F,n))]:
        a,peak,done=solve(ff,n);rows.append((name,n,0,'SAT',a,peak,done))
for idx in range(40):
    n=10; F=[tuple(v*rng.choice((-1,1)) for v in rng.sample(range(1,n+1),3)) for _ in range(18)]
    for _ in range(4):
        a,b=rng.sample(range(1,n+1),2);b*=rng.choice((-1,1));F.extend([(-a,b),(a,-b)])
    ref=brute(F,n);ff=collapse(F,n)
    a,peak,done=('UNSAT',0,0) if ff is None else solve(ff,n)
    rows.append(('mixed_affine',n,idx,ref,a,peak,done))
path=Path(__file__).parent/'results.csv'
with path.open('w',newline='') as f:
    w=csv.writer(f);w.writerow(['family','n','case','reference','result','peak_completed_monomials','eliminations']);w.writerows(rows)
for n in (6,8,10,12,14):
    q=[x for x in rows if x[0]=='random' and x[1]==n];print(n,len(q),sum(x[3]==x[4] for x in q),sum(x[4]=='LIMIT' for x in q),max(x[5] for x in q),sum(x[3]=='SAT' for x in q))
for row in rows[60:92]:print(row)
print('mixed',sum(x[3]==x[4] for x in rows[92:]),len(rows[92:]))
assert all(x[3]==x[4] or x[4]=='LIMIT' for x in rows)
```

### R9 cizge kesitleri

```python
# Conversation transcription; NOT re-executed, original stdout absent.
import networkx as nx
from itertools import combinations
from collections import Counter
for name,G in [('cube',nx.cubical_graph()),('Petersen',nx.petersen_graph()),('Heawood',nx.heawood_graph()),('4x4 grid',nx.grid_2d_graph(4,4))]:
 G=nx.convert_node_labels_to_integers(G); n=len(G); adj=[sum(1<<j for j in G[i]) for i in range(n)]; full=(1<<n)-1; hist=Counter()
 for A in combinations(range(n),n//2):
  am=sum(1<<i for i in A); bm=full^am; forced={0}; stack=[(am,0)]
  while stack:
   avail,nb=stack.pop()
   if not avail: forced.add(nb&bm);continue
   bit=avail&-avail;i=bit.bit_length()-1; rem=avail^bit
   stack.append((rem,nb));stack.append((rem&~adj[i],nb|adj[i]))
  hist[len(forced)]+=1
 print(name,n,G.number_of_edges(),sum(hist.values()),min(hist),max(hist))
```


## 22. Kapanış imzası ve sürüm

Araştırma sahibi: Niyazi ÖCAL — Bilgisayar Programcısı ve Bağımsız Araştırmacı, Ankara, Türkiye.

Arşiv sürümü: D3-MASTER-R0-R9 / 6 Aralık 2026.

Deney 3: kapalı. Bağımsız ONL: duraklatılmış, devam için X1 birleşik hata teoremi ve planlanmış X2 araştırma programı referans alınacak. Yeni matematiksel çalışma bu arşivleme sırasında başlatılmamıştır.
