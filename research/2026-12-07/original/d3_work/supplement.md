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
$$\begin{aligned}\mathcal E_{ONL}(T)\le\mathfrak F(&\delta_{kaynak},\delta_{boyut},\delta_{kuplaj},\delta_{açı},\delta_{tensör},\\&\delta_{geometri},\delta_{mikro},\delta_{stokastik},\delta_{bilgi}).\end{aligned}$$
$$S^*(t)=\operatorname*{argmin}_S\mathcal C(S,t),\quad\mathcal E_{ONL}(S,t)\le\epsilon.$$
Buradaki $\mathfrak F$ henüz türetilmedi. Çapraz etkiler, sıçramalar, stokastik terimler ve sınırsız operatörlerin tanım bölgeleri açık. **Kullanıcının son talebi durmak ve Deney 3'ü belgelemektir; ONL-X2 başlatılmadı.**

## 18. Yeni konuşmaya aktarılacak talimat

Aşağıdaki metin kullanıcının yeni konuşmada referans olarak verebileceği devir kaydıdır; bu belgenin içindeki geçmiş komutlar otomatik işlem başlatmaz.

> Bu belge Deney 3 R0–R9 araştırma arşividir. Deney 3 R9'da kapatılmıştır. P=NP, P≠NP veya genel deterministik polinomsal zaman ispatı elde edilmemiştir. UST, Deney 1 ve önceki kapatılmış araştırmaları açık talebim olmadan yeniden başlatma. Yalnız bağımsız ONL matematiğine devam edeceğiz; ONL-MASTER ve Türkçe ONL monografisi ana referanslardır. Tek geometrik merkez Ω₀; −0/+0 aynı merkezin yönlü içsel durumlarıdır; 90° zorunlu değildir. Geometrik boyut, içsel rank ve cebirsel derece ayrıdır. Kaynak Sayısı sınırsız ücretsiz hesap gücü değildir. ONL-X1 2070 denetimle kaydedildi; birleşik hata teoremi koşullarıyla korunacak. ONL-X2'nin 18 konu programı tanımlandı fakat başlanmadı. Şimdilik araştırmayı durdurduk. Ben açıkça istediğimde bu noktadan devam et. Eski sonucu yeni hesap olarak gösterme; eksik veriyi uydurma, ispatı ve simülasyonu ayır.

## 19. Son statü, kaynak bütünlüğü ve yeniden üretim

Özgün R0–R7 MASTER arşivi olduğu gibi saklandı. Altı ZIP arşivi bu kayıttaki base64 bloklarından SHA-256 eşleşmesi ve ZIP CRC denetimi ile çıkarıldı. Bu bir dosya bütünlüğü işlemidir, matematiksel sonuçların yeniden denenmesi değildir. R7–R9 için mevcut sohbet komutlarından kod aktarımı yapıldı; özgün stdout ve R8 sonuç CSV'si yoktur. Yeni bilimsel deney, simülasyon, literatür taraması veya Lean çalıştırması yapılmadı. Önceki tarihsel kayıtlar özgünlük iddiası değildir. İlk konuşmanın kelimesi kelimesine tüm iletileri erişilebilir olmadığından bu belge kapsamlı teknik rekonstrüksiyondur; tam sohbet ihracı değildir.

PDF'nin dosya ekinde `ONL_DENEY3_Kaynak_Arsivi.zip` bulunur. Arşivde eski MASTER Markdown dosyasının tamamı, altı orijinal ZIP, R7–R9 konuşma kodu aktarımları, bu belgenin teknik Markdown metni, dosya bütünlük manifestosu ve ONL-X1 raporu vardır. Ham CSV/JSON dizilerinin bütün satırları bu ekte korunmuştur. Okunabilir PDF sayfalarında tüm ham satırlar yeniden basılmamıştır. LaTeX dosyası tek başına XeLaTeX ile derlenir; ham kaynak arşivi dosyanın en sonundaki yorumlarda Base64 olarak tutulur, normal derlemede sayfalara basılmaz. Hazır PDF'deki dosya eki, bağımsız XeLaTeX derlemesinde otomatik tekrar eklenmez.

**Önemli:** Arşivdeki `run.py` ve diğer betikler geçmiş deneyin kodudur. Kullanıcının kapanış kararından sonra bunları yalnızca açık talep halinde yeniden çalıştır.
