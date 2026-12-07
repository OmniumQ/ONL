# ONL — 15 sonuç, varsayımlar ve ispatlar

Bu belge 7 Aralık 2026 konuşmasındaki 15 maddelik envanteri matematiksel olarak düzenler. Dört ana teorem ve 11 destekleyici sonuç; birbirlerinden tamamen bağımsız özgün teoremler oldukları iddia edilmez. Tarihsel yüzlerce önerme, türetim, deney ve karşı örnek kendi özgün kaynaklarında saklanır. Bilinen cebir, TDVP, dinamik programlama, stabilizatör ve Möbius araçları kullanılır. Yeni bir akademik öncelik iddiası yoktur.

## T01 — Tutarlılık

$K$ bir cisim, $E$ bir $K$-vektör uzayı. $K\oplus E$ üzerinde $(a,u)(b,v)=(ab,av+bu)$ ve bileşensel toplama. Üçlü çarpım her iki parantezlemede $(abc,ab w+ac v+bc u)$ verir; dağılım ve değişme açık, birim $(1,0)$. İzdüşüm $\pi(a,u)=a$, yerleştirme $\iota(a)=(a,0)$; $\pi\iota=\mathrm{id}$ ve $\pi$ cebir homomorfizmasıdır. $I=0\oplus E$, $I^2=0$, $a\ne0$ için ters $(a^{-1},-u/a^2)$ çarpılarak doğrulanır. $a=0$ terslenemez. Analitik fonksiyonun geçerli Taylor açılımında $u^2=0$ olduğundan $F_{\rm ONL}(a,u)=(f(a),f'(a)u)$. Sonuç:

$$\boxed{\pi\circ F_{\rm ONL}=F_{\rm std}\circ\pi}$$

Bu belirli cebirsel/analitik gerçekleştirimlerde **ispatlanmış** özelliktir; yapılacak bir görev değildir. Genel kuplajlı dinamikte klasik alt model/limit için yeniden koşul gerekir. Üniter ve norm-türevlenebilir $U$ için $U^\dagger U=I$ türevinden $A=U^\dagger\dot U$ anti-Hermityendir. $H'=U^\dagger HU-i\hbar A$ sonlu boyutta Hermityen, norm korunur. Sonsuz boyutta tanım bölgeleri ayrıca gerekir.

## T02 — Dinamik matematiksel temsil

Sonlu ortogonal direkt toplam $\mathcal H=\bigoplus_i\mathcal H_i$, $P_iP_j=\delta_{ij}P_i$, $\sum P_i=I$. $z=U^\dagger\Psi$ türevinden $\dot z=U^\dagger F(t,Uz)-U^\dagger\dot U z$. Referans $y=\sum y_i$, $y_i=P_i y$, $y_S=\sum_{i\in S}y_i$. Ortogonallikten

$$\|y-y_S\|^2=\sum_{i\notin S}\|y_i\|^2.$$

$\tilde\Psi=Uy_S$ aynı hatayı taşır. Temsil, bütün referans bileşenlerinin ücretsiz hesaplandığı anlamına gelmez. Doğrudan toplam ile T05–T12 tensör çarpımı ayrı modellerdir.

## T03 — Optimum kaynak çizelgesi

$M$ zaman aralığı, $n$ kaynak, $s_{ik}\in\{0,1\}$ yalnız etkinlik göstergesi. Maliyet $C=\sum_{ik}(c_{ik}s_{ik}+\gamma_{ik}|s_{ik}-s_{i,k-1}|)$; başlangıç $s_{i0}$ verilmiş, terminal maliyeti varsa açıkça eklenir. Her $r_{ik}(p,s)\ge0$ doğrulanmış, toplamsal yerel hata üst sınırı. $B_\varepsilon=e^{-LT}\varepsilon-E_0-\int R_0$. Kabul edilebilir sonlu ailede $\sum r_{ik}\le B_\varepsilon$ sağlayan minimum maliyet vardır (küme boş ise infeasible). T04 çözümü verir. Optimum, sertifika sağlayan çizelgeler arasındadır; gerçek hata kısıtlı bütün olası temsillerin optimumu olduğu ileri sürülmez.

## T04 — Hesaplanabilirlik

$h>0$, $\hat r=\lceil r/h\rceil$, $B=\lfloor B_\varepsilon/h\rfloor$. Bir kaynak için $D_{i,0}(s_{i0},0)=0$, diğerleri $+\infty$.

$$D_{i,k}(s,b)=\min_{p\in\{0,1\}}\big[D_{i,k-1}(p,b-\hat r_{ik}(p,s))+c_{ik}s+\gamma_{ik}|s-p|\big].$$
$$A_i(b)=\min_s D_{i,M}(s,b),\quad V_i(b)=\min_{0\le q\le b}[V_{i-1}(b-q)+A_i(q)],\quad V_0(0)=0.$$

Diğer $V_0$ ve geçersiz bütçeler sonsuz. İlk bağıntı son durumu ve harcanmış bütçeyi sabit tutan bütün geçmişleri kapsar. İkinci, bütçenin bütün dağılımlarını kapsar. İndüksiyonla tamlık ve optimal alt yapı; son optimum $\min_{b\le B}V_n(b)$. Yukarı yuvarlama $\sum r\le h\sum\hat r\le B_\varepsilon$ garanti eder. İşlem sayısı $O(nMB+nB^2)$ (birim maliyetli aritmetik), bit boyutu ayrıca. Psödo-polinomsal; $B$ polinomsal sınırlıysa polinomsal. Yuvarlama kabul edilebilir gerçek çizelgeleri dışlayabilir; yuvarlanmamış optimum garantisi yoktur. `src/reproduce_core.py` bu bağıntıyı kesin tamsayılarla örnekler.

## T05 — Kesin çoklu kaynak artığı

$\Psi=\bigotimes_i\psi_i$, normalize. $P_i=|\psi_i\rangle\langle\psi_i|$, $Q_i=I-P_i$, $\Pi_T=\bigotimes_i (Q_i\text{ if }i\in T, P_i\text{ otherwise})$. Karşılıklı ortogonal, toplamları $I$. $V$ anlık vektör alanı (normalize manifold söz konusuysa $\operatorname{Re}\langle\Psi,V\rangle=0$; Schrödinger için $V=-iH\Psi/\hbar$). $\Gamma_T=\|\Pi_T V\|^2$. Bir bölümleme $\mathcal P$ için blok-çarpım konisinin teğet uzayı, boş bileşen ve bir blok içinde kalan $T$ bileşenlerinin doğrudan toplamıdır. Ortogonal izdüşüm minimum artığı verir:

$$R_{\mathcal P}^2=\sum_{T:\not\exists B\in\mathcal P:T\subseteq B}\Gamma_T.$$

Normalize manifold için yukarıdaki norm-teğet koşulu boş bileşeni uygun kılar. İspat: tek bloğun türevi, yalnız o blokta uyarım üretir; bu türevler bütün tek blok bileşenlerini kapsar; diğerleri ortogonaldir. İkili özel durumda birleştirme artık karesini $\Gamma_{ab}$ azaltır. Örnek $H=JX_1X_2X_3$, $\Psi=|000\rangle$: tüm çift $\Gamma$ sıfır, üçlü $J^2/\hbar^2$. $\theta=Jt/\hbar$, çözüm $\cos\theta|000\rangle-i\sin\theta|111\rangle$; $\theta=\pi/4$'te iki bloklu normalize çarpımdan minimum norm uzaklığı $\sqrt{2-\sqrt2}$ (Schmidt en büyük katsayısı $1/\sqrt2$).

## T06 — Minimum etkin bölümleme

$\mathcal E=\{T:|T|\ge2,\Gamma_T>0\}$. T05'te sıfır artık iff her hiperkenar bir blok içinde. Dolayısıyla her bağlı bileşen herhangi bir sıfır-artık çözümünün bir bloğuna dahil olmalıdır; bağlı bileşenlerin kendileri geçerlidir. Benzersiz en ince bölümleme $\mathrm{CC}(I,\mathcal E)$. Yerel boyut $d_i\ge2$ ise yoğun blok katsayısı toplamı $\sum_B\prod_{i\in B}d_i$ birleşmeyle azalmaz ($ab\ge a+b$ for $a,b\ge2$). Anlık sonuç, dinamik tamlık değil.

## T07 — Sınırlı mertebeli seçim

$H=\sum_{\ell=1}^M c_\ell\bigotimes_{i\in S_\ell}A_{\ell i}$, diğer yerlerde birim, $|S_\ell|\le k$. $Q_i\psi_i=0$ olduğundan $\Pi_T H\Psi=0$ if hiçbir $S_\ell\supseteq T$ değil. En fazla $M2^k$ aday destek; her norm karesi yerel iç çarpım çarpımlarının çift terim toplamından hesaplanır. Sabit $k$, etkin sonlu yerel boyut ve kesin karşılaştırılabilir aritmetikte polinomsal işlem sayısı. Blok evrimi genel durumda üstel olabilir. $k$ veya giriş bit maliyetleri kontrolsüz ise bu sonuç genel polinomsallık değildir.

## T08 — Küresel yaklaşık optimizasyon

Açıkça verilen sonlu katmanlı kaynak grafiği, negatif olmayan rasyonel maliyet ve toplamsal hata, en fazla $N$ kenarlı yollar; hedef toplam hata bütçesi. Optimal yolun en büyük pozitif kenar maliyeti $g$, $\Delta=\eta g/N$, $\hat c=\lfloor c/\Delta\rfloor$. Kenarlar $c\le g$ ile sınırlı. En fazla $N^2/\eta$ ölçekli toplam maliyet. Dinamik programlamayla her ölçekli maliyet için minimum gerçek hata tutulur; geçerli en düşük ölçekli maliyet yolu seçilir. Gerçek hata yuvarlanmaz. Optimumun maliyetinden en çok $N\Delta\le\eta C^*$ fazladır. $g$ bilinmiyorsa her pozitif kenar maliyeti denenir; sıfır maliyetli yol ayrı kontrol edilir. Böylece $C\le(1+\eta)C^*$, kesin bütçe. Polinomsallık **verilmiş grafik** ve $1/\eta$ içindir; grafik oluşturma maliyeti yok sayılmaz. Kısıtlı en kısa yol yöntemlerinin uygulanmasıdır.

## T09 — Birikimli kuantumsal faz ayrıştırması

Ortak ürün bazında $\Psi(x,t)=\prod_i a_i(x_i)e^{-i\Phi(x,t)}$, tüm $a_i(x_i)\ne0$. Referans değerler seç. $D_S\Phi=\sum_{U\subseteq S}(-1)^{|S|-|U|}\Phi(x_U^0,t)$. Möbius terslemesiyle $\Phi=\sum_S D_S\Phi$. Faz fonksiyonu modulo $2\pi$ bloklara ayrılır iff bloklar arası tüm $D_S\Phi\equiv0\pmod{2\pi}$: yeterlilik toplamdan, gereklilik blok fonksiyonuna dış değişken farkı uygulayarak çıkar. Çarpım durumundan ayrışan faz, sıfır olmayan başlangıç genlikleri bölünerek elde edilir; fazlar modulo $2\pi$. Etkin hipergrafın bağlı bileşenleri en ince tam blokları verir. Faz hesapları ve sıfır mod $2\pi$ kararları girdi varsayımıdır; keyfî fonksiyon için etkin algoritma değildir.

## T10 — Kesin zamansal kaynak optimizasyonu

Sonlu bilinen atomik zaman aralıklarında gerekli en ince bölümlemeler $\mathcal P_k$ (T09 veya T11/T12). Sabit bir bölümleme ile $i..j$ aralığının tam temsili için ortak kabalaştırma gerekir, en ince olan $\bigvee_{k=i}^j\mathcal P_k$. Yoğun blok maliyeti $C_{ij}=(\sum_{k=i}^j\Delta t_k)\sum_{B\in\vee\mathcal P_k}\prod_{v\in B}d_v$. Her değişimde sabit $\lambda\ge0$, yalnız atomik sınırlarda değişim. $V(0)=-\lambda$, $V(j)=\min_{1\le i\le j}[V(i-1)+C_{ij}+\lambda]$. Her çizelge sabit segmentlere bölünür; her segmentin en ince geçerli ortak bölümlemesine geçmek maliyeti artırmaz. Komşu aynı bölümlemeler varsa birleştirilir; $\lambda\ge0$. Son segment ayrımına göre indüksiyon tam optimumu ispatlar. Uç noktalardaki durumlar sürekli ise iç aralık koşulunun limiti de geçerli. $O(M^2)$ segment değerlendirmesi; bölümleme birleştirme ve maliyet hesapları ayrıca. Modeldeki temsil hatası sıfır, maliyet yoğun blok katsayısı×zaman ve sabit geçiştir; genel işlem süresi değildir.

## T11 — Sürekli Pauli dönüşümünde saflık

Saf stabilizatör $|\psi_0\rangle$, Hermityen Pauli $P^2=I$, $|\psi_\theta\rangle=e^{-i\theta P}|\psi_0\rangle$. Her kesit $A$ için $p_A(\theta)=2^{-|A|}\sum_{R\in\mathcal Q_A}\langle R\rangle_\theta^2$ (işaretsiz Hermityen Pauli baz). Komütatif $R$ değişmez; antikomütatif $R$ için $U^\dagger R U=R\cos2\theta+iPR\sin2\theta$. $R$ ve $iPR$ antikomütatif, stabilizatör beklentileri 0 veya ±1; ikisi birden sıfırdan farklı olamaz. Kare çapraz terimi yok. Sonuç:

$$p_A(\theta)=\cos^2(2\theta)p_A(0)+\sin^2(2\theta)p_A(\pi/4).$$

Her iki ağırlık pozitifken $p_A=1$ iff iki uç saflığı da 1. Saf bütün durumda bu tam çarpım kesiti demektir. Uçlar Clifford olduğundan ardışık $\pi/4$ Pauli dönüşümleri (birbirleriyle komütatif olmak zorunda değil) için indüksiyon. İç noktalarda stabilizatör olmak zorunda değildir. Genel açılı ardışık dönüşümlere aynı uç varsayımı olmadan uygulanmaz.

## T12 — Stabilizatör kaynak bölümleme

$n$ bağımsız üreteç, ikili $G=[G_X|G_Z]$, $G_A$ kesite ait sütunlar. Yalnız $A$ üzerinde destekli stabilizatörlerin boyutu $n-\operatorname{rank}G_{\bar A}$. Saflık $2^{n-\operatorname{rank}G_{\bar A}-|A|}$. Saf toplamda iki tarafın aynı Schmidt spektrumu olduğundan çarpım kesiti iff $\operatorname{rank}G_A+\operatorname{rank}G_{\bar A}=n$. Bu rank eşitliği satır uzayının iki destekli altuzayın direkt toplamı olmasıyla eşdeğer. RREF bazında doğrudan toplam kesitlerinin pivot ve pivot dışı bileşenleri birbirine karışmaz: her pivot sütununun birim vektörünün destekli altuzayda üretilen satırı tektir. Dolayısıyla RREF satır destekleri üzerinde kuantum kaynakları birleştirmek en ince ayrışmayı verir (X/Z sütunları aynı kaynakta gruplanır). İç dönüşüm aralığının en ince bölümlemesi T11 ile iki uç bölümlemesinin birleşimi. Gauss eliminasyonu $O(n^3)$ ikili işlem; $M$ dönüşüm için T10 ile kaba $O(Mn^3+M^2n^2)$; zaman/maliyet bit boyutu ayrıca. Tam yoğun durum üretimi bu sınırın konusu değildir.

## T13 — Zorunlu kaynak bağımlılığı

Sonlu ürün $X=\prod_i X_i$, fonksiyon $f:X\to Y$; $|\Psi_f\rangle=|X|^{-1/2}\sum_x|x\rangle|f(x)\rangle$. $D(f)$ diğer girdiler sabitken değeri değiştirebilen kaynakların kümesi. Etkisiz kaynak $i$ üzerinde eşit süperpozisyon çarpan olarak ayrılır. Tersine çıktıdan ayrı bir bloğu düşün. Ürün ölçüm dağılımı tüm girdilere pozitif olasılık verir, çıktı diğer bloğun girdilerinden koşullu bağımsızdır (çıktı bloğunun girdileri sabitken). Çıktı deterministik olduğundan bu bloğun girdileri değiştirilse de $f$ değişemez. Bu yüzden $D(f)$ ile tek çıktı register'ı aynı blokta; diğer kaynaklar singleton. Bu en ince tam bölümlemedir.

## T14 — Kaynak seçimi / P–NP koşullu eşdeğerliği

Boolean SAT formülü $F$ için $g(x,y)=yF(x)$. $y\in D(g)$ iff $F$ tatmin edilebilir. Polinomsal devre ile $g$ hesabı ve tersinir compute-copy-uncompute, eşit süperpozisyondan $|\Psi_g\rangle$ hazırlar. Devreyle temsil edilmiş bu ailede kesin klasik deterministik polinomsal zorunlu kaynak seçimi SAT çözer; $P=NP$ sonucu. Tersine her $i$ için iki tanık girdinin yalnız $i$'de farklı ve çıktılarının farklı olması NP denetimidir; $P=NP$ varsayımında polinomsal, $n$ çağrı yeterli. Bu aileye özgü eşdeğerliktir. Çözüm sayısı $m$, $p=m/2^{n+1}\le1/2$. Çıktının Schmidt katsayıları $\sqrt{1-p},\sqrt p$, minimum normalize çarpım uzaklığı $\sqrt{2-2\sqrt{1-p}}\ge\sqrt p$. En az bir çözümde $\ge2^{-(n+1)/2}$. Üstel küçük toleransa bit uzunluğunda polinomsal, kesin minimum ayrıştırma kararı aynı engeli taşır; sabit tolerans için bu ispat yeterli değildir.

## T15 — Küresel doğruluk ve hata garantisi

$\dot z=G(t,z)$, $G$ Lipschitz sabiti $L\ge0$; parçalı mutlak sürekli $y_S$ ve sıçrama $J_k=\|y_S(t_k^+)-y_S(t_k^-)\|$. Sürekli aralıkta $e'=\frac{d}{dt}\|z-y_S\|\le L e+R_S$ üst türev anlamında; integral çarpanı $e^{-Lt}$, aralıklarda integrasyon ve sıçramalarda üçgen eşitsizliği:

$$e(t)\le e^{Lt}E_0+\int_0^t e^{L(t-u)}R_S(u)\,du+\sum_{t_k\le t}e^{L(t-t_k)}J_k.$$

$y=\sum y_i$, $R_0=\|\dot y-G(t,y)\|$. Sabit $S$ aralığında $R_S\le R_0+\sum_{i\notin S}(\|\dot y_i\|+L\|y_i\|)$, üçgen ve Lipschitz'ten. Geçişte $J_k\le\sum_i|s_{ik}-s_{i,k-1}|\|y_i(t_k)\|$ (referans sürekli). Bu terimleri $r_{ik}$ içine koymak $\sup_{t\le T}e(t)\le e^{LT}(E_0+\int R_0+\sum r_{ik})$ verir. T03–T04 ile eşleştirildiğinde hata sertifikasına uygun minimum maliyet. Referans yol, doğrulanmış artık ve Lipschitz sabiti girdi; bu sertifika kendi başına genel referans çözme maliyetini azaltmaz.

## Birleşik operatör ve kapanış

T01–T04 + T15, belirtilen sonlu ortogonal ve toplamsal sertifikalı modelde $\mathcal D_{\Omega_0}$'ı tanımlar. T05–T14 ayrı temsil sınıflarındaki matematiksel araçlardır. Bütün sonuçlar koşullarına göre okunmalıdır. Daha önceki ispatların özgün kayıtları `docs/ONL_Teknik_Monografi_TR.pdf`, `core/early_research`, `research`, `experiments` ve `archives/source_manifest.csv` içindedir. Eski sohbetlerde belirtilen 100/100, 480 dönüşüm ve 28.800 saflık denetimi gibi sayılar bu oturumda ham kayıtla doğrulanmadı; bu yüzden burada deneysel kanıt olarak sunulmaz.
