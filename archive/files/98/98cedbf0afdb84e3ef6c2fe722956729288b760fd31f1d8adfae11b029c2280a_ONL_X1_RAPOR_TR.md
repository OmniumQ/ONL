# ONL-X1 — Genişletilmiş matematiksel temeller

**Araştırma sahibi:** Niyazi ÖCAL — Ankara, 2026  
**Kapsam:** Yalnız bağımsız ONL. 6 Aralık 2026.  
**Başlangıç kaynakları:** ONL-MASTER `ONL_MASTER_TUM_ARASTIRMALAR_HESAPLAMALAR_DENEYLER_SONUCLAR.md`, özellikle B00020 (D2-R9 README), B00015–B00018, ve ONL Teknik Monografisi 1.0. R9'daki geometrik taban ile içsel lif ayrımı, tek merkez, square-zero genişleme, hareketli projektör, serbest açı ve seçilmiş spektral/kuplaj modelleri korunur. Yeni gerçekleştirimler, ONL ontolojisinin zorunlu sonuçları olarak değil açık model seçimleri olarak tanımlanır. 17 aday aksiyomun tamamının bağımsızlığı, literatür önceliği, fiziksel gerçeklik veya genel hesaplama üstünlüğü iddia edilmez. UST ve diğer kapalı deneyler yeniden açılmadı.

## 1. Aksiyomatik çekirdek

K=R veya C, E bir K-vektör uzayı. V=K⊕E üzerinde çift doğrusal bir çarpım varsayalım. İki aksiyom: (1,0) iki taraflı birim; (0,u)(0,v)=0. Çift doğrusallıkla dört bileşenin açılımı zorunlu olarak

$$(a,u)(b,v)=(ab,av+bu).$$

Üçlü ürün $(abc,ab w+ac v+bc u)$; iki parantezleme aynıdır. Değişme, dağılma, s(a,u)=a ve i(a)=(a,0) çarpım korunumlu eşlemeleri ve s∘i=id türetilir. E Banach ise |a|+||u|| tam ve altçarpımsaldır. a≠0 için ters $(a^{-1},-a^{-2}u)$; a=0 için ters yok. Bağımsızlık (E=K≠0 tanık uzayı): sıfır çarpımı nilpotensi sağlar, birimi sağlamaz. $(ab,av+bu+uv)$ birimli fakat square-zero olmayan çarpımdır; $(0,1)^2=(0,1)$. Bu iki aksiyom, çift doğrusal çarpım dilinde bağımsızdır. Daha geniş 17 aksiyomun tamamı için sonuç değildir.

## 2. Yüksek mertebeli kaynak cebiri

$$A_k(E)=\operatorname{Sym}(E)/\bigoplus_{j>k}\operatorname{Sym}^j(E)=\bigoplus_{j=0}^k\operatorname{Sym}^j(E).$$

Çarpım: $(ab)_r=\sum_{i+j=r}a_i\odot b_j$; yüksek derece terimleri atılır. Birimli, birleşmeli, değişmeli cebir; bölüm idealinin özelliğinden. $I=\bigoplus_{j=1}^k\operatorname{Sym}^j(E)$ için $I^{k+1}=0$. $x=a+u$, $u\in I$: a≠0 iff birimdir, $x^{-1}=a^{-1}\sum_{r=0}^k(-u/a)^r$ (sonlu geometrik seri). $f$ analitik, a çevresinde tanımlı ise $f(x)=\sum_{r=0}^k f^{(r)}(a)u^r/r!$. E=K e, k=3, $f(z)=e^z$, $x=2+e$: $e^x=e^2(1+e+e^2/2+e^3/6)$; ilk e^2 skaler üstel ile içsel e sembolü karışmasın diye $\xi$ kullanılabilir. Somut örnek $f(z)=z^3$, $x=2+\xi$: $8+12\xi+6\xi^2+\xi^3$.

Sonlu içsel boyut d için $\dim A_k=\binom{d+k}{k}$ (stars and bars; derece ≤k monomlar). Her k için kesme $\pi_{k+1,k}$ surjektif cebir morfizmi; ters limit formal tamamlanmış simetrik cebir, yakınsak Banach cebiriyle aynı değildir. Banach E için sonlu k'da tamamlanmış projektif tensör derecelerinin l1 toplamı ve değişmeli bölümünün kapalı ideali kullanılarak altçarpımsal normlu Banach modeli elde edilir. Bu, Hilbert tensörünün normuyla otomatik olarak aynı değildir. k büyürken ya da E sonsuzken genel yakınsama/terslenebilirlik için ayrı norm koşulları gerekir.

## 3. Dinamik topoloji

Geometrik taban X=R^d, tek merkez 0. Yardımcı radyal açılım $[0,\infty)\times S^{d-1}$, $\beta(r,\omega)=r\omega$; tüm r=0 sınırı tek geometrik noktaya çöker. Yardımcı sınır, ayrı fiziksel merkezler değildir. Yüksek ve değişen aktif mod sayısını ortak ayrılabilir Hilbert uzayında ortogonal projektörler $P_N$ ile temsil et. Geometrik boyut, cebirsel mertebe ve içsel rank ayrıdır. Sonlu geometrik boyutlar arasında homeomorfizm genel olarak yoktur.

Norm-C1 ortogonal projektör P(t) için $\dot PP+P\dot P=\dot P$ ve $P\dot PP=0$. $K=[\dot P,P]$ anti-Hermitik ve $[K,P]=\dot P$. $\dot U=KU$, U(0)=I, üniter çözümü ile $\frac{d}{dt}(U^*PU)=0$, dolayısıyla $P(t)=U(t)P(0)U(t)^*$. Sabit rank korunur. Sonlu rankları farklı P,Q için daha büyük görüntü uzayında diğerinin çekirdeğinde bir birim vektör vardır; norm(P−Q)≥1. Öz-eşlenik −I≤P−Q≤I olduğundan norm tam 1. Bu nedenle rank değişimi norm-sürekli akış değil, ayrı seçim/kesim olayıdır. İç içe P_N→I güçlü yakınsama, norm yakınsaması değildir. 2D dönmede $\|P_\theta-P_0\|=|\sin\theta|$, 90° özel bir durumdur, zorunlu değildir.

## 4. Diferansiyel geometri

Radyal metrik ailesi $g_t=dr^2+f_t(r)^2g_{S^{d-1}}$, r>0 ve f>0. Merkezde düzgün genişleme için uygun f(0)=0, f'(0)=1 ve düzgünlük koşulları gerekir. Merkez tek; metrik uzayın açılımı koordinat aracıdır. Zaman t burada aile parametresi, fiziksel uzay-zaman değildir.

Küreye teğet, r'den bağımsız Y,Z için bağlantı $\nabla_{\partial_r}\partial_r=0$, $\nabla_{\partial_r}Y=\nabla_Y\partial_r=(f'/f)Y$, $\nabla_YZ=\nabla^S_YZ-ff' g_S(Y,Z)\partial_r$. Riemann eğriliğiyle $K_r=-f''/f$ ve d≥3 için $K_T=(1-(f')^2)/f^2$, $\mathrm{Scal}=2(d-1)K_r+(d-1)(d-2)K_T$ (d=2'de yalnız radyal terim). f=r, 2 sin(r/2), 2 sinh(r/2) için sırasıyla K=0,+1/4,−1/4; pozitif model 0<r<2π koordinat aralığı, uçlar ayrı ele alınır. d=2,3,4,5,8 için skaler eğrilik d(d−1)K. Bütün metrikler gerçek geometrik seçenek, fiziksel ölçüm değil.

## 5. Kategori teorisi

Sonlu boyutlu K-vektör uzayları ve lineer eşlemeler kategorisinde $A_k(T)=\bigoplus_{j=0}^k\operatorname{Sym}^j(T)$; $A_k(id)=id$, $A_k(S\circ T)=A_k(S)\circ A_k(T)$, ürün ve augmentasyon korunur. Derece bir bileşen T'yi belirlediğinden faithful (sadık). Derece koruyan augmentasyonlu morfizmler kategorisinde full (dolu): cebir derece birle üretilir. Tüm augmentasyon koruyan morfizmlerde k≥2 için dolu değil: $x\mapsto x+x^2$ K[x]/(x^{k+1}) üzerinde geçerli, doğrusal derece birden türemeyen örnek.

E herhangi vektör uzayı için evrensel özellik: B değişmeli augmentasyonlu cebir, J=ker ε_B, J^{k+1}=0. Her lineer T:E→J, çarpımları T(v1)...T(vj) biçiminde uzatan tek augmentasyonlu cebir morfizmi A_k(E)→B verir. Simetrik cebirin serbestlik ve kesme idealinin J^{k+1}=0 ile yok olması sonucu. Yüksek mertebeli cebir için bu funktor augmentasyon idealine sol eşleniktir. $\pi_{k+1,k}$ doğal dönüşüm: $\pi A_{k+1}(T)=A_k(T)\pi$. R9 k=1 özel hali. Tüm dinamik/geometrik ONL modellerinin birbirine kategorik eşdeğerliği ispatlanmış değildir.

## 6. Değişmeli olmayan cebir

$$T_{\le k}(E)=\bigoplus_{j=0}^k E^{\otimes j},$$

yüksek derece atmalı kelime birleştirme. Birleşmeli, birimli; k≥2 ve bağımsız u,v için $[u,v]=u\otimes v-v\otimes u\ne0$. k=2, u,v derece bir: tam cebirsel özdeşlik

$$e^u e^v e^{-u}e^{-v}=1+[u,v],$$

çünkü derece≥3 yoktur. Seri $e^u=1+u+u^2/2$ ile doğrudan açılım. Genel k'da sonlu ters formülü 2. bölümle aynıdır, komütatör Jacobi özdeşliğini sağlar. $\dim T_{\le k}(E)=\sum_{j=0}^k d^j$. Hilbert üzerinde *-cebir gözlenebilirleri ile bu nilpotent kaynak cebirini özdeşleştirme; komütatif C*-cebirde sıfır olmayan nilpotent yok. R9 temsil/kuplaj ayrımı korunur. Fiziksel dinamik için sınırlı öz-eşlenik A,B kullanılır; biçimsel nilpotent cebir kendi başına fiziksel üniter mekanizma değildir.

## 7. Sonsuz boyutlu fonksiyonel analiz

H=ℓ², P_N ilk N koordinata ortogonal projeksiyon; Q_N=I−P_N. Norm-sürekli sınırlı self-adjoint A (burada sabit), birim başlangıç ψ ve $\delta_N=\|Q_N\psi\|^2<1$. $\psi_N=P_N\psi/\sqrt{1-\delta_N}$, $A_N=P_NAP_N$ aktif alanda, $\kappa_N=\|Q_NAP_N\|$. $u=e^{-itA}\psi$, $v=e^{-itA_N}\psi_N$ aktif alana gömülü. Duhamel: $u-v=e^{-itA}(\psi-\psi_N)-i\int_0^t e^{-i(t-s)A}Q_NAP_N v(s)\,ds$. Böylece

$$\|u-v\|\le\sqrt{2-2\sqrt{1-\delta_N}}+t\kappa_N.$$

$\delta_N\to0$, eğer $\kappa_N\to0$ ise norm hata bu sertifika ile sıfıra gider. Genel sınırlı A için bile κ_N→0 otomatik değildir (unweighted shift + adjoint), fakat sabit ψ için kuvvetli sonlu kesit yakınsaması ayrı yoldan gösterilebilir: $P_NAP_N\to A$ strongly, normlar uniform sınırlı, güç serisiyle üstel strongly yakınsar. Sınırsız operatör için tanım bölgeleri ve uygun resolvent/çekirdek koşulları gerekir. $\|I-P_N\|=1$ olduğundan sonsuz uzay normda sonlu olmaz. Örnek A=diag(1/(j+1)) + weighted shift ve adjoint; offdiag .4/(j+1), j=0,...; κ_N=.4/N. Geometrik ψ_j=√.75·.5^j için δ_N=4^{-N}. Sonlu 64 mod referansı ile N=2,4,8,16,32,48 hesaplandı; sonsuz örnek için analitik kuyruk ve κ formülleri mevcuttur.

## 8. Çok ölçekli matematik ve birleşik hata teoremi

Boyutsuz zaman, ℏ=1. Sınırlı öz-eşlenik A,B,C; $H_\epsilon(t)=A+B\cos(t/\epsilon)+C\sin(t/\epsilon)$. M1=||B||+||C||, M0=||B||+2||C||. $K_\epsilon(t)=\epsilon[B\sin(t/\epsilon)+C(1-\cos(t/\epsilon))]$; K'=Hε−A, K(0)=0, ||K||≤ε M0. Duhamel formülü $U_\epsilon(t)-e^{-itA}=-i\int_0^t e^{-i(t-s)A} K'_\epsilon(s)U_\epsilon(s) ds$. Parçalı integrasyon; sınır εM0 ve integral türevleri ≤ε M0 t(2||A||+M1). Dolayısıyla

$$\|U_\epsilon(t)-e^{-itA}\|\le\epsilon M_0[1+t(2\|A\|+M_1)].$$

Sabit genlikte hızlı salınım gözlemsel sonlu t'de O(ε) fark üretir; hız arttıkça büyüyen etki garantisi yok. Sayısal örnek A=.7σz, B=.4σx, C=.4σy; $W=e^{-it\sigma_z/(2\epsilon)}$, exact $U=W e^{-it[(.7-1/(2\epsilon))\sigma_z+.4\sigma_x]}$. Çok küçük ε'da yakın büyük frekansların farkı kararlı r+q=b²/(r−q) formülü ile hesaplandı; 1e12 boyutsuz frekans fiziksel cihaz veya zaman ölçümü değildir. Grup komütatörü $U=e^{-i\epsilon A}e^{-i\epsilon B}e^{i\epsilon A}e^{i\epsilon B}$, $K=-i[A,B]$: $U=e^{-i\epsilon^2K}+O(\epsilon^3)$, N çevrim için teleskopik hata ≤N tek çevrim hatası. Birikimli Nε² sabit ise gerçek dört-darbe süresi 4Nε ~1/ε, ücretsiz hızlanma yok.

### Birleşik nonlinear ve hareketli kaynak modeli

N(z)=g|z_j|² z_j/(1+|z_j|²) bileşen bazında, g≥0; gerçek katsayı sebebiyle norm korunumu. $L\le3g/2$ global Lipschitz: gerçek Jacobian g[f(r²)I+2 f'(r²) zz^T], $f=s/(1+s)$; $f\le1$, $2s/(1+s)^2\le1/2$. Birim kürede ||N||≤g. Sabit T>0, öz-eşlenik A,B,C sınırlı, başlangıç ψ norm 1, ε>0. ψε solves $i\dot z=H_\epsilon z+N(z)$. Ortalama z0 için H=A. Aktif N-mod (burada altuzay etiketi N ile nonlinear fonksiyon N(z) ayrıdır) φ için $i\dot\phi=P_N A P_N\phi+P_N N(\phi)$ ve normalize başlangıç. $Q_N N(P_Nz)=0$ bu koordinatlı özel örnekte; genel N için $\eta_N=\sup_{v\in P_NH,\|v\|=1}\|Q_N N(v)\|$. Uygun genel N: norm-koruyucu, Lipschitz L ve birim kürede g ile sınırlı.

$W(t)$ norm-C1 üniter, serbest $\theta(t)$ ile örneğin exp(−iθG). Laboratuvar dinamiği $H_{lab}=W H_\epsilon W^*+i\dot W W^*$ ve $N_{lab}(z)=WN(W^*z)$; $\psi_{lab}=Wz_\epsilon$. $P(t)=WP_NW^*$; farklı rank varsa aralıklarda uygulanır, sıçrama ayrıca ele alınır. Ortalama fark için lineer A üzerinden varyasyon-sabitleri, Kε ile parçalı integrasyon ve Lipschitz farkı:

$$\|z_\epsilon(T)-z_0(T)\|\le e^{LT}\epsilon M_0[1+T(2\|A\|+M_1+g)].$$

Türevi kontrol etmek için ||dot zε||≤||A||+M1+g. Kesit farkı için aynı varyasyon-sabitleri, kaçak κ_N+η_N ve Grönwall:

$$\|z_0(T)-\phi_N(T)\|\le e^{LT}[\sqrt{2-2\sqrt{1-\delta_N}}+T(\kappa_N+\eta_N)].$$

Üniter W normu korur ve üçgen eşitsizliği verir:

$$\boxed{\|\psi_{lab}(T)-W(T)\phi_N(T)\|\le e^{LT}\big[\sqrt{2-2\sqrt{1-\delta_N}}+T(\kappa_N+\eta_N)+\epsilon M_0(1+T(2\|A\|+M_1+g))\big].}$$

Serbest açı hızının yokluğu koordinat kovaryansından gelir; gerçek laboratuvar üreticisi iWdotW* normu hızla artabilir. Devre, fiziksel güç veya karmaşıklık üstünlüğü çıkarılmaz. 8 mod, 3 ε, 3 açı hızı, 3 kesit =27 birleşik çalışma, DOP853 rtol 2e-10, atol 2e-12. 9 hareketli çerçeve karşılaştırması, maksimum covariance error 1.157458356e-9. Max total_error/analytic_bound ≈0.61047. Sayısal referans yaklaşık, teorem verilen varsayımlarda analitiktir. Duruma bağlı W için toplam türev/good-posedness, sınırsız H, stokastik ve rank-jump genel teorisi bu teoremin kapsamı dışıdır.

## 9. Matematiksel bilgi teorisi

Normlu saf ψ, P_N ve normalize ψ_N. $|\langle\psi,\psi_N\rangle|^2=1-\delta_N$. İki saf durumun farkı 2D altuzayda ±√δ_N özdeğerlerine sahiptir, bu nedenle $D(\rho,\rho_N)=\tfrac12\|\rho-\rho_N\|_1=\sqrt{\delta_N}$. Her POVM ölçümünün klasik toplam varyasyon mesafesi ≤D (iz-normun ölçüm altında monotonluğu). N-mod yoğunluk durumunun von Neumann entropisi 0..log₂N; maksimum I_N/N'de. Saf durum entropisi sıfır, bazda dephase sonrası olasılık entropisi farklıdır.

Geometrik mod ağırlığı $p_j=(1-q)q^j$ j≥0, 0<q<1: δ_N=q^N, D=q^{N/2}. Ölçümsel hata ≤η için $N\ge\lceil2\log\eta/\log q\rceil$, 0<η<1. Klasik/dephase entropy $H_\infty=-\log_2(1-q)-\frac{q}{1-q}\log_2 q$. Normalize kesitte $H_N=H_\infty+\log_2(1-q^N)+\frac{Nq^N}{1-q^N}\log_2 q$ (geometrik serinin türeviyle). Bilgi kapasitesi sınırsız ücretsiz depolama iddiası değildir; genel sonsuz boyutta iz mesafesi küçük olsa bile entropi yakınsaması için ek koşullar gerekebilir. Audenaert-Fannes sonlu boyutlu bound: $|S(\rho)-S(\sigma)|\le D\log_2(d-1)+h_2(D)$ d≥2; D≤1, iki durum aynı d-boyutlu uzayda. Burada geometrik dağılım için doğrudan kapalı form kullanıldı. 24 (q,N) vaka; 512 modlu referans, exact tail formula. Küçük kuyruklarda floating rounding etkisi saklanır.

## 10. Biçimsel ispat sistemleri

ONL_Core.lean: Mathlib ile 1-mertebe rasyonel çift cebiri, birleşme, değişme, birim, square-zero, projeksiyon, koşullu ters; 2-mertebe birleşme ve kesme morfizmi için aday Lean 4 kaynak. Lean çalıştırılmadı: lean, lake, elan bulunmadı, ağ erişimi/DNS ile GitHub kurulum adresine ulaşılamadı. Derleme hatası olmayacağı iddia edilmez. Tam biçimsel doğrulama açık. Python/SymPy ile k=2,3,4 scalar jet birleşme katsayıları 12 sembolik özdeşlik denetlendi; Lean çekirdek doğrulamasının yerini tutmaz.

## 11. Denetim ve yeniden üretim

`OPENBLAS_NUM_THREADS=1 python run.py` (Python 3, NumPy, SciPy, SymPy). Seed 20261206. `checks.csv` tüm 2070 satır, her denetim alanı, hata, tolerans ve pass. Exact Q, sembolik veya numerical farklı statülerdir. Alan sayıları summary.json. Özgün hesaplama betiği, 9 ayrıntı CSV'si ve summary birlikte saklanır. Birden fazla tekrar ve farklı ölçüt tek çalışma içinde olabilir; 2070 bağımsız teorem veya bağımsız deney değildir. Yeni araştırma, önceki 500 alanın tüm hesaplarını tekrarlamaz. Yüksek mertebeli sym/tensor çarpımlar kesilmiş sonlu örnekler; sonsuz model için analitik varsayımlar kullanılır. 1e12 hızlı dinamik kapalı form hesabı, brute-force zaman adımlama değildir. Gerçek donanım veya mikroskobik fizik deneyi yapılmadı.

Kaynaklar: ONL-MASTER B00020 (R9); B00015–18; ONL Teknik Monografisi TR. Standart matematik bağlamı: Mathlib TrivSqZeroExt, https://leanprover.github.io/hex/docs/Mathlib/Algebra/TrivSqZeroExt/Basic.html ; truncated symmetric jet discussion https://mathoverflow.net/questions/126291/can-elements-of-weil-algebras-be-detected-by-maps-into-truncated-symmetric-algeb ; Audenaert https://doi.org/10.1088/1751-8113/40/28/S18 . Kato-type taşıma, Duhamel, Grönwall, warped-product curvature, free symmetric/tensor algebras bilinen araçlardır. ONL-X1'in katkısı bu koşullu matematiksel yapıların tek merkezli kaynak çerçevesinde birleştirilmesi ve birleşik hata sertifikasının açık türetimidir; literatürde ilk olma iddiası yapılmaz.
