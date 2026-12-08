# ONL-UCM — Kaynak eki: NULL, denge ve indeksleme

**Tarih:** 7 Aralık 2026  
**Araştırmacı:** Niyazi ÖCAL  
**Kayıt:** ONL-UCM-ADD-20261207-01  
**Durum:** ONL ana matematiksel araştırması açık; Deney 1–9, UST ve tarihsel QEC kapalı. Bu ek bir deney açmaz. Önceki kayıtları silmez veya değiştirmez.

## 1. Araştırma kararı

Kullanıcının önerisi: Bir sayı, yalnızca sayısal değeriyle değil; kaynağı, başlangıç referansı, koşulları, sırası, miktarı ve matematiksel ilişkileriyle ele alınmalıdır. İlk yılın başlangıcında tamamlanmış yıl sayısı sıfırdır; sıra ve miktar farklı türlerdir. NULL da uygun koşullarda Kaynak Sayı'nın bir temsili olabilir. Bu fikir ONL-NULL, ONL-SIM (Source Indexing Mathematics / Kaynak Tabanlı İndeksleme Matematiği) ve genişletilmiş denge temsilinin ONL-UCM'ye dahil edilmesiyle arşivlenmiştir. Kaynak Sayı tek geometrik merkezli ONL'nin kurucu referansıdır; ücretsiz sonsuz hesaplama, aritmetik sonsuzluk veya sıfıra bölme kuralı değildir.

## 2. Ortak matematiksel ilke

$$\pi(A)=\pi(B)\not\Rightarrow A=B.$$

Burada $\pi:X\to Y$ ilgili sayısal/gözlemsel izdüşümdür. İzdüşüm enjektif değilse ayrı kaynak durumları aynı değere düşebilir. Bir hedef $F:X\to Z$, yalnızca $\pi$ üzerinden hesaplanabilir ancak ve ancak $F$ her $\pi$-lifinde sabitse. İspat: $F=f\circ\pi$ ise sabitlik doğrudan gelir. Tersine $f(y)=F(x)$, $\pi(x)=y$ olarak $\pi(X)$ üzerinde tanımlanır; lif sabitliği iyi tanımlılığı sağlar. Bu bilinen faktörleşme ilkesidir; ONL'deki kullanımı ortak denetim ölçütü olarak kaydedilir. İzdüşüm bilgi kaybettirebilir fakat her hedefte kayıp doğurmaz.

## 3. ONL-NULL ve denge

$\mathcal A_m(E)=\bigoplus_{j=0}^m\operatorname{Sym}^j_K(E)$, kesilmiş çarpım, $\pi$ derece-sıfır izdüşümü. $I=\ker\pi$. ONL-NULL sayısal izdüşümü sıfır olan ve gerektiğinde sıfır olmayan içsel bilgi taşıyan bir durumdur: $N\in I$, $N\ne0$ ise gerçek cebirsel sıfırdan ayrılır. NULL (Lorentz null, sıfır beklenti, veritabanı NULL, bilinmeyen) bağlamları aynı matematiksel nesne değildir. Kaynak Sayı koşula göre temsil üretir; $\mathcal D_\chi(\mathsf S)$, belirtilmiş bir modelde tanımlanmalıdır.

Genişletilmiş denge: $\widetilde S\in I$, $\pi(\widetilde S)=0$. $\widetilde S=(0,u)$ birinci mertebe örneğidir; $u=0$ da mümkün. Eski $S=0$ fiziksel postülatının evrensel doğruluğu ispatlanmadı. ONL-NULL yeni fiziksel korunum kanunu değildir. Önceki UST integralinde terimlerin boyut/operasyonel tanımları gerekir. İzinli koşullar boyunca özdeş sıfır olan skalerin o koşullar boyunca türevleri sıfırdır.

Örnekler: $(3,u)+(-3,v)=(0,u+v)$; $\epsilon^3=0$ iken $(2\epsilon)(3\epsilon)=6\epsilon^2$ ve çapraz kare farkı $12\epsilon^2$. $Q(\chi)=\chi^2-1$, $Q(1+\epsilon)=2\epsilon+\epsilon^2$. $S(\chi)=\int_{-1}^1(\lambda+\chi)d\lambda=2\chi$; $S(\epsilon)=2\epsilon$. Bell saf durumunda $S_{AB}=0$, $S_A=S_B=\ln2$, $I(A:B)=2\ln2$ (nat). Bunlar standart matematiksel örneklerdir.

## 4. Çok mertebeli kaynak denetimi

Öklid metriğinde $\|v\|=0\iff v=0$; $v=(0,3,4)$ için $P_x(v)=0$ iken $\|v\|=5$. Lorentz imzası $(-,+,+,+)$ altında $k=(1,1,0,0)$, $l=(1,-1,0,0)$ null olup $g(ak+bl,ak+bl)=-4ab$. Null vektörler tek başlarına kaynak ontolojisinin fiziksel kanıtı değildir. $B_{ij}=g(v_i,v_j)$ için Boole seçimi $s^TBs$; null $v_i$ için her seçimde $i$'nin etkisizliği ancak ve ancak $B_{ij}=0$ tüm $j$ için. $\mathrm{rank}(B)\le d$; her durumda sıkıştırma avantajı veya zaman kazanımı yoktur.

Pauli $X,Y$ için $|0\rangle$ durumunda $\langle X\rangle=\langle Y\rangle=0$, $\langle XY\rangle=i$, $\langle[X,Y]\rangle=2i$. Normalize serbest Gauss modunda $X=(a+a^\dagger)/\sqrt2$, $\langle X^{2n}\rangle=(2n)!/(4^nn!)$, tek momentler sıfır. Sıfır beklenti QFT'de sıfır korelasyon demek değildir; düzgün test fonksiyonlu iki nokta fonksiyonu ayrıca tutulmalıdır. Etkileşimli QFT'ye genelleme yapılmamıştır. Boole $s_1s_2s_3$ örneği üçüncü mertebe etkileşimlerin tekli/ikili sıfır etkilerden saptanamayabileceğini gösterir.

Fibonacci: $\widetilde F_0=\epsilon,\widetilde F_1=1$, $\widetilde F_{n+2}=\widetilde F_{n+1}+\widetilde F_n$. $n\ge1$ için $\widetilde F_n=F_n+\epsilon F_{n-1}$; Cassini farkı $(-1)^n(1-\epsilon-\epsilon^2)$ ($n\ge1$). Standart Fibonacci aynen geri kazanılır. ONL-UCM-P: içsel bilgiyi koruma. ONL-UCM-N: yalnız sayısal sıfıra dayanarak eleme güvenli değildir; sonlu mertebe bütün fonksiyonlar için yeterli değildir. Yöntemler bilinen cebir, geometri ve korelasyon hesaplarına dayanır; özgünlük iddiası bağımsız inceleme gerektirir.

## 5. ONL-SIM — türlendirilmiş kaynak indekslemesi

Aday durum: $\mathcal I=(\mathsf S,o,n,r,\theta,h,q,\chi)$; $o$ başlangıç, $n$ tamamlanmış adım, $r$ sıra, $\theta\in[0,1)$ kesir, $h>0$ birim adım, $q$ gerektiğinde dönem, $\chi$ tür/birim/koşul/sınır sözleşmesi. Sıfır tabanlı ilerleme ve bir tabanlı sıra için $r=n+1$, $x=o+(n+\theta)h$. Sonlu aralıkta son sınır ayrı durum olarak tanımlanabilir. Aynı zaman değerinin takvim etiketi seçilen çağ ve takvimle belirlenir. Miladi takvimde yıl 0 yoktur; astronomik yıl numaralandırması ayrı bir sözleşmedir. 2000 tamamlanmış yıl sonrası 21. yüzyıl başlar. Kaynak etiketi tek başına yanlış işlemi engellemez; tür ve sınır denetimi uygulanmalıdır.

### 5.1 Önceki örnekler ve arşiv denetimi

* 16 baytlık blok kapsaması: $N=\lceil L/16\rceil=(L+15)//16$, $L\ge0$ tamsayı. AES dolgu/kip kuralları ayrı; bu formül şifreleme standardının tamamı değildir. $L=0..4096$ için doğru aşağı yuvarlama 257, doğru aşağı yuvarlama +1 3840, doğru tavan 4097. Bunlar sentetik aritmetik kontrollerdir.
* GPS: 10 bit sayaç $r=W\bmod1024$, $q=\lfloor W/1024\rfloor$, $W=1024q+r$. 4096 haftalık aralıkta yalnız sayaç 1024 özgün haftayı korur; dönemli temsil tüm 4096'yı korur. Bir dönem 619315200 s. Kaybolan $q$ dış referans olmadan genel olarak geri getirilemez.
* Kapalı uçlu bir boyutlu ağ: $N\ge2$, $h=L/(N-1)$. $L/N$ ile son nokta $L-L/N$ olur; göreli eksiklik $1/N$. N=2..1001 için kesin rasyonel denetim.
* İdeal tek yönlü yayılım $\Delta x=c\Delta t$, $c=299792458$ m/s. 1 ns = 0.299792458 m; 1 µs = 299.792458 m. Gerçek radarın çift yönlü mesafe hesabı ve GPS geometrisi ayrı ele alınır.
* İdeal kübit dönüşü $R_x(\pi/N)^N$; bir eksik kapıda hedefe göre hata olasılığı $\sin^2(\pi/(2N))$. Donanım gürültüsü yoktur.

Arşivdeki `verify_archive.py` ve `verification.json` önceki blok, GPS, ağ ve Fibonacci hesaplarının tekrar denetimidir, yeni deney değildir. Önceki yanıtta bildirilen 9208 toplamı üç açık taramanın toplamı olan 9193 (4097+4096+1000) ile aynı değildir; 15 ek testin ayrı kapsamı/kodu belirli değildir. Bu nedenle 9208 doğrulanmış toplam olarak kullanılmaz. Önceki 12 null vektör/4096 kombinasyon için tam vektör listesi ve ham kayıt bulunmadığından 3288 sonucu ve rank 4, doğrulanmamış geçmiş rapor olarak saklanır; cebirsel özdeşlik onlardan bağımsızdır.

### 5.2 Gerçek dünya referansları (önceki araştırmada belirtilen kaynak tanımlayıcıları)

- MITRE CWE-193: https://cwe.mitre.org/data/definitions/193.html — off-by-one hata sınıfı.
- CVE-2007-5135 ve CVE-2022-3602 (OpenSSL): https://nvd.nist.gov/vuln/detail/CVE-2007-5135 ; https://nvd.nist.gov/vuln/detail/CVE-2022-3602 . İkinci olayda bir off-by-one hatasının yol açtığı dört baytlık taşma raporlanmıştır; bütün olaylar aynı nedenli değildir.
- RFC 8439: https://www.rfc-editor.org/rfc/rfc8439 — ChaCha20-Poly1305 sayaç 0/1 rol ayrımı.
- GPS hafta sayacı taşması: 1999 ve 2019; resmi GPS.gov kayıtları (önceki araştırmada atıf yapıldı).
- Mars Climate Orbiter: 1999, birim uyuşmazlığı; off-by-one değil, bağlam/tür hatası örneği.

Bu arşiv turunda dış kaynaklar tekrar taranmadı; kaynak tanımlayıcıları denetim için tutulur. Gerçek cihaz, OpenSSL kaynak kodu veya üretim sistemi üzerinde ONL doğrulaması yapılmadı. AES/RSA kırılması veya standart matematikte kökten bir hata iddiası yoktur.

## 6. ONL-UCM-P / ONL-UCM-N ve bilimsel statü

| P: korunacak bilgi | N: sınır ve karşı koşul |
|---|---|
| Sayı ile bağlam ayrımı | Sayıların eşitliği yanlış değildir |
| NULL liflerinde bilgi tutulabilir | Her sıfır içsel bilgi taşımaz |
| Yüksek mertebe etkileşimleri korunabilir | Sonlu mertebe genel yeterlilik sağlamaz |
| İndeks, sıra, miktar ve dönemin ayrılması | Kaynak referansı bilinmeden geri kazanım garanti değil |
| Kesin sınır ve birim denetimi | Tip güvenliği, modüler aritmetik ve aralık denetimi zaten bilinen teknikler |
| ONL-SIM ile ONL-AS birlikte kullanılabilir | Ek veri ve kontrol maliyetleri ölçülmelidir |

Son karar: Bu modüller ONL-UCM ana mimarisinde korunacaktır. Gerçek bilimsel üstünlük için güçlü standart tip/sınır doğrulama yöntemlerine karşı karşılaştırmalı deney, hata yakalama oranı, yanlış pozitif ve gerçek maliyet ölçümleri gerekir. Bu aşamada yeni, daha önce bilinmeyen güvenlik açığı veya genel performans üstünlüğü gösterilmedi. Deney 1–9 kapalı kalır.

## 7. Arşiv bağlantısı

Ana tarihsel kaynak: `ONL_MASTER_TUM_ARASTIRMALAR_HESAPLAMALAR_DENEYLER_SONUCLAR.md`. Bu ek ana kaynağın 7 Aralık 2026 tarihli tamamlayıcı kaydıdır. Önceki büyük özgün dosya değişmeden korunur. Bu pakete Deney 9'un erişilebilir R3 kod ve CSV'leri yalnız tarihsel referans olarak alınır, yeniden yürütülmez. Önceki dosya ve sonuçlar ile yeni arşiv denetimi birbirinden ayrılır.
