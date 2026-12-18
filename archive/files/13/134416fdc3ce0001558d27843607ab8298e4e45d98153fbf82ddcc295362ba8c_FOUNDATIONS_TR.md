# ONL — Temel matematik ve hesaplama biçimleri

## 1. Motivasyon ve tanım

ONL, standart aritmetikte sıfıra bölünme hatasının uyandırdığı araştırma sorusundan doğdu. Sıfıra bölme tanımsızdır ve ONL'nin kare-sıfır modelinde de sıfır skalerli eleman terslenmez. Amaç standart bilimi silmek değil, ek yön, kaynak ve içsel durum bilgisiyle temsili ve hesaplamayı genişletmektir.

Tarihsel etiketli gösterim $\mathbb R^-\cup\{-0\}\cup\{\Omega_0\}\cup\{+0\}\cup\mathbb R^+$. Tek geometrik taban noktası $\Omega_0$; $-0,+0$ iki içsel yön etiketi olup bağımsız geometrik merkez veya standart reel sayılar değildir. Geometrik boyut ve içsel boyut bağımsızdır. Altın oran, zorunlu 90 derece ve sabit 17 fiziksel kübit varsayımları yoktur.

$$\mathscr S=\bigsqcup_{\tau\in\mathcal T}\{\tau\}\times K_\tau,\qquad S_{\rm passive}=\mathscr S\setminus S_{\rm active}.$$

$\mathcal T$ izinli türler kümesi (veya belirtilmiş evren) ve $K_\tau$ ilgili sayı/cebir sistemidir. İşlemler tür, domain ve hassasiyete bağlıdır. Kaynak Sayısı sonsuz erişim fikridir, ücretsiz oracle değildir.

## 2. On yedi kurucu aday aksiyom

1. Tek merkez; 2. Yön ayrımı; 3. İçsel çoğulluk; 4. Süperpozisyon; 5. Klasik projeksiyon; 6. Cebirsel kapalılık; 7. Koşullu ters; 8. Sonlu/sonsuz boyut; 9. Tamlık; 10. Dinamik yön; 11. Koşula bağlı yapı; 12. Normalize ölçü; 13. Operatör tanım bölgeleri; 14. Üniter korunum; 15. Projeksiyon ayrımı; 16. Dönüşüm uyumu; 17. Klasik tutarlılık. Aksiyom bağımsızlığı veya bütün modellerin tutarlılığına ilişkin evrensel ispat değildir. Özgün ayrıntılar monografi ve D2-R9 kaynaklarında.

## 3. Cebirsel çekirdek

$$\mathcal R(E)=K\oplus E,\quad (a,u)+(b,v)=(a+b,u+v),\quad (a,u)(b,v)=(ab,av+bu).$$
$$\pi(a,u)=a,\quad \iota(a)=(a,0),\quad \pi\iota=\mathrm{id},\quad (a,u)^{-1}=(a^{-1},-a^{-2}u)\quad(a\ne0).$$

İçsel ideal $I=0\oplus E$, $I^2=0$. Bir cisim üzerinde vektör uzayı için komütatif birimli cebir; $E\ne0$ ise cisim değil. Banach koşullarıyla tamlık ve altçarpımsal norm elde edilir. Analitik lift $f(a,u)=(f(a),f'(a)u)$ klasik sonucu korur. Yüksek mertebe: $\mathcal A_k(E)=\bigoplus_{j=0}^k\operatorname{Sym}^j(E)$, kesilmiş çarpım; nonkomütatif alternatif $\bigoplus_{j=0}^k E^{\otimes j}$. Puiseux yön/mertebe, projektif ve taşınmış aritmetik $T_a(x)=x-a$ önceki ayrı modellerdir. Taşınmış cisim izomorfik olduğundan tek başına yeni karmaşıklık sınıfı oluşturmaz.

## 4. Geometri, analiz ve dinamik

Radyal model $\beta(r,u)=ru$, $r=0$ tek noktaya çöker. $\mathcal H^{(d)}=L^2(\mathbb R^d)\oplus K_d$, $K_d=L^2(S^{d-1})$ ($d\ge2$), $K_1=\mathbb C^2$. Sonsuz boyut için $\ell^2$ ve Fock modelleri ayrı gerçekleştirimlerdir. 1B,2B,3B,4B,5B,nB, sonsuz boyut; açılar serbest ve zaman bağımlı. $P(t)=U(t)P_0U^\dagger(t)$; $Q=I-P$. Hareketli koordinatta $H'=U^\dagger HU-i\hbar U^\dagger\dot U$. Genel hareketli lineer kart $x=s+My$ için $\dot y=M^{-1}(F-\dot s-\dot M y)$ ve metrik $M^\dagger M$.

Öklid, hiperbolik ve küresel geometri adayları $ds^2=dr^2+f_K(r)^2d\lambda^2$; $f_{-1}=\sinh r,f_0=r,f_1=\sin r$. $K=-f''/f$; seçilmiş bağlantı $\mathcal A=\frac12(1-f')Z\,d\lambda$, $\mathcal F=\frac12 KfZ\,dr\wedge d\lambda$, $Z=\mathrm{diag}(-1,1)$. Bunlar standart matematiği kullanan seçilmiş modeldir, evrensel gravite denklemi değil. Birleşik evrim $\dot\Psi=F(t,\Psi;g,\nabla)$ doğrusal, doğrusal olmayan, kuplaj ve sürücü terimlerini kapsar. Uygun kararlılıkta artık ve sıçrama temelli hata üst sınırı.

## 5. Hesaplama teknikleri ve biçimleri

| Küme | Teknikler |
|---|---|
| Sayısal/cebirsel | Türlendirilmiş sayı sistemleri; rasyonel, reel, kompleks, cebirsel, kuaterniyon; kare-sıfır, jet, Puiseux; değişmeli/değişmeli olmayan; operatör/tensör/Lie/dış cebir |
| Geometri/topoloji | Dinamik merkez/yön, hareketli kart, Öklid/Öklid dışı, küresel/hiperbolik, diferansiyel ve simplektik/projektif geometri, bağlantı/holonomi, içsel lif, Hilbert/Banach/Fock, topolojik dönüşüm |
| Hesaplama | Klasik; kuantum; birleşik klasik–kuantum; doğrusal; doğrusal olmayan; birleşik; geometrik; topolojik; tensörel; operatörel; sembolik; analitik; nümerik; deterministik; olasılıksal; sürekli/ayrık; dinamik geri besleme |
| Etkin kaynak | ONL-AS, ortogonal ayrıştırma, adaptif boyut, çoklu etkileşim, kaynak birleştirme/ayırma, hipergraf, hareketli projektör, dinamik programlama, düşük rank/TT, WFA, faz ayrıştırma, stabilizatör, süperpozisyon/dolanıklık |
| Doğrulama | Anlık/küresel/zamansal optimizasyon, zorunlu bağımlılık, koşullu polinomsallık, artık, birikimli hata, sertifikalı maliyet, analitik ispat, referans hesap, karmaşıklık, fiziksel maliyet ayrımı |

Tam 44 yöntem ve durumları: `research/ONL_BIRLESIK_KAYNAK_HESAPLARI_20261207/ONL_BIRLESIK_20261207/kapsam_44.csv`. 100 alan ve 101 ONL-AS katalog kaydı monografide; 500 konu envanteri özgün Deney 1/2 kayıtlarındadır. Envanter, tüm konuların çözümü değildir.

## 6. Dinamik seçim operatörü

$\mathcal D_{\Omega_0}$, aday kaynak ailesi, dinamik, metrik, başlangıç durumu, hata toleransı, maliyet fonksiyonu ve zaman aralığı ile tanımlanan bir seçim problemidir. $P_iP_j=\delta_{ij}P_i$, $\sum_iP_i=I$ için $P_S(t)=U(t)\sum_{i\in S}P_iU(t)^\dagger$. Tam yoldan seçilen temsilde $\|y-P_Sy\|^2=\sum_{i\notin S}\|y_i\|^2$. Genel olarak zorunlu kaynakları bulmanın kendi maliyeti vardır. Ayrık zaman ve toplamsal sertifika modelinde kaynak çizelgesi dinamik programlamayla hesaplanır. Ayrıntılı ispatlar `../theorems/PROOFS_TR.md`.
