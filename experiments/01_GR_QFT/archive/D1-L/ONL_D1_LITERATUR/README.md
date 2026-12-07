# Deney 1 — ONL R9 / literatür öncelikli birleşik denetim

## Kapsam
Önceki `/mnt/data/ONL_D1_YENI/README.md` ve R6 `results.txt` incelendi. Eski 500 kayıt veya eski 1558 denetim bu turda yeniden çalıştırılmadı. UST ve ONL-AS kapsam dışı. Bu çalışma yayımlanmış sequestering mekanizmasının ONL kaynak projeksiyonu ile temsili ve sayısal tutarlılık denetimidir. Yeni fizik yasası, tam kuantum kütleçekimi, tüm döngülerin bağımsız hesaplanması veya gözlemsel likelihood uyumu değildir.

## Birimler ve matematik
Doğal birimler; M_Pl indirgenmiş Planck kütlesi. Yerel sequestering ve GB uzantısı için aşağıdaki makaleler, özellikle 2017 makalesi (8)-(13), kullanıldı. P f = <f> 4-hacim ortalaması, Q=I-P. Sonlu sıfırdan farklı dört-hacim ve uygun integrallenebilirlik gerekir. Sabit V için Q(V)=0. T^mu_nu=-V delta^mu_nu+tau^mu_nu, M_Pl² G^mu_nu=tau^mu_nu - delta^mu_nu (<tau>/4+Delta). Delta enerji yoğunluğu boyutunda, geometrik Lambda farklı bir niceliktir. GB = Riemann²-4 Ricci²+R². Ortalama GB = -mu⁴ hat_sigma'/sigma' * hat_c/c; oran ek global veridir. Delta²=(3 M_Pl⁴/8)(<GB>-<Weyl²>+2<Mixed traceless T squared>/M_Pl⁴ - Var(T)/(6 M_Pl⁴)). Bu formül bir seçilmiş fiziksel modelin kısıtıdır, ONL aksiyomlarından çıkarılmamıştır. Saf maksimum simetrik vakumda GB=8 Delta²/(3 M_Pl⁴), işareti belirlemez.

FLRW deneyi: M_Pl=H_m=1, H_m²=rho_m0/(3 M_Pl²), r=rho_r0/rho_m0=0.000092/0.3153 eski R6 girdisinden, L=rho_Lambda/rho_m0 bağımsız taranan parametre. H²=a^-3+r*a^-4+L, dH/dt=-1.5 a^-3-2r a^-4. T=-3a^-3, traceless contraction=3/4*(rho+p)², Delta=3L-<T>/4. 32 finite-window histories, a_i=.001, a_f=1,10,100,1000. 4-hacim integrali dV=a³/H dln a, GB integral identity int GB dV=8[a³H³]. 60 decimal digits. Kısıtın geri elde edilmesi bir tutarlılık özdeşliğidir; L'nin belirlenmesi değildir. 15 ek erken-sınır duyarlılık örneği, test sayısına dahil değil. Sınırlar sıra bağımlı olabilir: radyasyon döneminde a³H³ ~ r^(3/2)a^-3, başlangıç sınırı tekildir. Bu, tam teorinin başarısız olduğunu kanıtlamaz; UV tamamlaması veya sınır verisi gerektiğini gösterir.

Faz geçişi: sabit geometri üzerinde V_early-V_late=J varsayımı ile QV_late=-J f_pre. Geçişin geri beslemesi ve korunumlu geçiş stresi modellenmedi; sayılar yalnızca hacim bastırması. Spektral filtre: periyodik Euclidean lattice Laplacian lambda>=0, f(lambda)=lambda/(lambda+m²). Bu bir spektral oyuncak model, kovaryant nonlinear degravitation değildir. Loop scales: M⁴, M⁶/M_Pl², M⁸/M_Pl⁴ boyutsal karşılaştırması, gerçek loop integrali değil; katsayı 1 varsayımı ve referans (2.25 meV)^4, M_Pl=2.435e18 GeV. Dinamik ağırlıklı ortalama d/dt P_t f=P_t f'+covariance bağlantısı; 20 kesin rasyonel örnek. Hareketli P fiziksel denklemde zamana bağlı kozmolojik terim olarak kullanılırsa Bianchi ile uyumlu enerji alışverişi gerekir.

## Sonuç ve sınır
195/195 seçilmiş matematiksel tolerans denetimi; 32 FLRW örneği, 12 faz geçişi hacim hesabı, 12 filtre örneği, 20 hareketli ortalama örneği. 75 kesin projeksiyon denetimi. Bir kısmı doğrudan özdeşliklerdir, bağımsız fiziksel tahmin değildir. 6 enerji ölçeği ve 15 başlangıç sınırı karşılaştırması ayrı. Kalan kozmolojik sabit, flux veya başka bağımsız fiziksel ilke olmadan belirlenmiyor. Q sabit vakumu ve sabit karanlık enerji terimini kaynak etiketi olmadan ayırt edemez. Dinamik yön, Hilbert, tensör, Lie, kategori ve kare-sıfır cebiri ONL R9'un mevcut matematiksel araçları olarak kalır; bu turda bunların her biri tüm teorilere ayrı uygulanmadı. Alternatif Horndeski, unimodular gravity, degravitation literatür düzeyinde karşılaştırıldı; tam perturbasyon, renormalizasyon veya simülasyon yapılmadı. DESI likelihood fit yapılmadı.

## Kaynaklar
- Weinberg 1989: https://doi.org/10.1103/RevModPhys.61.1
- Kaloper & Padilla 2014: https://doi.org/10.1103/PhysRevLett.112.091304
- Kaloper et al. 2016: https://arxiv.org/abs/1505.01492
- Kaloper & Padilla 2017: https://arxiv.org/abs/1606.04958
- Vacuum decay: https://doi.org/10.1103/PhysRevD.94.025022
- Donoghue 1994: https://arxiv.org/abs/gr-qc/9405057
- Degravitation: https://doi.org/10.1103/PhysRevD.76.084006
- Fab Four: https://doi.org/10.1103/PhysRevD.85.104040
- Well-tempered: https://doi.org/10.1088/1475-7516/2019/05/038
- Unimodular review: https://www.mdpi.com/2218-1997/9/3/131
- DESI DR2: https://arxiv.org/abs/2503.14738
- 2026 DES full multi-probe: https://arxiv.org/abs/2605.27221

## Yeniden üretim
Python 3, numpy, mpmath. `python run.py`. CSV ve JSON sonuçları. Önceki arşivler değiştirilmedi.
