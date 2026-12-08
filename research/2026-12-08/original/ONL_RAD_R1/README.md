# ONL-RAD / D10-RAD-R1 — 8 Aralık 2026

Araştırma: Niyazi ÖCAL / ONL. Bu paket yeni bir sayısal tarama ve analitik model önerisidir; bağımsız hakem doğrulaması veya gerçek kuantum donanımı testi değildir.

## Yeniden üretim
Python 3, NumPy 2.3.5, SciPy 1.17.0; `OPENBLAS_NUM_THREADS=1 python run.py` ve `OPENBLAS_NUM_THREADS=1 python extra.py`. Rastgele tohumlar sabit. CSV dosyaları doğrudan kod çıktısı. Zamanlar tek yürütmeye aittir; donanım ve çalışma yüküne göre değişir.

## Model ve denetimler
- inverse.csv: 12 rastgele ortogonal baz × 9 tekil değer × 3 gürültü × 6 yöntem. Kaynak tahmini gerçek normalize hızın 0.02 standart sapmalı Gauss gürültüsüyle bozulmasıdır; bu yapay yan bilgi gerçek uygulamada verilmiş kabul edilemez. SR_prior = T^T b + (I-T^T T)p (||T||<=1), ridge/TSVD prior karşılaştırmaları aynı tahmini kullanır. Tekil T için J=[T; sqrt(I-T^T T)] izometrisi, T'nin kendisinin terslenebilir olduğu anlamına gelmez. SR_prior bilinen bir Landweber adımıyla eşdeğerdir.
- dynamics.csv: 2 boyut × 3 ODE türü × 3 adım sayısı × 5 yöntem. Analitik üretilmiş rank geçişli çözüm, tam RK4, sabit rank 3, yoğun RK4+SVD, temel artırılmış BUG tarzı integratör ve midpoint normal defekt zenginleştirmeli aday RAD. Referans yörünge analitik olarak bilinir ve üretilmiş vektör alanının içinde kullanılır; bu nedenle genel gerçek problem performansı değildir. BUG_basic yayınların resmi kodu değil, RK4 ile yazılan temel artırılmış baz uygulamasıdır. RAD_defect iki ek tam vektör alanı çağrısı ve normal bileşen SVD'si kullanır. Tüm yöntemler yoğun matris oluşturabilir; bu deneyden gerçek bellek/hız üstünlüğü çıkarılamaz. Sert örnekte explicit RK4, tam stiff kararlılık kanıtı değil. rank_trace.csv aynı deneylerden 400 adım kaydı, bağımsız deney sayısı değil.
- factor_scaling.csv: 4 boyut × 3 yöntem. Ayrık tam ortogonal rotasyon ve rank-9 kaynak güncellemesi. Yoğun ve QR/SVD faktör yöntemleri aynı kesme işlemini yapar, final fark <1e-9 assert. Zamanlar çekirdek hesaplama, kaynak oluşturma ve referans doğrulama dahil değil. Aktif depolama yalnız kalıcı Y veya U,s,V, geçici faktörler, kaynaklar ve SVD çalışma belleği hariç. Standart faktör QR/SVD yönteminin faydası, ONL özgünlük kanıtı değil.
- tensor.csv: 3 boyut × 41 zaman, ortogonal CP örneği. Kesme hata normu = atılan katsayıların l2 normu. Genel TTN veya CP optimizasyonu çözülmedi.
- quantum.csv: 3 Hilbert boyutu × 2 zaman adımı × 3 yöntem. Lindblad tam kanal (yoğun Liouvillian üstel) + PSD spektral kesme ve normalizasyon. İz mesafesi sınırı: CPTP kontraktivitesi ve kesme/normalizasyon iz mesafesi δ ile D_final <= Σδ. Sayısal yuvarlama hariç; bu testte maksimum adaptif rank tam boyuta erişti. Liouvillian yoğun; gerçek düşük rank hızlanması test edilmedi.
- schrodinger_sr.csv: 101 zaman × 7 kaynak koordinatı; H=X⊗X, başlangıç |00>, tam Schrödinger çözümü, Schmidt rank geçişi. F_xi=-i[[0,1],[xi,0]], D=diag(sqrt(1-xi²),0), J izometri. xi=0'da özgün QD terslemesi tanımsız; genişletilmiş geri kazanım iki kanal ile geçerli. QD olasılığı xi², kritik noktada tanımsız.

## Genel hata sınırı (analitik, varsayımlı)
F(t,Y) L-Lipschitz ise tam akış Φ_h için ||Φ_h(Y)-Φ_h(Z)|| <= exp(Lh)||Y-Z||. Adım tahmini Ψ_h, yerel hata η_k, kesme farkı δ_k ile e_{k+1} <= exp(Lh)e_k+η_k+δ_k. Hata taşınması, rankı artırma/kesme kararı için yeterli koşul sağlar; yerel η genel durumda hesaplanabilir bir garanti olarak verilmiş değildir. Tamamlayıcı kaynak saklanırsa kayıp önlenir, ancak ek bellek ve dinamik maliyeti vardır. Bilinen Grönwall/akış ve kontraktivite sonuçları kullanılmıştır.

## Kaynaklar
Feischl et al., Regularized dynamical parametric approximation: https://doi.org/10.1007/s00211-026-01551-5
Ceruti et al., A rank-adaptive robust integrator for dynamical low-rank approximation: https://arxiv.org/abs/2104.05247
Ceruti et al., A robust second-order low-rank BUG integrator based on the midpoint rule: https://arxiv.org/abs/2402.08607
Full- and Low-Rank Exponential Euler Integrators for the Lindblad Equation: https://doi.org/10.1137/24M1690795

## Statü
R1 ilk kapsamlı test paketi; 25 başlığın tüm genel teoremleri tamamlanmadı. Sonsuz boyut, genel nonlineer parametrizasyonlar, stiff implicit yöntemler, gerçek TTN ve genel fiziksel sistemlerde adaptif performans açık. ONL'nin tüm ontolojisi bağımsız fiziksel hipotez olarak sınanmadı. Diğer kapalı deneyler yeniden başlatılmadı.
