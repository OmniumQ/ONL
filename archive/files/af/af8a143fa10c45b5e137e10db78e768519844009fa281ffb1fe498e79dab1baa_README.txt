ONL ileri matematik - temsilî kapanış denetimi
Çalıştırma: OPENBLAS_NUM_THREADS=1 python compute.py
Bağımlılıklar: numpy scipy sympy mpmath.
results.json ve output.txt aynı hesapların çıktısıdır.
ONL varsayımı: tür uyumlu yerel kaynak ve geçerli dönüşümler; sabit veya adaptif seçim. UST ve 0.Element yoktur. Bu testler mevcut matematik mekanizmalarını kullanır; yeni genel teorem iddiası değildir.
Higgs: yerel companion matris; Legendre ailesi ayrı eliptik örnektir, kompakt P1 üzerinde holomorfik Higgs demeti olduğu iddia edilmez. Genel genus formülü düzgün dallanmış rank-2 kanonik spektral örtü içindir.
Tube: untwisted Vec_G; S3 blokları konjugasyon sınıfları ve merkezleyici irrepleri formülünden; doğrudan blok diagonalizasyonu değil. Fourier idempotentleri sadece abel örneklerde.
Hopf: yönelim H(h)=+1; m,n pozitif tamsayılar, normalize kuvvet haritası derecesi mn. Quadrature tahmini hata ve gerçek tam değer karşılaştırması farklıdır.
Ayrık analiz: merkezli fark ve standart 5 nokta Laplasyen; s-holomorphicity yalnız yerel projeksiyon dönüşümü. Genel s-embedding s-Laplacian yakınsaklığı ispatlanmadı.
Hypergeom: mpmath 60 basamak; Mathieu üç sabit faz, 12 (q,a) çifti, toplam 36 ODE; değişken faz ayrı problem.
Bayes: logsumexp. GP: sabit RBF ell=.35, nugget 1e-6, örnek y=x²; history matching gözlem=.36, sd=.015, discrepancy sd=.01, cutoff=3; mask her dalgada yeniden hesaplanır, global RMSE; importance sampling bağımsız örnek.
EC: 80 boyutlu sonlu fark Hamiltonyeni, 81 eğitim ve 80 ayrı test noktası; eşit snapshot sayısı; adaptif residual greedy sabit örneklemeyi geçmedi. Gerçek fizik simülasyonu değildir. Tüm başlıklar için yalnız temsilî modeller tamamlandı.
