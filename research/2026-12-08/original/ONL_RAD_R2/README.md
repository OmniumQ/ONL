# ONL-RAD — D10-RAD-R2 / Kapanış, 8 Aralık 2026
Niyazi ÖCAL — bağımsız araştırma. R1 arşivi değiştirilmedi. R2: 492 hesaplama kaydı, 6 CSV. Çalıştırma: `OPENBLAS_NUM_THREADS=1 python run.py` ve `OPENBLAS_NUM_THREADS=1 python defect.py`. NumPy/SciPy; tohumlar sabit. Zamanlar yerel çekirdek ölçümü, tekrarlamada değişebilir. 25 başlığın bütün genel teoremleri veya gerçek donanım deneyleri tamamlanmış değildir.

## 1. Sonsuz boyut (120 kayıt)
ℓ² üzerindeki diyagonal ısı dinamiği u_j'=−j²u_j+j^(2−p), u_j(0)=0, p>1/2. u_j=j^(−p)(1−exp(−j²t)); kuyruk normu ≤ N^(1/2−p)/sqrt(2p−1). p≤5/2 için kaynak vektörü genel olarak ℓ² içinde değildir; çözüm bileşen/ekstrapolasyon semigrubu anlamında ve t>0 için ℓ² çözümüdür, t=0'da güçlü türev varsayılmadı. j≤200000 toplamı alt sınır, kalan integral üst sınırı; yuvarlama için biçimsel interval aritmetik kullanılmadı. Genel kuplajlı sonsuz boyutlu sistemler çözülmedi.

## 2. Nonlinear chart (108 kayıt)
Phi(a,b)=(a,ab), a=t, y=tb(t), b=cos(kt)+0.2sin(2kt). y(0)=0 ve y' erişilebilir ise b(t)=∫₀¹y'(st)ds; b(0)=y'(0). 12 düğümlü Gauss-Legendre; gürültü her ölçümde ayrı, mutlak üst sınır 0, 1e−8, 1e−5. Türev örneği doğrudan sunulur; gürültülü y'den türev çıkarma, zaman maliyeti ve gerçek ölçüm çözülmedi. İntegral gürültü hatası ≤ epsilon, quadrature error ayrı. Kaldırılabilir tekillik için geçerli, keyfi noninjective Phi için değil.

## 3. Stiff (60 kayıt)
Y'=−Lambda⊙Y+B, lambda_ij=1+kappa(i+j)/(2(n−1)), n=24 (i,j=0..23). Bağımsız sabit kaynak, tam üstel referans; kappa=10,100,1000,10000; 10..160 adım. RK4 8 kararlı, 5 kararsız, 7 güvenli büyüklük sınırını aşacağı için atlanmış (overflow_predicted etiketi muhafazakâr eşik; gerçek taşma koşulu değildir). BE 20/20, exp 20/20 kontraktif. Üstel güncelleme bu özel ayrışabilir affine sistemin tam akışıdır, genel stiff yöntem değildir. exp max relatif hata 1.413e−14. Tek taraflı dissipativity <F(Y)−F(Z),Y−Z>≤−mu||Y−Z||² (mu≥0) altında exact flow kontraktif, error recursion e_(k+1)≤exp(−mu h)e_k+eta_k+delta_k; implicit Euler Lipschitz factor 1/(1+mu h) (existence assumed). Yerel hata sertifikası ayrıca gereklidir.

## 4. Midpoint BUG (144 kayıt; 48 eşleşmiş grup)
Ceruti et al. 2024, doi:10.1007/s10543-024-01032-x, §2–3, midpoint 4r baz genişletme ve Galerkin, RK4 alt çözücü. Bazlar SVD ile rank-revealing, başlangıç rank eşiği 1e−9. RAD: midpoint normal defect residual SVD ile ek yön, h*tail≤tol seçimi; sonra Galerkin ve aynı Frobenius kesme. Bağımsız DOP853 referansı (rtol 1e−11, atol 1e−13); 2 boyut, 3 model, 4 adım, 2 tolerans. RAD 32/48 grupta %0.1'den fazla daha düşük hata, 16 benzer, 0 daha yüksek. Normal_birth örneğinde standart bazlar ortogonal yeni yönleri algılamaz; literatürdeki normal kusur tabanlı step rejection/rank genişletme zaten bunu ele alır. Makalenin §2'de bahsettiği step rejection eklenmedi; resmi kod kullanılmadı. Bu nedenle üstünlük tüm BUG ailesine genellenemez. Yoğun RK4+SVD medyan hata ve süre daha düşük. Bütün yöntemler yoğun alanı oluşturuyor.

## 5. Hiyerarşik tensör (48 kayıt)
4-mod nonorthogonal CP+dense noise; önce çocuk mod ortogonal projeksiyonları, sonra sıkıştırılmış çekirdek içinde iki grup SVD. İç içe altuzaylar için Pythagoras, toplam kare kesme hatası identity error max 5.56e−16. İlk parent-then-leaf denemesinde assert başarısız: genel iç içelik yok, 44/48 karşı örnek, max 0.036936. Hata düzeltildi; topdown discrepancy CSV'de korunuyor. Bu bir statik iki seviyeli ağaç sıkıştırması, genel dinamik TTN integratörü değil.

## 6. Düşük maliyetli normal kusur (12 kayıt)
F=LR^T (n×k faktörler), N=(I−UU^T)L [(I−VV^T)R]^T. QR iki faktör, k×k çekirdek SVD; n≥k. Çekirdek karmaşıklık O(nrk+nk²+k³), yoğun n×n SVD O(n³). QR+SVD standart matematik. Max relatif yeniden kurma farkı 3.063e−15. 3 tekrar medyanı (ısınma hariç). Dense baseline yalnız tekil değerler; fact tam tekil vektörleri de üretir. Girdi faktörleri hazır, oluşturma ve geçici bellek dışarıda. Aktif eleman sayısı 2nk+k², U,V ve diğer geçici kaynaklar hariç. 512,k=6: ~180 kat çekirdek hızlanması tek koşuda, genel algoritma hızlanması değil.

## Kapanış kararı
Deney 10 / ONL-RAD R1–R2 kapalı. R1 ve R2 hesapları korunur. Genel sonsuz boyut, keyfi nonlinear tekillikler, genel stiff sistemler, dinamik TTN ve en güçlü akademik algoritmalara karşı özgün üstünlük kanıtlanmadı. Önceki deneyler ve UST/QEC yeniden açılmadı. Yeni araştırma açıkça istenmeden sürdürülmeyecek.

Kaynaklar: https://doi.org/10.1007/s10543-024-01032-x ; https://doi.org/10.1007/s00211-026-01551-5 ; https://arxiv.org/abs/2104.05247 ; https://math.ethz.ch/sam/research/reports.html?id=1125
