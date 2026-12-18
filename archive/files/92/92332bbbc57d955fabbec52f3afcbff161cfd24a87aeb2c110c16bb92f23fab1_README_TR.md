# ONL tersine mühendislik ve genelleştirme R01

9 Aralık 2026. Yalnızca kullanıcı tarafından yeniden açılan bu sınırlı genelleştirme testi. Önceki deneyler değiştirilmedi.

Referanslar: ONL_SIM_DINAMIK_R01/README.md, ONL_KAYNAK_SIFIRI_GOSTERIM_KURALI_20261208.md, ONL_ROOT_ABCD_R03/README_TR.md, OMNL_R01/README.md, OONL_SUREKLI_R03.zip içindeki README.txt.

Çalıştırma: python run.py (yalnızca Python standart kütüphanesi). results.json yeniden üretilir. Tam sayılar ve Fraction ile kesin aritmetik. Matris örneklemesi sabit tohumlu; istatistiksel genelleme veya performans kıyaslaması değildir.

Genel koşul: pi:S->R örten gözlem haritası; F_x=pi^{-1}(x). Tersinir ve pi(T_d(s))=pi(s)+d koşullu geçiş varsa F_x ile F_{x+d} arasında bijeksiyon gerekir. Tüm d için bu, bütün liflerin eşkardinal olmasını gerektirir. Tersine, ortak lif K ve bijeksiyonlar g_x:K->F_x verilirse T_d=g_{x+d}g_x^{-1} lifler üzerinde toplamsal geçiş yasasını gerçekleştirir. g_x seçimi klasik gözlemden tekil olarak çıkmaz. 1-3-1 lif örneği varsayımsal ve üç etiketin üç ayrı geometrik merkez olduğu anlamına gelmez. Sabit 3 etiketli lif kontrolü ONL/OONL'nin gerçek durum sayısını belirlemez.

İşlemlerin gözlemsel kapanışı: pi(A)=pi(A'), pi(B)=pi(B') ise pi(A*B)=pi(A'*B') gerekir (ortak tanımlılık koşuluyla). Dual/split/kompleks ve iz-normalize matris çarpımları eski özel gerçekleştirimler için kontrol. Matris boyutları 2,3,4,8 seçilmiş örnekler; 1000 çift/boyut. İz kusuru tr(UV)/d. Bu örnekler tüm ONL ailesinin işlem yasası değildir. Cebirsel sıfırın tersini tanımlamaz. Tam ONL-UCM, geri besleme, genel ROOT ve OONL dinamikleri çalıştırılmadı. Tek başına yeni asal algoritması veya özgün akademik sonuç iddiası yoktur.
