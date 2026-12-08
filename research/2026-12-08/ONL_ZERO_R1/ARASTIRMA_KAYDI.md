# ONL-ZERO-R1 — Kaynak sıfırı hesaplama denetimi
Tarih: 2026-12-08. ONL-NOT-20261208-01 uygulaması.

## Kapsam ve kaynaklar
ONL_Makale2/sources/ONL_AR_R1/onl_ar.py, ONL_DENEY10_FINAL/onl_sort.py, ONL_QUANTUM_DIVISION/check.py ve README, ONL_LAW001_MT/README, ONL_UCM_KAYNAK_EKI_20261207 kaynak eki, ONL_RAD_R1/R2 README. İlk iki özgün modül değişmeden pakete kopyalandı. check.py yeni denetim kodudur. Python 3, NumPy. Çalıştırma: python check.py.

## Tanım
0_K skaler sıfır, 0_A gerçek cebirsel sıfır; 0_Omega[chi;Psi] kaynak durumu taşıyan sıfır izdüşümlü nesnenin gösterimidir. Omega_0 kurucu referans, bunlarla özdeş değildir. Bu denetimde AR için Psi=bE, b!=0, E²=tau I. Birim olma koşulu b*tau!=0. Ters E/(b*tau). Bu koşullar mevcut cebirden gelir; yeni sembol işlem yasasını değiştirmez.

## Sonuçlar
- AR: 13 tau, 49 A, 49 B. 93.639 toplama/çıkarma/çarpma; 31.213 bölüm, 29.498 geçerli, 1.715 tekil. Kaynak sıfırı: 78 farklı payda/koşul, 72 birim; 3.528 geçerli, 294 tekil işlem. Gerçek cebirsel sıfır: 637 payda senaryosu, hiçbiri terslenebilir değil. Çarpımla tam doğrulama.
- MT: 1.573 koşul/girdi üçlüsü; kaydırılmış toplamsal sıfır -chi, çarpımsal birim 1-chi. Bölüm b+chi !=0 için. chi=1, a=6,b=0: bölüm=6; gerçek toplamsal sıfır -1 ile bölüm tanımsız.
- QD: 636 kesin rasyonel durum; E(A)=E(B)=0_K, E(AB^-1)=L(2alpha-1). Operatör ve durum birlikte saklanır; gerçek sıfır operatörü terslenmez.
- SR/RAD: 201 koordinat, izometri artığı en fazla 2.220446049250313e-16; xi=0'da F rank 1, J rank 2. Tamamlayıcı kanal kaynağı korur, F tersini üretmez.
- SIM: 9.193 blok, dönem, ağ kontrolü; indeks ve sıra ayrımı. Bu kontroller kaynak ekindeki formüllerin tekrar denetimidir.
- SORT: 4.665 sonlu örnek; kaynak sıfırı etiketli gösterim özgün altı anahtar önceliğini değiştirmeden tam anahtarlı ve özgün adaptif sıralamayla aynı sonucu verir. 2.643 örnek yalnız skaler sıralamadan farklı. Bu, etiketin tek başına yeni sıralama avantajı sağlamadığını gösterir; benchmark yeniden çalıştırılmadı. Yeni denetim özgün bağımsız ref fonksiyonunu tekrar yürütmez.
- AS: 153 yeni sonlu ortogonal koordinat örneği, 72 durumda yalnız skaler sıfıra göre kaynak silme toleransı ihlal eder. Bu genel optimizasyon deneyi değil, seçilmiş norm örneğidir.
- RAD: 120 sonsuz boyutlu ısı modeli kuyruk kontrolü. Sonlu toplam analitik üst sınırı aşmadı; interval aritmetiği yok.
- LAW-001 kaynak özdeşliği ayrı tanımlı rejim: Omega_0 oslash_id Omega_0=Omega_0. Bu tanım, ters elemanla bölüm değildir; sayısal bir test veya yeni teorem sayılmadı.

## UCM-P ve UCM-N
P: tür ayrımı, koşullu terslenebilirlik, kaynak bilgisini koruyan işlem ve sıralama, tamamlayıcı kanalla geri kazanım. N: gerçek sıfırın terslenmesi yok; tau=0 kaynak sıfırı nilpotent, terslenemez; gösterim tek başına yeni cebirsel sonuç veya performans üstünlüğü üretmez. Sonuçlar seçili modellerle sınırlıdır. Bütün tarihsel deneyler, QFT, AR-R2 fiziksel model, 72 SORT performans senaryosu, tüm 44 yöntem ve tüm eski ham veri yeniden çalıştırılmadı. Kapalı deneyler yeniden açılmadı. Makale değiştirilmedi.
