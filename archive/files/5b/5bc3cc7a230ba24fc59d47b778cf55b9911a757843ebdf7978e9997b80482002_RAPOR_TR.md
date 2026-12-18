# ONL–Deney 3: doğrudan birleşik uygulama

Önceki P1 protokolündeki 64 formül, U1 kaynak seçimi ve kesin Boole karar mantığı korunmuştur. Yeni ONL aksiyomu veya sürekli dinamik yasa eklenmemiştir. UST, Deney 1 ve 2 kapsam dışıdır. Yeni çalışma, mevcut mekanizmaların tek sayım algoritmasında uygulanmasıdır.

## Kesin cebirsel çekirdek

1. Birim yayılımı: zorlanan değişkeni sabitle. Birim çelişkisi sıfır çözüm demektir. Formülden kaybolan fakat henüz belirlenmemiş her serbest değişken için iki katsayısını uygula.
2. Afin birleştirme: (a ∨ b) ∧ (¬a ∨ ¬b) iki literalın doğruluk değerlerinin XOR'unu 1 yapar. x_i ⊕ x_j = c bağıntılarını pariteli DSU ile birleştir. Her tutarlı bağlı bileşende bir temsilci değişken yeterlidir. Diğerlerinin değerleri temsilciye XOR sabitiyle bağlıdır. Atamalar arasında bire bir eşleme vardır; dolayısıyla çözüm sayısı aynıdır. Tutarsız parite çevrimi sıfır çözüm verir. Serbest temsilciler iki çarpanı üretir. Bu yalnız ikili açık parite bağıntılarının uygulanmasıdır, tüm afin sonuçların çıkarımı değildir.
3. Bağımsız bileşenler: F=∧_j F_j, değişken kümeleri ayrık olduğunda #SAT(F)=∏_j #SAT(F_j). Değişken adlarını artan sırayla 1,...,m biçiminde yeniden etiketleyen önbellek anahtarı, aynı normalize CNF için sonucu yeniden kullanır. Bu bire bir değişken dönüşümüdür; bütün izomorfizmleri veya mantıksal eşdeğerlikleri algılayan bir yöntem değildir.
4. Katmanlı kaynak otomatı: en az sekiz aktif değişkende doğal sıralamanın sınır genişliği en fazla beş ise kalan CNF'leri aynı katmanda birleştirerek tamsayı geçiş kütlesi topla; başarısız dallar elenir. 256 durum sınırı aşılırsa dallanmaya geri dönülür. Tamamlanan otomat terminal kütlesi kesin çözüm sayısıdır.
5. Diğer durumlarda iki kofaktörün sayısını topla: #F=#F_0+#F_1. SAT kararı pozitifliktir. Boole göstergesinde varoluşsal eliminasyon F_0+F_1+F_0F_1 (F2) ile eşdeğerdir; bu uygulama açık ANF polinom çarpımı değil kesin tamsayı sayımı yapar.
6. ONL aday merkez skoru değişmedi: z_b=8 Σ_c 2^(−|c|), q=(z_0−z_1)/max(1,z_0+z_1), θ=7d/n+0.65q, S=(z_0+z_1)(1+0.2q²)−|z_0−z_1||cos θ|. En sık görülen en çok altı aday içinde minimum skor. −0/+0 kofaktörlerdir. Açısal geri besleme yalnız sırayı etkiler; karar tamsayıdır. Yapısal kontrol tek en sık değişken seçer; diğer işlemler aynıdır.

## Deney

64 önceki formüle 12 yapısal karma örnek eklendi: tek çözümlü sekiz değişkenli orijinal bloktan 2,4,8,16 bağımsız kopya; aynı bloklara işaretli eş/ters değişkenler eklenmiş formüller ve açık parite çelişkili varyantları. Bu yeni örnekler genel rastgele 256 değişkenli 3-SAT değildir. Referansları küçük blok sayımı, bağımsız çarpım ve bire bir afin dönüşümle belirlenmiştir. 256 değişkenli tek çözümün tüm 784 maddesini bağımsız kontrol eden tanık witness_256.json'dadır.

Beş yöntem: baseline (birim yayılımı, etiketli önbellek, en sık değişken), structural (afin, bileşen, otomat, klasik seçim), onl (aynı çekirdek + ONL skoru), structural_cached ve onl_cached (normalize önbellek). 76×5=380 kayıt; 374 doğru tamamlanmış hesap ve altı baseline LIMIT. Düğüm sınırı 20.000, her özyineleme girişinde 0,5 saniye kontrolü; bu sert süreç düzeyi zaman aşımı değildir. İlk çalıştırma dış süre sınırında kesildi; log korunmuştur. İlk tamamlanmış üç yöntemli çalışma da arşivlenmiştir.

Son ölçüm (saniye, tek koşu; aday ve önbellek maliyeti dahil): baseline 70/76, 4184 düğüm, 3.704065 s (yarım işler dahil); structural 76/76, 946 düğüm, 0.225918 s; onl 76/76, 1290 düğüm, 0.565031 s; structural_cached 76/76, 530 düğüm, 0.210137 s; onl_cached 76/76, 770 düğüm, 0.412746 s. Son iki yöntem eşit tamamlanmış iş yükündedir. ONL önbelleği 1290→770 düğüm azaltır. Yapısal kontrol daha hızlıdır; ONL açı skorunun bağımsız avantajı gösterilmemiştir. Düğümler otomat geçişleriyle aynı birim değildir; süre karşılaştırması ve diğer sayaçlar ayrı kaydedilmiştir. Modern CDCL/#SAT çözücü karşılaştırması yapılmadı; bu ortamda PySAT/Z3 bulunmadı.

256 değişkenli tek çözümlü örnekte 128 afin birleştirme, 16 bağımsız blok, 15 normalize önbellek isabeti, 27 ONL düğümü, 5 dallanma, 0.009171 s; kesin çözüm sayısı 1. Klasik normalize önbellekli kontrol 25 düğüm, 0.007209 s. Çelişkili varyantta parite çelişkisiyle kesin sıfır. Bu sonuç genel P=NP veya P≠NP ispatı değildir; genel bağlı, yüksek genişlikli formüllerde iki kofaktörün büyümesi sınırlandırılmamıştır. ONL ve Deney 3 açık kalır. Yeni araştırma serisi açılmadı.
