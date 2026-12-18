# Deney 20 R05.3 — Dört model ortak ontoloji

297216 temel işlem; model başına 74304 (6 boyut, 3 koşul, 4 ikili işlem, 1 tekli tümleyen). Klasik bitmask referansı ve kapsama kontrolleri başarılı. Aynı örneklenen yön ve yarıçap alanı dört modelde kullanıldı. Yönsel terimi kaldıran kontrol karşılaştırması yapıldı.

Sonuçlar results.json dosyasındadır. ONL, OMNL ve OONL bütün sonlu görünür çıktı dizilerinde aynı; ONNL+ 1D'de ayrışıyor. 2–8D sonuç dizileri tüm modellerde aynı. Simetrik ortalama ve eşikleme ayrımları görünür sonuçtan silebiliyor. Bu sonuç bir model eşdeğerliği ispatı değildir.

Sınırlar: sonlu yön örnekleri (eksenler ve iki diyagonal), seçilmiş yarıçaplar ve katsayılar; tüm açılar veya sonsuz boyut gerçekleştirilmedi. Sıfır görünür projeksiyonda tek değer, -0/+0 ayrı dinamik durum olarak işlenmedi; OMNL üst işareti bağımsız durum değişkeni olarak gerçekleştirilmedi. Geri besleme yalnız koşul güncellemesi. Emisyon kuralı adaydır. Klasik sonuçlar korunurken genişletilmiş sonuçlar ayrıca raporlanır. Eski arşiv değiştirilmedi.
