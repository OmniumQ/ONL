# Deneyler — arşiv ve güncel sonuçlar

Tarihsel çalışmaların bütün erişilebilen sürümleri [arşiv indeksi](../../archive/manifest.csv) içinde yer alır. Eski model adları ve prototipler tarihsel kayıttır; güncel aile ONL, OMNL, OONL, ONNL+'dır. Deney 1–20, önceki hesaplama, fizik, sıralama, geometri, sayı temsili, kaynak kümeleri, mantık ve operatör çalışmalarının orijinal kod ve verileriyle arşivlenmiştir. Başlık ve kapsam için kaynak ZIP adlarını ve üye kayıtlarını kullanın. UST ile kesişen tarihsel dosyalar da kaynak kayıt olarak yer alabilir; ayrı UST araştırması yeniden açılmadı.

## Deney 21 — 18 Aralık 2026
| Revizyon | Araştırma | Arşivlenmiş sonuç |
|---|---|---|
| R01 | Gerçek USGS kayıtları, kaynak merkezli zaman, mesafe, ölçek, sayma, kodlama | 8 kayıt; mutlak FP32 zaman maksimum hatası 37 s, kaynak ve klasik merkezli FP32 0 s; 24 koordinat/derinlik değeri tam geri kazanım; zaman temsili 64→40 B; AES-GCM 92→68 B |
| R02 | İşlem öncesinde rasyonel kaynak ifadesini koruma | 30 seçili işlem, 28 sembolik sonuç; 23 IEEE NaN içinden 22 kaynak bağlamı verilmiş işlem hesaplandı, 18 sonlu (sıfır dahil), 4 sonsuz; 242 monom denetimi |
| R03 | Tipli kaynak bölmesi ve dönüşüm | 35/35 kaynak geri kazanım, 16 kaynak oranı, 5 bağlamsız formal nesne; ε_B=λ ε_A^r |
| R04 | Kaynak aritmetiği, kümeler, mantık, 32 operatör | 144 durum; 120 bağlamlı, 24 formal, 11 görünür sınıf; 144/144 iz+kod kitabıyla geri kazanım; 74.226 seçili denetim (512+96+720+8384+62208+2306) |

R01'in yerel koordinat ve delta kodlaması eşdeğer klasik hesapla aynı sonucu verir. Mesafe iyileşmesi yayınlanan koordinatların sayısal yuvarlamasıdır, fiziksel konum doğruluğunun değişimi değil. AES-GCM aynı şifre algoritmasıyla çalışır; küçülen girdi boyutudur. R02 sembolik hesapların sınır vakalarında kaynak bilgisi korunmasını gösterir. R03 formal sonuç ile sayısal sonucu ayrı taşır. R04 yerel sonlu aday üzerinde birleşik operatör ve geri kazanım deneyidir; denetim sayısı bağımsız teorem sayısı değildir. R04 kuantum testleri simülasyon olup fiziksel cihaz ölçümü yoktur. GPU, enerji ve maliyet için ölçüm tasarımı sonraki çalışma alanıdır.

[Kaynak kodu ve veri](../../experiments/21/). Her R dizinindeki README_TR.txt, run.py, results.json ve mevcut CSV dosyaları orijinal kaydı verir. Python bağımlılıkları orijinal README'de yer alır. Deney 21 kapalıdır. Bu derlemede yeni deney yapılmamıştır.

## Finansal matematik
Gerçek aylık piyasa verileri 2019–2023 ve önceki karşılaştırmalı problem raporları [experiments](../../experiments/) dizinindedir. Orijinal veri, sonuç ve görsel kayıtları korunmuştur. Gerçek veri referansı raporlarda gösterilir. Portföy ve risk hesapları karşılaştırmalı testler olarak araştırılmaya devam edebilir; yatırım tavsiyesi değildir.

## Son aşama
[13 işlem tablosu](operation_tables.md): temel çalışma, tüm yeni işlemlerin bağlamını ve katmanlar arasındaki farkları açıkça göstermek için bir prototip sunar. Akademik katkı için doğrulanabilir problem seçimi önceliklidir.
