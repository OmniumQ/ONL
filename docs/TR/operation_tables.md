# Aritmetik ve 13 işlem tablosu

[Özgün tam işlem tabloları](../../experiments/operation_tables/ONL_13_Matematiksel_Tablo_TR.md) · [CSV ve kod](../../experiments/operation_tables/)

Temel aritmetik için kaynak taşıyıcısı S(n)=n+h; örnek bağlamlar klasik h=0, ONL h=ε, OMNL h=2ε, OONL h=−ε, ONNL+ h=ε².
| Örnek işlem | Klasik | ONL | OMNL | OONL | ONNL+ |
|---|---|---|---|---|---|
| S(1)+S(2) | 3 | 3+2ε | 3+4ε | 3−2ε | 3+2ε² |
| S(2)−S(1) | 1 | 1 | 1 | 1 | 1 |
| S(2)·S(3) | 6 | 6+5ε+ε² | 6+10ε+4ε² | 6−5ε+ε² | 6+5ε²+ε⁴ |
| S(1)/S(0) | tanımsız | 1+1/ε | 1+1/(2ε) | 1−1/ε | 1+1/ε² |

Bunlar arşivdeki rasyonel adayın açıklayıcı gösterimleridir; h değerleri katmanların kesin tanımı değildir. Toplama, çıkarma, çarpma ve bölme için genel aday formüller (a+h)+(b+h), (a+h)−(b+h), (a+h)(b+h), (a+h)/(b+h) olarak okunabilir; sonuçların kaynak etiketi ve bağlamı ayrıca saklanır.

| Başlık | Arşiv CSV |
|---|---|
| Üs alma | 01_us.csv |
| Kök alma | 02_kok.csv |
| Logaritma | 03_log.csv |
| Modüler aritmetik | 04_mod.csv |
| Eşitlik/eşdeğerlik | 05_esitlik.csv |
| Karşılaştırma/sıralama | 06_siralama.csv |
| Sonsuzluk | 07_sonsuz.csv |
| NULL/NaN | 08_null_nan.csv |
| Mantık | 09_mantik.csv, 09b_mantik_tam_dogruluk.csv |
| Kümeler | 10_kumeler.csv |
| Türev/integral | 11_turev_integral.csv |
| Geometrik dönüşüm | 12_geometri.csv |
| Kaynak dönüşümleri | 13_donusum.csv |

Tam tablolar 87 örnek satır, 435 karşılaştırmalı hücre ve 159 ek denetim içerir. Eşdeğer klasik sembolik hesap aynı sonuçları verir; gelişim odağı kaynak bağlamının işlemler arasında korunması, bağımsız cebir yasaları ve yeni problemler üzerindeki karşılaştırmadır.
