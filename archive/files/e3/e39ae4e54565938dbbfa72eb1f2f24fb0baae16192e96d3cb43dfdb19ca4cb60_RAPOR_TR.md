# Deney 20 R04 — ONL-Kümeler Teorisi (ONL Set Theory)
15 Aralık 2026 — AÇIK

Kurucu karar: klasik küme matematiği korunur; kaynak kesişimi ve geçişi klasik kesişimle özdeş değildir. Boş görünür küme kaynak yokluğu değildir. Eski ONL işlem modülleri kullanılmadı.

## Sonlu aday
U={0,1,2,3}. Klasik gömme J(A)=(A,0,0), izdüşüm pi(A,u,v)=A. Gömülü klasik işlem J(f(A,B)). Kaynak kanalları ONL için 2, OMNL için 3, OONL için 4 bit olarak seçildi; bu yalnızca sonlu deney varsayımıdır, modellerin ontolojik geometrileri değildir. Aktif hesapta iki kaynak durumu x,y üzerinde u=x XOR rot(y,k), v=y XOR rot(u,l) uygulanır. k,l girdi büyüklüğü, koşul ve işlem indeksine göre belirlenir. Ters y=v XOR rot(u,l), x=u XOR rot(y,k). Ayrı üretim fonksiyonu c=0 iken boş, diğer koşullarda u,v bitlerinden koşullu görünür küme üretir. Klasik işlem sonucu aynen korunur. Kaynak üretimi bu adayın açık kuralıdır; sonsuz kaynaktan türetilmiş evrensel yasa değildir.

## Denetimler
Her modelde 4096 küme üçlüsü ve 12 klasik yasa (49152 kontrol). Tüm 256 küme çifti, bütün sonlu kaynak durum çiftleri, üç koşul ve dört işlem tarandı. Her aktif senaryoda bağımsız eleman üyeliği doğrulaması ve ters dönüşüm yapıldı. Ham sayılar results.json dosyasındadır. Ters dönüşüm iki güncel kaynak kanalı, eski görünür girdiler, koşul ve işlem biliniyorsa geçerlidir; yalnız gölgeden tam geri kazanım gösterilmedi.

## Sınırlar
Bu aday klasik küme ve sonlu bit cebiriyle gerçekleştirildi; özgün matematiksel üstünlük göstermez. 2/3/4 bit kanalları gerçek geometrik boyut veya açı değildir. Sonsuz kapasite, dinamik metrik, topoloji, mikroskobik kesişim, küme aksiyomlarının tümü, kuvvet kümesi ve sonsuz kardinalite bu turda doğrulanmadı. Aktif kaynak işlemlerinin bütün klasik cebir yasalarını sağladığı iddia edilmez. Önceki R01–R03 değiştirilmedi. 

Tekrar üretim: python test.py
