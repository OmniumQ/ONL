# Deney 11 — ONL-FM R06: gerçek piyasa verisi
Tarih: 2026-12-08. Durum: AÇIK. Deney 10 yeniden açılmadı.

## Veri ve yöntem
FRED kaynakları: https://fred.stlouisfed.org/data/SP500 ve https://fred.stlouisfed.org/data/VIXCLS. 2025-03-03–2025-04-17 arasında 34 ortak kapanış; veriler web tablosundan aktarılmıştır. market.csv ham girdi, results.csv türetilmiş kayıt, experiment.py yeniden üretim kodu. Mart ölçek kalibrasyonu, Nisan değerlendirme. Mart içi ölçümler geriye dönük betimleyicidir. Dönem kriz bilindiği için seçildi; bağımsız ön kayıtlı test değildir.

## Kaynak cebiri
r_t=log(P_t/P_{t-1}), z_t=r_t/std_Mart(r). Geçmiş üç log seviyesinden geriye dönük ikinci derece interpolasyon: b=(3z_t-z_{t-1})/2, c=(z_t-z_{t-1})/2. Her seri kendi anlık seviyesine merkezlenir. N=(0,B,C), B=b_SP-b_VIX, C=c_SP-c_VIX. E³=0. rho=hypot(B,C), theta=atan2(C,B). NQ=(0,B,C+B*b_VIX) için Q=1+b_VIX E+c_VIX E²; bu kuplaj örnek bir boyutsuz kaynak seçimi olup ekonomik nedensellik modeli değildir. N'nin iki geçmiş standartlaştırılmış farkı B-C ve B-3C ile geri kazanılır; iki ayrı orijinal seri yalnız N'den geri kazanılamaz.

## Sonuçlar
32 geçerli jet (19 Mart, 13 Nisan). Mart ortalama rho 3.1842347879; Nisan 7.0578561163; oran 2.2164999086. 3 Nisan rho 12.716928, 4 Nisan 10.599103, 9 Nisan 20.988565. 9 Nisan pozitif getiri günü en yüksek rho: yön değil hareket büyüklüğü. Maksimum fark geri kazanım artığı 1.7763568394e-15. 10 gözlemli geçmiş kovaryansın özdeğerlerine göre, atılan iz payı <=%10 ise rank1; 24 geçerli pencerenin tümünde rank1, atılan iz payı %0.3103–%4.9648, ortalama %2.1048. Bu kriter tüm portföyler için göreli risk hatasını sınırlamaz. Klasik PCA aynı sonucu verir.

## İleriye dönük kıyas
Nisan'da sonraki işlem günü mutlak S&P 500 basit getirisiyle Spearman korelasyonu, 12 çift: rho 0.090909; coupled_rho 0.006993; aynı gün mutlak S&P getirisi 0.027972; mutlak VIX log değişimi 0.020979; VIX seviyesi -0.013986. Güçlü tahmin kanıtı yok; küçük seçilmiş örneklem. İşlem maliyeti veya yatırım getirisi testi yok.

## P/N
P: gerçek veri üzerinde kaynak geometrisi, geçmiş farkların geri kazanımı ve düşük ranklı temsil çalışıyor. N: özgün üstünlük, erken uyarı ve ekonomik kuplajın geçerliliği gösterilmedi. QD, MT, SR'nin bağımsız tamamlayıcı kanal modeli ve R03 beta/likidite denklemi piyasa verisiyle kalibre edilmedi; sadece gözlemlerden bu parametreler belirlenemez. R01–R05 sonuçları yeniden hesaplanmış sayılmaz. R06 Python/NumPy/pandas/SciPy/Matplotlib ile çalıştırıldı; gerçek kuantum donanımı kullanılmadı.
