# ONL – GR 200 temsilî denetim

Yalnız ONL matematiği. UST ve 0.Element yoktur. GR'nin evrensel bir "ilk 200" sıralaması bulunmadığı için 10 grup × 20 temsilî hesap seçilmiştir: 20 özel görelilik (GR'nin yerel limiti), 160 geometri/GR ve ilgili termodinamik formüller, 20 sayısal/asimptotik yöntem (bazıları sentetik). Bu kayıtlar 200 bağımsız teorem ispatı değildir. Bazı satırlar özdeşlik, bazıları sembolik türetim, bazıları yaklaşım veya iki eşdeğer formülün sayısal değerlendirmesidir. Mümkün olduğu yerde standart ve kaynak farkı korunmuş gösterim karşılaştırılmıştır. G=c=1; FLRW'de aksi belirtilmedikçe indirgenmiş Planck kütlesi 1, H0=1 ve örnek Omega_m=0.3; ölçüm verisi kullanılmamıştır. Kütle değişimi fiziksel bir parçacığın hızla kütle kaybetmesi değil, farklı değişmez kütleli ailelerin limitidir.

## Tekrarlama
Python 3, NumPy, SciPy, SymPy, mpmath. Bu dizinde `python compute.py`, `python deep.py`, `python field_equations.py`, `python map100.py`, `python audit.py` çalıştırılabilir. `math100_input.csv` önceki 100 alanın listesidir. `audit.json` sayısal ve sembolik eşleşmeleri raporlar; eşleşme bağımsız fiziksel doğrulama değildir.

## Derin denetimler
- speed.csv: doğrudan binary64 vs farkı saklayan kararlı binary64 ve 70 basamaklı referans.
- joint_limits.csv: statik Schwarzschild gözlemcisi için yerel ve Killing enerjisi, f=epsilon^q. Bu yolların tümü aynı serbest düşüş yörüngesi değildir.
- collision.csv: eşit değişmez kütle, özgül Killing enerjileri 1 ve 2, radyal test parçacıkları. Dışa hareket eden parçacığın nasıl hazırlandığı, geri tepme ve öz-kütleçekim modellenmedi. Iraksama elde edilebilir enerji iddiası değildir.
- photon.csv: Schwarzschild foton küresi yakınında dönüş yarıçapı r0=3M(1+delta). 80 basamaklı quadrature ve değişken dönüşümlü binary64. Stabil etki parametresi farkı cebirsel olarak hesaplanır; gözlemsel doğruluk değildir.
- plane_wave_order.csv: iki izsiz sabit profilin ardışık uygulanması. H=x^T K x, ds²=-2du dv+dx²+dy²+Hdu², x''=Kx. Aynı iki profil ve süre; toplam enerji eşitliği iddiası yok (sonsuz düzlemsel dalga). Farklı sıralama aynı başlangıç test jeodeziğini farklı son duruma götürür. Matrisler tam GR vakum düzlem dalgası profilleridir (parçalı sabit idealizasyon).
- field_equations.json: düz FLRW için 4B Ricci, Einstein tensörü, daraltılmış Bianchi özdeşliği ve lapse/ölçek varyasyonu; homojen indirgeme genel eylem varyasyonu veya genel GR ispatı değildir.
- math100_GR_map.csv: 100 matematik alanının doğrudan yöntem/örnek, ilişkili fakat ayrıca uygulanmamış, açık/konu dışı olarak eşleştirilmesi. Bu 100×200 ayrı deney değildir.

## Sınırlar
Yeni fizik yasası, fiziksel kaynak kuplajı, gözlemsel tahmin veya özgün teorem kanıtlanmamıştır. Genel Cauchy varlık/teklik, kozmik sansür, pozitif kütle, global tekillik, kara delik kararlılığı, genel Kerr pertürbasyonları, NR, CMB/BAO veri çıkarımı açık. Hesaplama kararlılığı mevcut nümerik analizle uyumludur; güçlü mevcut algoritmalara göre hız/maliyet üstünlüğü ölçülmemiştir.

## Kaynaklar
David Tong, General Relativity: https://davidtong.org/teaching/general-relativity/
Sean Carroll, Lecture Notes on General Relativity: https://preposterousuniverse.com/grnotes/
Aichelburg–Sexl boost: https://doi.org/10.1103/PhysRevD.64.044022
Isaacson, effective stress tensor: https://doi.org/10.1103/PhysRev.166.1272
Bozza, strong field lensing: https://arxiv.org/abs/gr-qc/0208075
Exact parallel waves in GR: https://doi.org/10.1007/s10714-023-03083-x
