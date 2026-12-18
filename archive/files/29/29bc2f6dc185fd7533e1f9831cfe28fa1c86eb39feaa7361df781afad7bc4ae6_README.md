# Deney 8 R6 — Kaynak Element (SE) / ONL-UCM

UST sabiti yoktur. Model parametreleri boyutsuz örnek girdilerdir; ölçülmüş fiziksel sabit değildir. SE ve Z (0 etiketi) farklı ortogonal durumlar. Z etiketi tüm fiziksel niceliklerin sıfır olduğu gerçek durumun gerçekleştirilmesi değildir. Q sektöründeki 1,2,3 etiketleri hidrojen, helyum, lityum için aday sayım etiketleridir; atom, nükleer tepkime, korunumlu madde üretimi veya Higgs alan teorisi simüle edilmemiştir.

## Model
26 baz durumu: S, Z, (g,z,v), g=0,1 (C4 ve K4 aday grafikleri), z=1,2,3, v=0,1,2,3. İki boyutlu alan vekili ile 52 boyut. X, S'yi Z ve altı (g,z,0) durumuna bağlayan simetrik yıldız komşuluk matrisi. K=c L_X + geo L_g + gap z (son iki terim yalnız Q). H=K⊗I + I⊗[[1,-1],[-1,1]] + portal X²⊗diag(0,1). H pozitif yarı tanımlı, başlangıç S⊗|+>, enerji 7c+3.5 portal, X beklentisi 0, X² beklentisi 7. Fiziksel zaman değil boyutsuz koşullu saat parametresi. Grafikleri ve alan vekilini model önceden tanımlar; gerçek 4B Lorentz geometrisi türetilmez.

## Tekrarlama
Python 3, numpy, scipy. `OPENBLAS_NUM_THREADS=1 python experiment.py`, ardından `OPENBLAS_NUM_THREADS=1 python connection.py` (ikinci komut ilk modülü yeniden çalıştırır). summary.json, linear.csv, traces.csv, nonlinear.csv, history.csv, resolvent.csv çıktı dosyalarıdır.

## Kesin ve sayısal sonuçlar
- 36 tam sayı matrisinde H M = M R tam sayı eşitliği (orbit göstergeleri). 52→34 boyut, normlanmış orbit tabanında üniter eşdeğer dinamik. Simetrileri koruyan başlangıç koşuluyla geçerli.
- Spektral ağırlığa göre seçim: kuyruk normu kare = atlanan özprojektör ağırlıkları toplamı. 0.01 toleransta 957 aktif spektral kaynak, aynı aktif kümede düşük enerji sıralaması 1020. Sayısal özdeğer gruplama toleransı 1e-9, aktif ağırlık eşiği 1e-12; sayısal sonuçlar interval sertifikası değil. Tam spektral özdeşlik analitik.
- 18 doğrusal olmayan ortalama alan örneği: H_eff=H+beta <G>G; norm ve E=<H>+beta/2<G>² korunur. Temel kuantum mekaniğini değiştiren bir yasa olarak ileri sürülmez.
- G, K4 sektörü projektörü; P, tüm Q projektörü. p=<G>/<P> (P>0). Önerilen koşullu ağırlıklı grafikte çevre kenar uzunluğu 1, çapraz kenar 1/p. En kısa çapraz mesafe d=min(2,1/p), merkezlenmiş Gram özdeğerleri 0,d²/2,d²/2,1-d²/2. Negatif özdeğer Öklid uzayına izometrik gömülme engeli; fiziksel GR eğriliği ölçümü değildir. P=0 ise koşullu geometri tanımsız. Sayısal örnekler Q>1e-10 koşuluyla.
- 9 açık-zincir geçmiş durumu denetimi; dış fiziksel zaman türetimi değil, seçilmiş adım operatörünün ilişkisel saat kodlaması.
- 108 Schur tümleyeni kontrolü, kaynak bloğunun tam resolvent temsili (z=-1,-2,-4). Kaynak geri etkisi enerjiye bağlı Sigma(z)=T(zI-D)^(-1)T†.

## Sınırlar
Model temel kuantum kütleçekimi, fiziksel Higgs portali, atom üretimi, Lorentz simetrisi veya Einstein denklemlerini türetmez. Pozitif toplam Hamiltonyen ve kesin sıfır enerji kaynak durumunu dinamik olarak dondurur. Başlangıç enerji beklentisi 7..28 boyutsuzdur. Fiziksel enerji ölçeği ve ölçüm verisi yok. Tüm 44 ONL yöntemi çalıştırılmadı; kullanılanlar Hilbert uzayı, doğrusal/nonlineer dinamik, değişmeli olmayan operatör ve tensör cebiri, Boolean sektör maskeleri, graf/spektral geometri, kaynak seçimi, simetri ve hata denetimleri. Yüksek mertebe ONL deformasyon cebiri ve tam QFT/GR hesapları gerçekleştirilmedi. Sonuçlar bilinen matematiksel araçların bu aday SE mimarisine uygulanmasıdır; literatür yeniliği ispatı değildir.
