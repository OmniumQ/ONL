# ONL-UCM — ONL-AR uygulamalari, R1
Kapali ONL-AR R1/R2 ve Deney 1–10 dosyalari degistirilmedi. onl_ar.py R1'den aynen kopyalandi. Bu yeni uygulama, birlesmeli degismeli R_tau cebiri ve ayri fiziksel operator temsillerini kullanir. Tek kaynak merkezi ontolojik bir etiket olarak korunur; fiziksel varligi bu modellerden cikmaz.

## Yeniden calistirma
Python 3, NumPy 2.3.5, SciPy 1.17.0, SymPy 1.14.0. `python check.py` ve `python nonlinear.py`. JSON ilk komutla uretilir; nonlinear.csv ikinci komutla uretilir (525 kayit). Testler kesin tamsayi/kesir aritmetigi veya cift hassasiyetli sayisal karsilastirmalardir; aralik sertifikasi degildir.

## Sonuclar
- polynomial.csv: 840 polinom, derece 1–24, yedi tau, Horner ile cift/tek katsayi ayristirmasinin kesin eslesmesi. Bolum halkasinda polinom kalani, genel kok bulma degil.
- primes.csv: 9592 asal (2 dahil) 100000'e kadar, 8 tau. 2 icin ve tau=0 mod p icin tekrarlı kok; digerlerinde Euler kriteri. 1344 dogrudan kok taramasi p<=997. 1224 ikiz asal cifti, siniflandirma. Yeni asal bulma veya ikiz asal hipotezi kaniti degil.
- gaussian.csv: 610 farkli asal norm (a>=b>0, norm<=10000). Klasik Gauss tam sayilarinda bilinen asallar. 'Gizli asal' standart terim degildir; burada kaynak normu asal olan elemanlar olarak yorumlandi.
- composite.csv: CRT ile onceden bilinen carpanlardan elde edilen nontrivial 1 koklerinden gcd ile carpanlari geri alma. Bagimsiz carpan bulma algoritmasi degil.
- trigonometry.csv: 147 C_tau, S_tau ve matris ustel karsilastirmasi; C^2-tau*S^2=1.
- differential.csv: y''=t*y, y(0)=1,y'(0)=0. Orta nokta ussel yontemi, 6 adim boyutu. Airy fonksiyonu referansi, ikinci mertebe gozlenen yakin­sama. Degisen tau icin naif komutatif birlestirme gecersiz.
- nonlinear.csv: y'=y^2, sabit tau, y(t)=y0/(1-t*y0). 525 kesin ters carpim ve turev kontrolu. Payda tekilse formül uygulanamaz.
- qft.csv: periyodik serbest reel skaler alan orgusu (a=1, hbar=c=1), N=8,16,32,64, m=.2,.5,1,2, r=1,2,4. Cov=1/2 V^-1/2, FFT ve simetrik ozayrisim karsilastirmasi. N_j=sign(phi_j) (sifirda +1 tanimi), N_j^2=I. Eszamanli komutan alanlarin Gauss korelasyonu ile bolum beklentisi 2/pi*asin(C_ij/sqrt(C_ii C_jj)); bagimsiz sayisal integral kontrolu. Bu bounded sign gozlemlenebiliri, phi'nin kendisinin tersi degil. Tam etkilesimli veya surekli QFT ve deneysel veri degil.
- quantum.csv: ONL-AR R2 E=X-i*v*Z, v=kappa/(2*omega_ref), u=1. 11 terslenebilir, 1 tekil fiziksel kosul. E^-1 normalize edilip SVD ile 4x4 uniter genisletme; 44 girdi. En kotu basari cond^-2, en iyi 1; tekil noktada filtre tanimsiz (CSV'de 0 isaretleyici). Devre simülasyonu, kapı sentezi veya gerçek QPU değil. SVD'nin klasik maliyeti dahil quantum avantaj iddiasi yoktur.

## Kaynaklar
- https://wstein.org/books/ant/ant/Ch9.html
- https://qft.org/foundations/scalar-path-integral/
- https://doi.org/10.1103/PRXQuantum.2.040203

Bilinen matematiksel mekanizmalarin birlesik ONL temsili. Yeni evrensel yasa, asal algoritmasi, GR+QFT veya kuantum hizlanmasi kaniti degildir. 44 hesaplama biciminin tamami uygulanmadi. Tum secilen tau degerleri, orneklem araliklari ve fiziksel parametreler model tercihleridir.
