DENEY 21 R02 — ONL kaynak aritmetiği aday prototipi
18 Aralık 2026 | Niyazi Öcal, YZ destekli hesaplama
Yalnız Deney 21 kapsamı; diğer deneyler ve UST kapalı.

BAĞLAM: R01 gerçek USGS verisini sayısal temsille sınamıştı. R02 kasıtlı
olarak oluşturulmuş cebirsel örnekleri ve sayısal sınır durumlarını inceler;
rastgele örneklem, fiziksel ölçüm veya genel performans testi değildir.
Arşivdeki SOURCE, DIR, SCALE, CONTEXT, TRACE/RECOVER ilkelerinden hareketle
sonlu, sembolik bir aday geliştirildi. Bu yeni kurucu aksiyom değil.
Kurgu: S=(kaynak kimliği, f(eps)), eps pozitif biçimsel parametre.
f, Q(eps) rasyonel fonksiyonudur. eps -> 0+ izdüşümü işaretli sıfır,
sonlu değer veya +/- sonsuzluk verir. Hesaplar projeksiyondan ÖNCE yapılır.
Aynı kaynak bağlamındaki işlemler standart rasyonel fonksiyon işlemleri.
Farklı kaynak kimliklerinde açık bağlam eşleme gerekir; kod bunu reddeder.
Tam cebirsel sıfır ile eps gibi yönlü sıfır kaynakları farklıdır.
Tam sıfır payda için tipli EXACT_ZERO_DENOMINATOR durumu döndürülür; bu
prototipte sıfırın çarpımsal tersi yoktur. 7/eps gösterimi sonsuz kaynak
verir ancak gerçek 7/0 işleminin tanımlandığı anlamına gelmez.
NaN'ın kayıp kaynak bilgisini geriye dönük kurtarmıyoruz: tam kaynak
ifadelerini daha önce saklıyoruz. IEEE karşılaştırması aynı ifadelerin
önce skaler izdüşümü, ardından NumPy FP64 işlemleridir; standart
rasyonel fonksiyon cebiri veya kararlı sayısal yöntem de karşılaştırmadır.

SONUÇ:
30 seçilmiş işlem: 28 sembolik sonuç, 2 tam sıfır payda.
23 IEEE NaN; 22 bağlamı önceden verilmiş kaynak işleminde hesaplandı.
22 sonucun 18'i sonlu izdüşüm (sıfırlar dahil), 4'ü sonsuz izdüşüm.
Son NaN (0/0 tam sıfır) ve 7/0 tam sıfır payda bu adayda açık.
242 monom testi: a eps^p * b eps^q = ab eps^(p+q), bölme:
(a/b) eps^(p-q), b != 0. p,q=-5..5; her operatörde 55 sonsuz,
11 sonlu sıfır dışı, 55 yönlü sıfır durumları. Bu oranlar seçilmiş
simetrik test ızgarasından kaynaklanır; bağımsız deneysel olasılık değil.
6 sonsuzluk artığı: (1/eps+n)-1/eps=n, n=-7,-2,0,2,7,100.
Kaynak kimliği uyuşmazsa ALIGNMENT_REQUIRED. Aynı kaynak varsayımı
olmadan sonsuzlukları birbirinden çıkararak bilgi kurtarılamaz.
Geometrik aday: x=eps*u, y=eps*v altında
(x^2-y^2)/(x^2+y^2)=(u^2-v^2)/(u^2+v^2)=cos(2theta);
u,v birlikte sıfır değil. Çıktı [-1,1] aralığında. 6 yön sınandı.
OMNL, OONL, ONNL+ için 2/3/4 boyutlu basit vektör örnekleri;
ilk iki bileşenin karesel payı / tüm bileşenlerin karesel payı.
4 boyut ONNL+ için yalnız örnek, kesin boyut tanımı değildir. 
SINIR STRESİ: 12 ölçek, eps=10^-k; x=3eps,y=4eps. Tam sonuç -7/25.
Ham FP64 k=162 için -0.2, k>=170 seçili ölçeklerde NaN.
Klasik ön normalleştirme k=170,200,300,320 için -0.28,
309 için -0.2799999999999992; k=324 için girdi bilgisi yuvarlamada
kaybolduğu için 0. Kaynak sembolik hesapta tüm ölçeklerde -7/25.
Bu, bilgiyi korunmuş tutmanın yararıdır; eşdeğer klasik sembolik
rasyonel yöntem tam aynı sonucu verir. Yeni genel cebir veya özgün
üstünlük iddiası değildir. Sonlu sayısal yaklaştırmada girdi kaynağı
önceden bilinmeden bu sonuçlar genel olarak geri kazanılamaz.
Geliştirme hedefi: kaynak seçimi, bağlam eşlemeleri ve sonlu maliyetli
kodlama; gerçek veride kayıp-hata-bellek maliyetlerini birlikte ölçmek.

Dosyalar: cases.csv, stress.csv, results.json, run.py.
Python 3.12, sympy 1.14.0, numpy 2.3.5; python run.py.
