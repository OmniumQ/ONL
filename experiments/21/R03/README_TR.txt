Deney 21 R03 – kaynak bölmesi ve kaynak bağlamı dönüşümü.
18 Aralık 2026. ONL kaynak sayısı ontolojisi temelinde yeni öneri; R02
rasyonel fonksiyon altyapısı korunuyor. Kullanıcı hedefi: 0'a kaynak
bölmesinin tanımlanması. Tam cebirsel sıfır, yönlü kaynak sıfırı ve ortak
Ω₀ merkezinin ayrımı korunur. Aday, kabul edilmiş kurucu aksiyom değildir.

D(a,b;chi) tüm rasyonel ifade çiftleri için tipli bir sonuç üretir:
b != 0 ise a/b; b=0 ve chi bir kaynak kaldırımı sağlamıyorsa resmi
(formal) kaynak bölme nesnesi, sayısal değer atanmadan; b=0 ve chi
sıfıra izdüşen sıfır dışı h(eps) sağlıyorsa a/h(eps).
Bu son durum kaynak bölmesidir, çıplak klasik 0'ın çarpımsal tersi
değildir. Geri kazanım q*h=a geçerlidir; q*0=a iddia edilmez.
0/0 için payın tam sıfır veya ayrıca kaynak ifadesi olması farklıdır;
kaynak durumları bilinmediğinde rastgele sayı seçilmez.
35 bağlamlı işlem, 35 geri kazanım; 16 iki kaynak durumu oranı; 5
bağlamsız resmi bölüm nesnesi. Farklı kaynak bağlamı etiketi farklı
bağımsız uzaysal merkez demek değildir. Parametre eşlemesi:
eps_B=lambda*eps_A^r, lambda>0, pozitif tamsayı r;
r=1 tersinir ölçek; r>1 Q(eps) içinde genel ters dönüşüm yoktur.
Eşleme toplama, çarpma ve tanımlı bölme üzerinde korunur.
Bu aday deneyinde standart rasyonel fonksiyon cebiri kullanılır;
yeni genel aritmetik, klasik sıfıra bölme veya sonsuz durumun tümüyle
hesaplanabilirliği iddia edilmez. Yeni donanım veya gerçek veri testi
yapılmadı; R02 üzerinde biçimsel prototip. Diğer deneyler kapalı.
Çalıştırma: Python + SymPy, python run.py. Ayrıntı: results.json.
