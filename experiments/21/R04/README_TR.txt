DENEY 21 R04 – ONL Kümeler + Mantık + Operatörler + Kaynak Aritmetiği
18 Aralık 2026 | Niyazi Öcal | YZ destekli prototip
Dayanak: 17 Aralık ONL_Teknik_Arastirma_Paketi_TR.zip 03–08;
Deney 21 R03. Deney 20 yeniden açılmadı; arşiv kuralları uygulandı.
Bu çalışma sonlu aday gerçekleştirimdir; yeni kurucu aksiyom değil.
A41–A88 özgün numaralı metinlerinin tümü mevcut olmadığından eksik
metinler uydurulmadı. Kaynak sonsuzluğu ve tüm dinamik ontoloji
sonlu deneyle doğrulanamaz. Gerçek veri/CPU avantajı testi bu R'de yok.

Birleşik taşıyıcı: 4 model x 6 pay x 6 kaynak koşulu = 144 durum.
Paylar 0,7,eps,2eps,eps²,-eps. Payda kaynak kaldırımları eps,-eps,
2eps,eps²,-3eps² veya verilmemiş kaynak. Kaldırım varsa bölüm a/h,
yoksa resmi kaynak bölme nesnesi. 120 dönüşüm geri kazanılır; 24 resmi
tür sayısal değer taşımaz. Ortak Ω₀, model/bağlam etiketi ayrıdır.
Geometrik örnek vektörleri ONL(1), OMNL(0,1), OONL(1,1,1),
ONNL+(1,1,1,1); işaret kaldırımla belirlenir. Bunlar modellerin kesin
geometrisi değildir, 4 boyut ONNL+ için sonlu örnektir.

SET: kaynak üyeliği 144 durum kimliği; görünür izdüşümde yönlü sıfırlar
0 sınıfına birleşir. FORMAL ayrı sonuç türü, sayısal değer değildir.
11 sınıf (10 sayısal/sonsuzluk sınıfı + 1 formal).
32 sıfır kaynak kaydı, 24 +sonsuzluk, 20 -sonsuzluk, 16 bir, vb.
512 seçili kaynak küme/izdüşüm kontrolü. TRACE her durum için
(görünür sınıf, lif indeksi) sakladı; RECOVER kod kitabı ile 144/144.
En büyük lif 32, sınıf başına en çok 5 bit ayırıcı indeks; sınıf etiketi,
kod kitabı ve şema maliyeti hariç, toplam sıkıştırma iddiası değil.

LOGIC: olumlu/olumsuz kanıt kümeleri bağımsız. Bu prototipte olumlu
kanıt geri kazanım denetimi, olumsuz kanıt seçilen yön veya sonlu çıktı
politikasının ihlali. Bunlar seçim politikası için iki ayrı kanıt kuralı,
matematiksel doğruluk ile çelişki özdeş değildir. Kabul kuralı P\N bir
tasarım tercihi; karışık kanıtlar silinmez. 64 residüasyon ve 32 De Morgan
kontrolü. eps/0 örneğinde pozitif yön ve sonlu çıktı politikası sekiz
aday içinden {1,1/2}; negatif yön ve sonlu çıktı dört adayda {-1}.
7/0, pozitif veya negatif yön koşuluyla +∞ veya -∞; sonlu çıktı
zorunlu tutulursa bu örnekte aday yok. Belirsiz kaynak seçilmeden
keyfi sayısal değer verilmez.

OPERATÖRLER: SOURCE/DIR/ANGLE/RADIAL/REGION/SCALE/DIM: sonlu aday
durumu ve metrikleri. CONTEXT/SELECT/RESOLVE: politika filtreleri;
TRANSPORT/ADJOINT: K,J bağıntı görüntü ve evrensel ters görüntüsü;
WITNESS/SPLIT/CLASSIFY: beş tanık sınıfı; JOIN/MEET/COMPOSE:
birleşim/kesişim/bileşke; TRACE/RECOVER: lif kod kitabı;
TRANSFORM: eps_B=lambda eps_A; FEEDBACK/FIX/UNIFY: eşzamanlı
monoton ilişki kapanışı ve birleşim. 8384 bağıntı kontrolü, 720
kaynak dönüşüm/ters dönüşüm, 62208 basit geometrik sınır kontrolü.
Geometrik kontroller aynı sonlu vektörleri tekrar kullanır; bağımsız
keşif veya ispat sayısı değildir. Tüm model geometrileri açıklanmış
değildir. K aynı kaynak kaldırımı yönü, J aynı kaynak ölçek üssü.
6 durum, 64 altküme, 384 etiket: sınıf 0:88, 1:32, 2:32, 3:40, 4:192.
Sınıf 3 örneği hedef eps; K tanığı eps², J tanığı -eps; ortak tanık yok.
Geri besleme seçili bağıntılarda 1 -> 4 -> 5 durum, sonra sabit nokta;
genel sonsuz dinamik yakınsama kanıtı değil.

QFLAG: XOR etiket permütasyonu; QFILTER: normalize projektör seçimi;
QPHASE: sınıf koşullu birimsel; QKEEP: kaba taneli Lüders kanalı;
QSEQ: kanal bileşkesi/idempotans örneği; QBACK: Heisenberg eşleniği;
QCONTROL: sınıfa bağlı diyagonal birimsel Kraus işlemleri; QVERIFY:
projektör, norm, TP, pozitiflik ve Kraus biçimi. 2306 simülasyon
kontrolü; fiziksel kuantum cihazı yok. Ortalama eşit genlikli durum
fidelity 0.4513889; tüm olayları ayrı ölçüm 1/6; eşdeğer kaba taneli
klasik matematiksel kanal aynı sonucu verir. Fiziksel üstünlük değil.

Sonuç: kaynak aritmetiği, kümeler, kanıt mantığı ve 32 operatör ailesi
aynı sonlu taşıyıcı üzerinde birleştirildi; yeni örneklem ve politika
seçimleri açıklandı. 24 formal durum korunuyor. Tam klasik sıfıra
ters atanmıyor; R03 bağlamlı kaynak bölme kullanılıyor. Sonraki hedef:
kaynak seçimi politikasını veriden test etmek, dinamik üyelik, maliyet,
model dönüşümlerinde kayıp ve sonsuz kaynak temsil sınırı.
Çalıştırma: Python 3.12, numpy 2.3.5, sympy 1.14.0; python run.py.
states.csv her kaynak durumunu, results.json hesaplama kontrollerini taşır.
