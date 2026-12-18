DENEY 21 — R01 | 18 Aralık 2026
ONL kaynak merkezli sayma, zaman, mesafe, ölçüm, ölçek, kodlama ve şifreleme
Araştırmacı: Niyazi Öcal. Hesaplama ve protokol: yapay zekâ destekli çalışma.
Kapsam yalnızca Deney 21; diğer kapalı deneyler ve UST açılmamıştır.

ARŞİV DAYANAĞI: ONL_Teknik_Arastirma_Paketi_TR.zip (17 Aralık 2026),
01_ONL_ONTOLOGY, 02_SOURCE_NUMBER, 05_ONL_OPERATORS, 09_ONL_COMPUTATION.
Özgün genel ONL cebiri henüz biçimsel olarak tamamlanmadığı için burada
SOURCE, DIR, SCALE, TRACE/RECOVER kavramlarının sonlu, klasik cebirle
gerçekleştirilen bir aday temsilini sınadık. Sonsuz içsel kaynak ontolojisi
bu deneyle kanıtlanamaz. Deneyin yeni tercihleri kurucu aksiyom değildir.

VERİ: USGS kataloğundan web üzerinden tek tek gözden geçirilmiş 8 kayıt;
7 kayıt 2–3 Nisan, 1 kayıt 26 Nisan 2024. Tam katalog veya rastgele örneklem
değildir. usgs.csv içinde her kaydın kaynağı vardır. Yayınlanan tam saniye
değerleri ayrı, mevcut 4 milisaniyeli değer ayrı sınanmıştır. Boş alanlar
eksik veri demektir; sıfır değildir.

MODEL: Kaynak merkezi Ω₀ = seçilen us7000m9gc kayıt referansı. Temsil:
S=(a, u, k), a=referans, u=x−a, k=ölçek. Birim k ise π(S)=a+k*u,
u=(x−a)/k. Bu deneyde k=1 s / 1 ms / 0.001 derece / 0.1 km.
Yön, u'nun işaretidir; u=0 tek kaynak merkezidir. ±0 için ayrı kaynak
durumları veya sonsuzluk/0'a bölme bu veride ölçülmemiştir. Klasik eşdeğer
yerel koordinat yöntemi sayısal olarak aynıdır; bağımsız kontrol
olarak kullanılır. Günlük uyarlama: a=floor(t/86400000)*86400000,
u=t−a (ms, UTC gün başlangıcı). Geri kazanım tamdır; UTC sıçrama
saniyesi bulunmayan bu tarihlerde POSIX zaman hesabı geçerlidir.

SONUÇLAR (results.json ve run.py ile tekrar üretilebilir):
Zaman, 8 kayıt: mutlak FP32 farklarının MAE 15 s, maksimum 37 s;
kaynak FP32, klasik merkezli FP32 ve mutlak FP64: 0 s.
Mutlak FP32 temsil aralığı 128 s, en büyük yerel değerde 0.125 s.
Milisaniye, 4 kayıt: mutlak FP32 MAE 16577.25 ms, maksimum 48795 ms;
sabit merkez FP32 MAE 7 ms, maksimum 27 ms; kaynak günlük int32,
klasik eşdeğer günlük int32, sabit int64 ve mutlak FP64: 0 ms.

Mesafe: 6371000 m yarıçaplı küre üzerinde haversine, 8 kayıt (merkez dahil).
Coğrafi hesaplar float64; yalnızca girdi koordinatlarının FP32 kuantizasyonu
değişir. Referans yayınlanmış FP64 koordinatlarıdır; gerçek fiziksel
konum değildir. Mutlak FP32 girdi MAE 0.080528 m, max 0.151926 m;
yerel FP32 girdi MAE 0.000324847 m, max 0.001587 m. Klasik yerel yöntem aynı.
USGS raporlu konum belirsizlikleri mevcut 4 kayıt için 3.2–4.7 km;
sayısal iyileşme fiziksel ölçüm doğruluğu artışı değildir.

Ölçek: yayınlanan enlem/boylam 0.001 derece, derinlik 0.1 km birimine
dönüştürülüp kaynaktan signed int16 fark olarak tutuldu; 24 değer tam
geri kazanıldı. Zaman int64 yerine int32 offset + tek int64 anchor:
64 -> 40 bayt, %37.5 azalma (yalnız zaman alanı; şema/başlık yok).
Klasik delta kodlama aynı çıktıyı üretir.
Sayma: 1..8 -> 0..7 -> kaynak sırası −2..5. İndeksleme değişikliğidir.

Kodlama: SHA-256 ile 8 mutlak ve 8 kaynaklı zaman girdisi ayrı çıktı
verdi. Sekiz farklı merkezin sıfır ofsetini bağlamsız kodlama tek girdi
oluşturur; merkezle birlikte kodlamak sekiz ayrı girdi ve özet verir.
Bu hash çarpışması veya güvenlik kanıtı değil, girdi ayrımıdır.
AES-256-GCM: aynı 8 zaman kaydını mutlak/yerel ikili kodlayıp şifreledik.
12 bayt nonce, 16 bayt etiket dahil 92 -> 68 bayt; her iki yöntem tam
geri kazanıldı ve bir bitlik değişiklik reddedildi. Şema önceden bilinir.
Aynı klasik AES-GCM, yeni şifre değil; güvenlik artışı gösterilmedi.

CPU: 8 gerçek kayıt tekrarlanarak 800000 eleman, 15 tekrar medyanı.
Gerçek 800000 farklı kayıt değildir. Mutlak int64 fark alma ile önceden
hazır int32 fark okuma ve tam kodlama/çözme kıyasları aynı sonuç verir.
Önceden hazırlanmış verinin maliyeti çekirdek testte hariçtir; tam
testte dahil. results.json içindeki süreler tek makineye ait kaba ölçümdür.
GPU, enerji, parasal maliyet ölçülmedi. Donanım üstünlüğü kanıtı değildir.

Karar: Kaynak seçimi ve ölçekleme yararlı sonlu veri temsili sağlar;
eşdeğer klasik yöntem de aynı sonucu verdiğinden özgün matematik üstünlüğü
gösterilmedi. Yeni aşama: çok daha büyük bağımsız veri kümelerinde,
dinamik kaynak seçiminin ek maliyeti ile hata/bellek/ölçek kriterlerini
birlikte optimize edip eşdeğer klasik yönteme karşı sınamak.

Çalıştırma: Python 3.12; numpy, cryptography. python run.py
Kaynaklar:
USGS bağlantıları: usgs.csv
IEEE aritmetik: https://docs.oracle.com/cd/E19957-01/806-3568/806-3568.pdf
SHA-256: https://csrc.nist.gov/pubs/fips/180-4/upd1/final
AES-GCM: https://doi.org/10.6028/NIST.SP.800-38D
