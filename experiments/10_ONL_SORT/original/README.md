# Deney 10 — ONL-SORT v1.0 / R1–R8 kapanış
Tarih: 7 Aralık 2026. Durum: KAPALI. ONL ana matematiksel araştırması açık; Deney 1–9 yeniden açılmadı. R0 ayrı tarihsel kaynak.

## Kullanım
Python 3.13.5, NumPy 2.3.5 (yalnız deney kodu için). `python experiment.py` ve `python additional.py` tekrar üretim komutlarıdır. `onl_sort.py` standart kütüphane ile çalışır. Örnek:
```python
from onl_sort import Source, onl_sort
rows=[Source((0,2,0),(0,0,0),(0,0),0), Source((0,-1,3),(0,0,0),(0,0),1)]
order=onl_sort(rows,condition=0)
print(order)  # [1,0]; sıfır tabanlı özgün kimlikler
print([rows[i] for i in order])
```
## Matematiksel sözleşme
Girdi: sonlu kayıtlar, tamsayı katsayılı ikinci derece p,q, ortak tamsayı koşul t, ortak boyutlu tamsayı kafes v, altı bilinen tek-kübit saf durum etiketi. Tek merkez Omega0 model etiketi; bilgi veya hesaplama oraklı değil. Dinamik kaynak J_t(p) = (p(t),p'(t),p''(t)/2), Z[e]/(e^3). Çarpım kesilmiş konvolüsyon. Anahtar sırasıyla p(t); türev katsayıları; J_t(p)J_t(q)+J_t(q)^2; Öklid ve Lorentz norm kareleri; kafes grafiği bağlı bileşeninin sözlük minimumu ve v; Pauli X,Y,Z beklentileri; özgün kayıt indeksi. Kafes komşuluğu Manhattan 1. Öncelikler, koordinat sistemi ve komşuluk seçimi deney kararıdır; evrensel, koordinattan bağımsız veya fiziksel uzay modeli değildir. Kaynak bilgisi girdi kayıtlarında korunur; her özellik hesaplanmak zorunda değildir. Eşit skalerli p çiftinde S=J_t(p_i)-J_t(p_j) çekirdeğe aittir; bu bir denge karşılaştırmasıdır, evrensel korunum yasası değil. NULL, bilinmeyen veri veya Lorentz null ile aynı tür değildir. Bilinmeyen veri politikası ve sonsuz boyut yoktur.

## Algoritma ve ispat
Başta tek grup. Her aşamada yalnızca birden fazla kayıt içeren eşit ön ek sınıfları, sonraki anahtarın değerine göre kararlı şekilde bölünür; alt sınıflar artan anahtar sırasıyla yazılır. İndüksiyon: k adım sonra gruplar tam olarak eşit k-ön ek sınıflarıdır ve birbirlerine göre sıralıdır. Tekil sınıfı daha ileri anahtar değiştiremez. Tam eşitlerde girdi sırası korunur. Böylece sonuç tam sözlük anahtarı sıralamasıyla aynıdır; bütün kimlikler bir kez bulunur. Aşamalar sabit koşul altında çalışır; ikili karşılaştırmaya göre değişen koşul geçişliliği bozabilir. Koşul değişirse yeniden hesap gerekir. Dinamik terslenme örneği additional.json.
Sabit anahtar sayısı ve boyut, sabit kelime maliyeti ve beklenen O(1) hash işlemleri altında O(n log n) zaman, O(n) ek alan; boyut ve katsayı bit uzunluğu değişirse bu maliyetler ayrıca hesaba katılır. Topoloji gerektiğinde tüm girdi üzerinden kurulur: d boyutta her nokta 2d komşu, tuple üretim/hash maliyeti d ile büyür. Hash worst-case daha kötü olabilir. Genel karşılaştırmalı sıralamanın alt sınırı aşılmamıştır. Bu teknik ön ek sınıflarını rafine eden bilinen çok anahtarlı sıralamaya yakındır.

## R1–R8 kapsamı
R1 kaynak jetleri; R2 kesilmiş çarpım ve kare; R3 iki metrik ve ayrık bağlı bileşen; R4 boyut 2,8 benchmark, 2/4/8/16 metrik denetimi; R5 eşitlik ve aktivasyon koşulları, Pauli komütatör; R6 klasik hesaplanan tam anahtar sıralarının tersinir 4 girdili 5 karşılaştırıcılı ağda kodlanması, 13 kübit eşdeğeri durum vektörü simülasyonu (8 veri ve 5 bayrak). Bu ağ kaynak sıralarını önceden hesaplıyor: uçtan uca yeni kuantum sıralayıcı veya kuantum hızlanması değil. 8192 baz permütasyonu, 256 sıfır bayraklı giriş, 1296 önceden rank kodlu ONL girdi, 8 rastgele süperpozisyon. Bayraklar korunur; ters işlem girişleri geri getirir. R7 ortak anahtar ve adaptif ONL-AS; R8 aynı hedefte tam anahtarlı Python sorted ve önbellekli kısa devre karşılaştırıcısıyla ölçüm. 44 yöntemin tamamı uygulanmadı; fiziksel QFT, sürekli eğri manifoldlar, sonsuz kaynak ve gerçek kuantum donanımı kapsam dışıdır.

## Sonuçlar ve sınırlar
results.json, benchmark.csv, additional.json ham sonuçlardır. 4665 küçük test, 72 performans vakası (224256 kayıt toplam, tekrarlar hariç), eşit sonuçlar. 1345536 tam anahtar çağrısı yerine 857992 (%36.234 azalma); önbellekli karşılaştırıcı da 857992 çağrı yaptı. Dolayısıyla yeni bilgi-teorik azaltım kanıtı yok. Medyan zaman oranı tam anahtarlı referansa 1.20, önbellekli karşılaştırıcıya 1.55; tam referansa karşı 64/72, diğerine 72/72. Tek makine Python ölçümü, 3 tekrar medyanı, girdi oluşturma hariç, model doğrulama/topoloji dahil, belleğin ölçümü yok. Sadece skaler hedefte additional.py ile plain sorted karşısında daha yavaş. Yeni algoritmik paradigma/özgünlük, mevcut en iyi çok anahtarlı algoritmaya üstünlük, P-NP veya kuantum hızlanması ispatlanmadı. ONL-UCM-P: exact projection, bütün kayıtları koruma, lazy kaynak anahtarları, birleşik model. ONL-UCM-N: aynı iş miktarını klasik lazy comparator da sağlayabiliyor, seçilen modelde hızlanma koşullu, sırf skaler problemde ek maliyet, kuantum rank kodlama zaten klasik sıralama gerektiriyor.

Kaynak karşılaştırması: https://opendsa.cs.vt.edu/ODSA/Books/rutgers/21:198:335/spring-2025/01/html/SortingLowerBound.html ; https://www.nature.com/articles/s41534-018-0071-5 (tersinir karşılaştırıcı ve bayrak).
