# Deney 2 / R1 — ONL topoloji, Hilbert ve spektral operatör denetimi

UST sabitleri ve fiziksel kanal varsayımları kullanılmadı. C, Q ve Omega yalnızca etiket. Boyutsuz örnekler. Deney 1 tekrar açılmadı.

## Tekrarlama
Python 3 + NumPy, SciPy, pandas, SymPy, mpmath. `OPENBLAS_NUM_THREADS=1 python run.py` yeni testleri ve 500 başlık kapsam haritasını üretir. `python regress.py` önceki temsilî kodları yeniden çalıştırır ve envantere regresyon sütunlarını ekler. İki işlem sırasıyla yapılmalı. baseline/ özgün listelerin kopyalarıdır.

114 yeni testin hepsi seçilen toleransları sağladı (çoğu ölçekli mutlak tolerans 1e-9, spektral ince ağ 2e-5). 60 spektral ağ değerlendirmesi içinde 12 ince ağ çift özdeğer testi vardır; 25 saçılma, 12 eğrilik integrali vb. 114, toplam test satırı olup bağımsız teorem sayısı değildir. 500 başlıkta 43 doğrudan temsilî, 45 ilişkili/analojik, 412 yalnız kapsam haritası. Bir test birden çok başlıkla ilişkili olabilir. 500 eski kaydın tamamı yeniden üretildi; eski QFT 164 PASS, 13 EVAL, 23 OPEN; matematik 76 D, 8 B, 16 M (farklı model); GR 161 sayısal + 39 sembolik/diğer eşleşme. 500 eski satırın birebir yeniden üretilmesi yeni topolojik uygulama anlamına gelmez.

## Matematik
- X0 ayrık toplamı, 3 bileşen. Merkez izdüşümü 3 değeri birleştirir, 2 bağımsız farkı kaybeder. X1 çemberi geçiş aralığı eklenerek kurulur, X0 ile homeomorf değildir.
- Lebesgue ölçüsü yanında pozitif atom ağırlığı mu; X0 Hilbert uzayı L²(R) ⊕ C ile üniter eşdeğer. Yönlü uçların kendisi Lebesgue L² sınıflarında noktasal veri değildir, izler için Sobolev düzenliliği veya ek atom gerekir.
- Örnek form: [-1,1], dış uç Dirichlet, f(0-)=f(0+)=z, q=∫|f'|²+κ|z|², norm²=∫|f|²+mu|z|². mu>0 için kapalı yoğun tanımlı form; mu=0 için sıradan delta etkileşimi. Özdeğer şartı 2k cot(k)+κ=mu k² (çift modlar), (nπ)² tek modlar. Kütle yığmalı sonlu eleman özdeğerleri, 4 mu ×3 κ ×5 ağ. Bu seçim tüm ONL topolojisinden zorunlu çıkmaz.
- Delta saçılması: gerçek alpha, T=4k²/(4k²+alpha²). 1B standart model.
- Çember ve iki Dirichlet yarım çember, aynı toplam uzunluk, ısı izi farkı tam 1. Bu fark sınır koşullarından doğar.
- GR örnek ürün metriği ds²=-dt²+dx²+f²dy²+dz², f=1+κ sqrt(x²+ε²); R sqrt|g|=-2f'', integral [-1,1] → -4κ. Bu GR'nin dağılımsal arayüz geometrisine örnek, birleşim teorisi değildir.
- Projektif kutup z=tan(θ/2), θ=π−ε: z=cot(ε/2); ε ayrı girdi. 160 basamaklı referansın binary64 yuvarlamasıyla eşitlik, tam gerçek sayı doğruluğu anlamına gelmez. Standart ters kart aynıdır. Hız/maliyet üstünlüğü ölçülmedi.
- Sonlu üniter bloklar arası Frobenius geçiş toplamı eşittir. Kapalı sonlu üniter modelde katı tek yönlü net blok geçişi mümkün değil; açık sistem ve sonsuz boyut için ayrıca araştırma gerekir.

## Karşılaştırma kaynakları
Kostrykin–Schrader, Kirchhoff's Rule for Quantum Wires, https://arxiv.org/abs/math-ph/9806013
Hearing Point Masses in a String, https://doi.org/10.1137/S0036141093244283
GR arayüz koşulları: https://arxiv.org/abs/2603.04645

Özgün teorem, yeni fizik, GR–QFT birleşimi veya en iyi standart yöntemlere karşı algoritmik üstünlük kanıtlanmadı.
