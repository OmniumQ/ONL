# Deney 16 — ONL / OMNL / OONL ve yapay zekâ — R01

Tarih: 15 Aralık 2026. Deney 16 açık; Deney 1–15 ve UST kapalı. LAW-001 R02 onaylanmadı.

## Amaç ve kapsam
Kaynak merkezli araştırma kontrolü, koşullu aritmetik, yönlü bilgi ve kaynak kimliği için sentetik doğrulama. Gerçek GPT, Claude veya Gemini çağrısı yapılmadı; model ağırlıkları değiştirilmedi. ONL, OMNL ve OONL'nin tam dinamiği gerçekleştirilmedi. Bu bir dış denetim prototipidir; özgün kurucu işlem yasası değildir.

Kaynak çerçevesi: ONL_AILESI_KAPSAMLI_TANIM_TR.md (OMNL üstten alta öncelik ve karşılıklı geri besleme; OONL çok yönlü içsel durumlar; UCM ortak durum); ONL_MASTER_YENI_SOHBET_TALIMATI_2026-12-09.md (MT, LAW-001 ve kaynak özdeşliği); bu konuşmada onaylanan SRI. SR, RAD, AS, QD ve tam UCM entegrasyonu bu testte yapılmadı. Bu dosyalar değişmedi.

## 1. Kaynak belleği
120 sentetik oturum, 8 kural anahtarı, her oturumda 8 başlangıç ve 100 olay, 20 sorgu. Tohum 161215. Kullanıcı onayını temsil eden set/revoke olayları yetkili olarak işaretlendi; öneriler ve gözlemler yetkisiz. Doğru cevap senaryo oluşturucu tarafından ayrı tutulan aktif durumdan alınır. Doğal dilin anlaşılması test edilmedi. Her sorguda güncel kural ya da None (etkin kural yok) beklenir. Son bahsedilen, son 8 yetkili olay, tüm geçmiş yetkili taraması ve etkin kaynak deposu karşılaştırıldı. Etkin depo geleneksel sürümlü anahtar-değer depolarıyla eşdeğerdir. Olay kaydı geçmişi korur. Zaman ölçülmedi; kayıt okuma sayısı ölçüldü. Sorgu sırasında 83294/2400 = 34.7058 kat az kayıt erişimi; 12960 olayın indeksleme için birer kez işlenmesi de sayıldığında kaba erişim oranı 83294/(12960+2400)=5.4228. Bu oran işlem süresi, RAM, token veya genel karmaşıklık üstünlüğü değildir. Gerçek LLM performansı değildir.

## 2. Yönlü kanıt
p,n ∈ {0,...,15}; sınıflar support, refute, both, neither. Tek skaler d=p−n; aynı skaler değere düşen sınıflar için her d'de en sık sınıfı seçen en iyi deterministik sınıflandırıcı test kümesi üzerinde 227/256. İki kanallı sınıflandırma 256/256 (tanım gereği). d=0 için 15 çelişkili, 1 kanıtsız durum vardır. Dört dengeli ikili durumda tek fark en fazla 3/4, iki kanal 4/4. Bu Belnap-Dunn türü dört durumlu kanıt kodlamasına eşdeğerdir; OONL'nin tamamı değildir. Tek skalerle tüm bilgi kodlanamaz iddiası yoktur; sadece seçilen fark izdüşümü kayıplıdır.

## 3. Kaynak aritmetiği
ONL-MT sabit χ koşulu: Tχ(a)=a+χ. Toplama, çıkarma, çarpma, bölme için Tχ^{-1}(Tχ(a) op Tχ(b)). Bölme ancak b+χ !=0. a,b=-5..5 ve χ=-3..3, 4 işlem = 3388 örnek. Genişletilmiş rasyonel formüllerle tam eşitlik denetlendi (aynı matematiksel tanımın iki cebirsel ifadesi; bağımsız bilimsel doğrulama değildir). Klasik aritmetik kasten koşulsuz kullanıldı; 558/3388 eşleşme, 2830 yanlış aday. Kaynak koşulu sıfır değilken 74/2904 eşleşme. 66 sahte tanımlılık ve 66 sahte tanımsızlık. χ=0 klasik alt sistem korunur. Kaynak özdeşliği klasik tersleme değildir. Bu sonuçlar LLM hatası ölçümü değil, doğru işlem rejimi seçiminin gerekliliğidir.

## 4. Kaynak kimliği
(a,u), (b,v) a,b=-3..3, u,v=-1,0,1. 441 karşılaştırma; skaler eşitlik 42 hatalı özdeşlik, tüm etiketli çift eşitliği 441/441. Etiketler sınırlı test seçimi olup OONL'nin tüm içsel yönleri değildir. Kimlik kuralları tasarım varsayımıdır.

## Mevcut yöntemlerle karşılaştırma
LongMemEval (ICLR 2025): https://proceedings.iclr.cc/paper_files/paper/2025/hash/d813d324dbf0598bbdc9c8e79740ed01-Abstract-Conference.html
AlphaProof (Nature, 2025): https://www.nature.com/articles/s41586-025-09833-y
Belnap-Dunn tipi dört durumlu mantık: https://link.springer.com/article/10.1007/s10992-021-09592-x
Bu çalışmalar yürütülen sentetik teste ait veri kaynağı değildir; bilinen yöntemlerle kavramsal karşılaştırmadır.

## Sonuç
İlk uygulanabilir hedef, modelin kaynak koşullarını ve aktif kuralları değiştirmeden kullanmasını sağlayan dış kontrol. Mevcut matematiksel metotlarla eşdeğer güçlü kontroller karşısında özgün ONL üstünlüğü bulunmadı. Gerçek GPT/Claude/Gemini ile aynı doğal dil görevlerinde ve eşit bellek/hesaplama bütçesiyle doğrulama gereklidir. Yeni yapay zekâ mimarisi, eğitim yöntemi, enerji kazanımı veya model ağırlığı değişimi ispatlanmadı. R01'de başka deneyler yeniden açılmadı.

## Yeniden üretim
Python 3.9+ (dict union), yalnız standart kütüphane. `python experiment.py`. Ham CSV, JSON ve SHA256 manifesti eklenmiştir.
