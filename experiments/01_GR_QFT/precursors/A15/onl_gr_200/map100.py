import csv,collections
from pathlib import Path
D=Path(__file__).parent
# direct: actual technique is used in named check; related: conceptual applicability not an independent test; open: no relevant rigorous application in this run.
# IDs match the user-supplied 100-area list exactly.
entries='''1|D|1-20|Aritmetik oran ve fark
2|D|49-53,61-76|Kökler ve polinom denklemleri
3|R|21-34|Yapı taşıma; soyut cebir genel uygulaması yok
4|D|21-34,185-190|Matris, özdeğer, ters
5|D|22,33,121-124|Tensör ve dış çarpım
6|R|63,76|Polinom halkaları; ideal ve lokalizasyon çalışılmadı
7|D|186-187,plane_wave_order.csv|Değişmesiz operatör çarpımı
8|O|-|GR için zincir kompleksleri kurulmadı
9|R|9,12,21-34|Lorentz dönüşümü; grup aksiyomları ayrı sınanmadı
10|R|63,76|Polinomlar; halka teorisi ayrı sınanmadı
11|D|1-20,181-184|Reel cisimde işlemler
12|O|-|Galois grupları hesaplanmadı
13|R|149-151,159|Spin-2 dönüşümü; temsil sınıflandırması yapılmadı
14|O|-|Düzen kafesi değil, GR için özel kafes teorisi kurulmadı
15|O|-|Evrensel cebir ayrı uygulanmadı
16|R|63,76|Cebirsel sıfır kümeleri; şema ve demetler yok
17|O|-|Aritmetik geometrinin GR uygulaması tanımlanmadı
18|D|35-40,149-151|Yerel Öklid uzayında norm ve alan
19|D|35-40,96-97|Küresel ve sabit eğrilikli geometri
20|D|21-24,49-54|Koordinatlar ve yörünge denklemleri
21|D|21-40,41-44|Bağlantı ve eğrilik
22|D|35-40,96-99|Riemann geometri ve Lorentz imzalı benzeri
23|D|plane_wave_order.csv|Simplektik transfer matrisi artığı
24|O|-|Projektif eşdeğer geodezikler hesaplanmadı
25|D|21-34,194-195|Afin hareketli koordinatlar
26|R|199|Sınırlı aday seçimi; konveks geometri testi yok
27|R|198|Sonlu fark ağı; ayrık eğrilik yok
28|R|21-24,photon.csv|Sayısal geometri; ağ algoritması yok
29|O|-|Fraktal boyut veya kaotik saçılma taraması yok
30|D|9-11,40,152-154,159|Trigonometrik ve hiperbolik fonksiyonlar
31|R|37,45-48|Koordinat tekilliği ve yüzey topolojisi; global ispat yok
32|D|47,181-184,joint_limits.csv|Seçilen reel topolojide yakınsaklık
33|R|37|Euler karakteristiği; homoloji hesaplanmadı
34|R|21-34|Tersinir düzgün koordinatlar; global diferansiyel topoloji yok
35|O|-|Global geometrik topoloji yok
36|O|-|Düğüm değişmezleri yok
37|D|21-34,35-40|Yerel manifold koordinatları
38|D|25-30,41-44,83,93,162|Türev ve integral
39|D|speed.csv,joint_limits.csv,photon.csv|Asimptotik limitler
40|O|-|Kompleks analitik uzatma ve rezidü hesabı yok
41|D|186-190,200|Sonlu ve sonsuz operatör örnekleri; sentetik
42|R|152-154|Harmonik ayrışım; genel harmonik analiz yok
43|D|152-154|Harmoniklerin periyot ortalaması
44|D|116,194|Laplace ve gradyan
45|D|22-30,121-130,141-151|Tensör işlemleri
46|R|152-154,192|Ortalama ölçüsü; ölçü teorisi genel denetimi yok
47|D|37,93,100,166,photon.csv|İntegral yöntemleri
48|R|181-184,speed.csv|Sonsuz küçük mertebe; hiperreel model değil
49|O|-|p-adik GR modeli fiziksel olarak tanımlanmadı
50|R|37|Gauss-Bonnet örneği; global analiz sınırlı
51|D|131,162,plane_wave_order.csv|ODE ve transfer matrisi
52|D|147,188-193|Dalga denklemi ve sentetik PDE limitleri
53|O|-|GR integral denklem çözümü yapılmadı
54|R|198|Sonlu fark türevi; fark evrimi yok
55|D|field_equations.json,49-51|FLRW mini-süperuzay eylemi varyasyonu ve durağan yörünge
56|D|110,131,plane_wave_order.csv|Dinamik akış
57|O|-|Kaotik GR yörünge Lyapunov taraması yok
58|O|-|Ergodik GR modeli yok
59|O|-|Sayılar teorisi özel GR uygulaması yok
60|O|-|Temel sayılar teorisi özel uygulaması yok
61|O|-|Analitik sayılar teorisi özel uygulaması yok
62|O|-|Cebirsel sayılar teorisi özel uygulaması yok
63|O|-|Hesaplamalı sayılar teorisi özel uygulaması yok
64|O|-|Diofant yaklaşımı yok
65|R|199|Aday kümeleri; küme teorisine özgü sonuç yok
66|O|-|GR aksiyomatik küme teorisi denetimi yok
67|R|126-127,168,199|Mantıksal koşullar; biçimsel ispat sistemi yok
68|O|-|Model teorisi yok
69|R|21-30,41-44|Sembolik doğrulama; formal ispat denetleyicisi yok
70|O|-|Hesaplanabilirlik teorisi özel sonucu yok
71|R|185-187|Morfizm bileşimi benzerliği; kategori teoremi yok
72|O|-|Tip teorisiyle formel GR yok
73|O|-|Bulanık GR modeli yok
74|O|-|Kombinatorik GR modeli yok
75|O|-|Sayma kombinatoriği yok
76|O|-|Ekstremal kombinatorik yok
77|O|-|Cebirsel kombinatorik yok
78|O|-|Graf tabanlı GR çözümü yok
79|O|-|Matroid teorisi yok
80|O|-|Ramsey teorisi yok
81|D|125-128,168,199|Eşitsizlikler ve sıralama; basit örnek
82|R|138-139|Yön dağılımı ikinci momenti; stokastik örnekleme yok
83|O|-|Stokastik GR SDE çözümü yok
84|O|-|Gözlemsel veri istatistiği yok
85|O|-|İstatistiksel çıkarım yok
86|O|-|Bayes parametre çıkarımı yok
87|D|181-200,photon.csv,speed.csv,collision.csv|Hassasiyet ve kararlı integrasyon
88|D|49,51,199|Kritik noktalar ve sınırlı seçim
89|O|-|LP GR modeli yok
90|R|49,51|Durağan noktalar; genel NLP çözümü yok
91|R|186-190|Kararlılık; aktif kontrol tasarlanmadı
92|O|-|Yöneylem araştırması yok
93|O|-|Oyun teorisi GR modeli yok
94|R|186-187|Projeksiyon bilgisi; Shannon ölçüsü yok
95|O|-|Kodlama teorisi GR uygulaması yok
96|O|-|Kriptografi GR uygulaması yok
97|D|1-200,deep.py|Matematiksel fizik
98|O|-|Matematiksel biyoloji konu dışı
99|O|-|Finansal matematik konu dışı
100|O|-|Aktüerya matematiği konu dışı'''
areas=list(csv.DictReader(open(D/'math100_input.csv',encoding='utf-8-sig')))
rows=[]
for line in entries.splitlines():
 n,st,refs,desc=line.split('|'); n=int(n); a=areas[n-1];assert int(a['no'])==n
 rows.append({'no':n,'alan':a['alan'],'durum':{'D':'Doğrudan yöntem veya temsilî örnek','R':'İlişkili; bağımsız uygulama yok','O':'Açık / konu dışı'}[st],'referans':refs,'aciklama':desc,'kod':st})
assert len(rows)==100
with (D/'math100_GR_map.csv').open('w',encoding='utf-8-sig',newline='') as f:
 w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
print(collections.Counter(r['kod'] for r in rows))
