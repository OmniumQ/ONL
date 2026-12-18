# ONL–Deney 3: mevcut kuantum kaynak ağırlığının kesin sınırı

Amaç: genel SAT kararında mevcut ONL ağırlıklı sabit başlangıç durumu ve genlik yükseltmenin karmaşıklık kazanımını belirlemek; yeni model açmamak. Önceki 44 CNF ve 54 simülasyon kaydı kullanıldı; simülasyonlar yeniden çalıştırılmadı. ONL ve Deney 3 açık.

## Teorem
F, yinelenmeyen ve aynı değişkeni bir maddede birden fazla kez içermeyen CNF maddeleri kümesi olsun. C=Σ_c 2^{-|c|}, V_i=Σ_{c: i∈vars(c)}2^{-|c|}, L=Σ_i V_i/C≤k (maksimum madde genişliği). C>0. Mevcut kodda C_b, kofaktörde tekrarlanan maddeler silindikten sonraki potansiyeldir. U_i=C−V_i. C_b=U_i+E_b, 0≤E_b≤2V_i; değişkenden etkilenmeyen maddeler her iki tarafta kalır. |E_0−E_1|≤2V_i, E_0+E_1≥|E_0−E_1|. Bu nedenle |q_i|=|C_0−C_1|/max(1/8,C_0+C_1)≤V_i/C; U=0 durumunda |q|≤1 yeterlidir. Toplayınca Σ|q_i|≤L≤k.

p_i=1/2+q_i cos(0.65q_i)/4. Her x için P(x)/2^{-n}=∏_i[1+(2x_i−1)q_i cos(0.65q_i)/2]. Üst sınır AM-GM ve 1+u≤exp(u) ile (1+L/(2n))^n≤exp(L/2). Alt sınır log(1−s/2)≥−s log 2 (0≤s≤1, konkav fonksiyonun kiriş sınırı) ile 2^{-L}. Kabul kümesi üzerinde toplayınca 2^{-k}a_uniform≤a_ONL≤exp(k/2)a_uniform. Boş formülde q=0, sonuç triviyal. Bu, seçili ONL aday ağırlığına ilişkin bir teoremdir; bütün ONL veya kuantum algoritmalarına alt sınır değildir.

Tek çözümlü 3-CNF için a≤2^{-n}(1+3/(2n))^n. Standart sabit başlangıçlı Grover/genlik yükseltme iterasyonu t sonrasında başarı sin²((2t+1)arcsin√a)≤(2t+1)²a (sin(mθ) büyüklüğü ≤m|sin θ|). Başarı ≥2/3 için (2t+1)²·2^{-n}(1+3/(2n))^n≥2/3 gerekli. bounds.csv bu tamsayı alt sınırını Fraction ile tam hesaplar. Özet: t=Ω(2^{n/2}) bu arama aşaması için. Ön işleme, yeni durum hazırlığı, entangled/adaptive quantum algorithms, quantum walk, problem yapısına bağlı algoritmalar dahil değildir. UNSAT için başarısız ölçüm kesin kanıt değildir. P=NP/P≠NP veya NP⊆BQP kararı çıkmaz.

## Gerçek uygulama
Tek genişlikli CNF'de (k) kısa kofaktör maddeleri etkilenmeyen k-maddeleriyle çakışmaz; aynı işaretli kaynak maddeleri de birbirinden farklı kısa maddelere dönüşür. C0+C1=2C; C0−C1=2·2^{-k}(m_i^+−m_i^-). q_i bu oranla tek geçişte bulunur; k=3 ve m≥1 ise q_i=(m_i^+−m_i^-)/m. Aritmetik işlem sayısı O(toplam literal+n), önceki her değişken için iki kofaktör taraması O(n·toplam literal) idi. Python zaman benchmarkı yapılmadı; bu yalnız başlangıç ağırlığı hesabının karmaşıklığıdır. Kayan nokta cos hesaplama hassasiyeti ayrıca gereklidir.

44 kayıt üzerinde 766 eşitsizlik tam rasyonel aritmetikle, eşit genişlikli formüllerde tek geçiş formülü de tam aritmetikle sınandı. Önceki 20 SAT başlangıç başarı oranı yeni noktasal olasılık sınırlarıyla uyumlu. Daha önceki sayısal kuantum simülasyonları tekrar yapılmadı. 3-CNF'de en büyük eski q toplamı 1.5; eski 20 SAT kaydında en yüksek başarı olasılığı oranı 1.51467979238. Bu sonuçlar deneysel genelleme değil, teoremin arşiv üzerindeki denetimidir.

Kaynak: Brassard, Høyer, Mosca, Tapp, Quantum Amplitude Amplification and Estimation, arXiv:quant-ph/0005055 (https://arxiv.org/abs/quant-ph/0005055).

Sonuç: bu sabit ürün durumunun ağırlık katsayıları değiştirilerek veya aynı Grover iterasyonu çoğaltılarak genel polinomsal SAT çözümü elde edildiği iddia edilemez. Mevcut klasik kesin işlemler korunur. Yeni araştırma serisi açılmadı ve araştırma kapatılmadı. Fiziksel QPU kullanılmadı, genel SAT çözülemedi.
