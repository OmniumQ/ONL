# ONL kaynak seçimi – aksiyomatik ve sayısal denetim

Bu paket UST ve 0.Element içermez. Bütün sayı türlerini kapsayan ONL ontolojisinin seçilmiş, türlendirilmiş matematiksel bir modeli inceleniyor; her tür için aynı aritmetik varsayılmıyor.

T1: Yerel cisim işlemleri T_a(x)=x-a ile taşınır. T_ab=T_b^{-1}T_a. Ortak kayıp ölçüsü değiştirilmezse kaynak etiketi optimumu değiştirmez.
T2: Boş olmayan kompakt kabul edilebilir kümede sürekli reel maliyet minimuma ulaşır. Kapalı konveks Hilbert altkümesi üzerinde sürekli türevlenebilir, m-kuvvetli konveks maliyet için minimizer tektir (varlık için örneğin kompaktlık veya uygun coercivity ve zayıf alt yarı süreklilik); iki parametre arasındaki düzgün gradyan farkı L*d ise minimizer farkı en fazla L*d/m. Kanıt: iki varyasyonel eşitsizlik ve güçlü monotonluk.
T3: Sonlu adaylar için L_i<=J_i<=U_i. min_j U_j < L_i ise i elenebilir. Tek aday kalması kesin optimumu, tüm aralıklar tam ise tüm minimizerleri verir. u=min U, l=min L; üst sınırı minimize eden adayın pişmanlığı <=u-l. Yaklaşan aralıklar ve kesin pozitif fark varsa tek optimum sonlu adımda belirlenir; eşitlikte sonlanma garantisi yoktur. Ortak toplamsal maliyet seçimi etkilemez.
T4: P projeksiyonunda PABP-PAPBP=PA(I-P)BP. Norm farkı <=||PA(I-P)|| ||(I-P)BP||. Bu yapısal özdeşlik, erken projeksiyonun ne zaman güvenli olduğunu açıklar.
T5: Sonlu ufuk ve bilinen maliyetler: V_t(j)=c_t(j)+min_i[V_(t-1)(i)+d(i,j)]. Alt ve üst maliyetlerle ayrı DP çalıştırıldığında L<=C*<=C(p_U)<=U ve C(p_U)-C*<=U-L. Geleceği bilmeyen çevrimiçi sistem için optimum garanti edilmez.

## Çalıştırma
Python 3, NumPy, SciPy, SymPy. `cd replay && python check.py > output.txt`, sonra `python ../selection.py`. Alternatif olarak paket kökünden `python selection.py` (replay sonuçları hazır).
- replay/: önceki 100 temsilî matematik denetimi yeniden çalıştırılmıştır.
- 100_area_audit.csv: 100 eski denetimin yeni çekirdek ile ilişkisi; her alanda yeni bağımsız algoritma performansı ölçülmedi.
- selection_trials.csv: 1.000 sentetik 8 adaylı seçim deneyi (kesin 12 ondalık hane tamsayı modeli), eşitlikler dahil bütün optimum kümeleri doğrulandı.
- path_trials.csv: 200 sentetik 3 aday, 6 adımlı yol deneyi; tüm 729 yol ile karşılaştırıldı. Geçiş maliyeti 0.2; tolerans 1e-6. İlk kaynak serbest. Gelecek kayıplar biliniyor.
- summary.json: sonuç özeti.

Hassasiyet iş yükü = tüm oracle çağrılarında istenen ondalık basamakların toplamı. Gerçek çalışma süresi veya enerji ölçümü değildir. Oracle kesin tamsayı maliyetlerden sınırlar üretir; gerçek fonksiyon değerlendirme maliyeti ölçülmez. Uniform 12 basamak karşılaştırması da aynı oracle modelindedir. Adaptif yöntem 1,2,4,8,12 basamak sıralamasını kullanır; yeniden hesaplama maliyetini de toplar. Bu eşik dizisi araştırma amacıyla seçilmiştir. Tüm örnekler simüle edilmiştir; genel üstünlük veya yeni literatür teoremi iddia edilmez.

## Literatür karşılaştırma başlangıcı
- Berge maximum theorem (1963): varlık ve çözüm kümesi sürekliliği; https://davidnkraemer.github.io/ln/max-theorem-is-overpowered
- Shewchuk (1997): adaptive precision and robust geometric predicates; https://www.cs.cmu.edu/~quake/robust.html
- Johansson (2017), Arb: https://arxiv.org/abs/1611.02831
- Caruso, Roe, Vaccon (2014), Tracking p-adic precision: https://arxiv.org/abs/1402.7142
- Borodin, Linial, Saks (1992), metrical task systems: https://cris.huji.ac.il/en/publications/an-optimal-on-line-algorithm-for-metrical-task-system/
- Convex optimization / proximal mappings: https://epubs.siam.org/doi/book/10.1137/1.9781611977806

Bu literatür karşılaştırması hedefli bir ilk taramadır; matematiksel özgünlük veya öncelik incelemesi tamamlanmamıştır.
