# ONL — Türkçe

[Türkçe ana metin](README.md#türkçe) · [ONL-UCM ayrıntılı Türkçe mimari](ONL_UCM/README_TR.md)


### ONL nedir?

ONL, tamamlanmış evrensel bir teori değil, bağımsız bir matematiksel araştırma programıdır. Sayı sistemlerini, yönlü içsel durumları, geometriyi ve hesaplama kaynaklarını tek merkezli adaptif kaynak mimarisinde ele alır. $\Omega_0$ Kaynak Sayı referansıdır; $-0$ ve $+0$ aynı merkezin içsel yön durumlarıdır. Kaynak, izinli yapıların türlendirilmiş ve genişletilebilir ailesidir; ücretsiz sınırsız hesaplama değildir.

### İki kurucu motivasyon

1. **Sıfıra bölünme problemi.** Programlamadaki sıfıra bölünme hatası, sıfırın, yönün, kaynak özdeşliğinin ve matematiksel bilginin araştırılmasına yol açtı. ONL bakışıyla çözüm mekanizması, nesneyi skaler sıfıra indirgemek yerine bütün kaynak temsili ve koşullarını korumaktır. Kayıtlı ONL-QD modellerinde beklentileri sıfır olan terslenebilir operatörlerin bölümü hesaplanır. ONL-LAW-001, $0\oslash_{\chi_{id}}0=0$ dahil ayrı kaynak özdeşliği işlemini tanımlar. Taşınmış aritmetikte de gösterilen sıfır, ilgili cebirin toplamsal sıfırı değilse bölen olabilir. Bunlar ONL bakışıyla sınırları belirlenmiş çözüm mekanizmalarıdır; gerçek cisim sıfırının veya sıfır operatörünün terslendiği iddiası değildir.
2. **Fiziksel gerçekliğin arkasındaki yapıyı araştırmak.** Hayal edin, gerçekliğimizi bir fermuar gibi açabilsek ve arkasındaki yapıyı görebilsek karşımıza hangi yeni sorular, problemler ve matematiksel ya da fiziksel ilişkiler çıkardı? Günümüzün hesaplama araçlarıyla bu merakımızı giderebilir miydik? ONL, mevcut bilimsel yöntemlerle bu soruların araştırılmasına, matematiğe ve fiziğe katkı sağlamaya çalışır. Bu düşünce deneyi bir araştırma motivasyonudur; keşfedilmiş gizli fiziksel yapı iddiası değildir.

### ONL neden işe yarıyor? — Sınanmış modeller kapsamında

Mevcut sayı sistemleri ve cebirler korunur; ONL-AS koşul, durum, hedef ve hata bütçesine göre izinli kaynakları seçer. ONL-NULL sıfır izdüşümde de kaynak bileşenlerini, ONL-SR tamamlayıcı bilgiyi korur. ONL-QD skaler beklentilerin bölümü yerine operatör bölümünü hesaplar. ONL-SIM indeks, sıra, miktar ve başlangıcı ayrıştırır. ONL-SORT eşit ön ek sınıflarını rafine ederek gereksiz anahtar hesaplarını önler. ONL-RAD temsil rankını uyarlamayı araştırır. Böylece hesaplama, optimizasyon, indeksleme, kararlılık, hassasiyet, kaynak maliyeti, bilgi korunumu ve geri kazanımı için koşullu mekanizmalar geliştirilir.

ONL mevcut problemleri kendi bilimsel alanları içerisinde ele alır; denklemler, algoritmalar ve varsayımlar üzerinde tersine mühendislik uygular. Olumlu ve olumsuz çıktılar ONL-UCM-P ve ONL-UCM-N üzerinden kurucu araştırmaya geri beslenir. Amaç mevcut paradigmaları geçersiz kılmak değil, daha ileri bir seviyeye taşımaya katkıda bulunmaktır.

![ONL](figures/ucm/ONL_number_line_TR_EN.png)
![Mimari](figures/ucm/01_architecture_tr.png)

[Örnekler](README.md#examples--örnekler) · [Deneyler](README.md#experiments--deneyler)


## Omnium sıfırı — araştırma hipotezi (R03)

ONL'de görünür `0` işareti her zaman gerçek cebirsel sıfırın kendisini temsil etmek zorunda olmayabilir. Belirli koşullarda bu işaret, içsel kaynak durumu korunmuş bir **Omnium sıfırını** temsil ediyor olabilir. Bu, araştırma hipotezidir; yeni aksiyom veya zorunlu sembol değişikliği değildir. Önceki aritmetik ve işlem yasaları yürürlükte kalır.

$$N\ne 0_{\mathcal A},\qquad \pi_\chi(N)=0_K.$$

$\Omega_0$ tek kaynak merkezidir; $-0,+0$ aynı merkezin yönlü içsel durumlarıdır. $0_K$ skaler sıfır, $0_{\mathcal A}$ toplamsal sıfırdır. Kaynak durumunu ve izdüşümünü ayırmak gerekir. ONL-LAW-001 kaynak özdeşliği rejimi $0\oslash_{\chi_{id}}0=0$; ONL-AR terslenebilir NULL örneği $E^2=2I,N=3E,6I/N=E$; ONL-QD sıfır beklentili operatör bölümü ve ONL-SR tamamlayıcı geri kazanımı farklı mekanizmalardır. Gerçek toplamsal sıfırın çarpımsal tersi bu örneklerden çıkmaz. Yeni hipotez önceki araştırmayı yeniden açmaz.

[Technical note / Teknik not](core/ONL_NULL/OMNIUM_ZERO_TR.md)

![Omnium zero](figures/ucm/16_omnium_zero_tr.png)


## ONL-AR / ONL-MT — Dört işlem ve dinamik kaynak aritmetiği

Tek merkez $\Omega_0$ ve yönlü iç durumlar korunur. Radyal halkalar A, sektörler B girdisini gösterir. Açı ve yarıçaplar görsel indekslerdir. Her panel ayrı sabit koşulu temsil eder; koşul değişimi sırasında $T_{\chi\to\eta}(a)=a+\chi-\eta$ dönüşümü gerekir.

### Toplama

$$ A+B+\chi $$

$$ 2\oplus_1 2=5 $$

![Toplama](figures/operations_R04/addition_tr.png)

[SVG](figures/operations_R04/addition_tr.svg)

### Çıkarma

$$ A-B-\chi $$

$$ 5\ominus_1 2=2 $$

![Çıkarma](figures/operations_R04/subtraction_tr.png)

[SVG](figures/operations_R04/subtraction_tr.svg)

### Dinamik çarpım

$$ (A+\chi)(B+\chi)-\chi $$

$$ 2\otimes_1 2=8 $$

![Dinamik çarpım](figures/operations_R04/multiplication_tr.png)

[SVG](figures/operations_R04/multiplication_tr.svg)

### Koşullu bölüm

$$ \frac{A+\chi}{B+\chi}-\chi $$

$$ 3\oslash_1 2=1/3 $$

![Koşullu bölüm](figures/operations_R04/division_tr.png)

[SVG](figures/operations_R04/division_tr.svg)

Bölümde $B+\chi=0$ tekildir; grafikte × işaretidir. $\chi=1$ iken 0 koordinatı çarpımsal birim, −1 toplamsal sıfırdır. Bu koordinat taşıması gerçek cebirsel sıfırın tersini tanımlamaz. Grafikler χ = −1, 1, 2 için A,B = −1…5 değerlerini gösterir. CSV ayrıca χ = 0 ve daha geniş A,B = −2…10 aralığını içerir.

[CSV — exact operations](figures/operations_R04/exact_operations.csv)

## ONL-SORT — Kaynak tabanlı sıralama

Özgün sonlu sıralama sözleşmesi: $J_t(p)=(p(t),p'(t),p''(t)/2)$. Aynı görünür değerli iki kaynak A=(0,2,0), B=(0,−1,3), t=0 için türev anahtarı B’yi A’dan önce sıralar. Özgün kayıt kimlikleri korunur. Tam eşitlerde girdi sırası korunur. Tekil sınıf sonraki anahtarları gerektirmez.

![ONL-SORT](figures/operations_R04/sorting_trace_tr.png)

![ONL-SORT stages](figures/operations_R04/sorting_stages_tr.png)

72 özgün benchmark senaryosunda 224.256 kayıt ve 857.992 etkin anahtar hesabı. Tam anahtarlı referans 1.345.536 çağrı yapmıştır; önbellekli karşılaştırıcı da 857.992 çağrı yapmıştır. 4.665 küçük doğruluk testinde ve 72 performans vakasında uyuşmazlık yoktur. Bu, evrensel hız üstünlüğü kanıtı değildir.

[CSV — sorting stages](figures/operations_R04/sorting_stages.csv) · [SVG — trace](figures/operations_R04/sorting_trace_tr.svg) · [SVG — stages](figures/operations_R04/sorting_stages_tr.svg) · [Original benchmark](experiments/10_ONL_SORT/original/benchmark.csv) · [Original implementation](experiments/10_ONL_SORT/original/onl_sort.py)

