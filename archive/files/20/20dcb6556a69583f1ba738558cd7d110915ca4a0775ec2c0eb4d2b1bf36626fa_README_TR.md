# ONL-UCM — Birleşik Hesaplamalı Matematik

![Architecture](../figures/ucm/01_architecture_tr.png)

| Bileşen / Component | İşlev / Role |
|---|---|
| [SOURCE-NUMBER](../core/SOURCE_NUMBER/README_TR.md) | Kaynak Sayı |
| [ONL-LAW-001](../core/ONL_LAW_001/README_TR.md) | Kurucu işlem yasası |
| [ONL-AR](../core/ONL_AR/README_TR.md) | Aritmetik |
| [ONL-NULL](../core/ONL_NULL/README_TR.md) | Kaynak durumları |
| [ONL-MT](../core/ONL_MT/README_TR.md) | Dinamik çarpım |
| [ONL-SR](../core/ONL_SR/README_TR.md) | Bilgi geri kazanımı |
| [ONL-QD](../core/ONL_QD/README_TR.md) | Kuantumsal bölüm |
| [ONL-SIM](../core/ONL_SIM/README_TR.md) | Kaynak indeksleme |
| [ONL-AS](../core/ONL_AS/README_TR.md) | Adaptif kaynak |
| [ONL-RAD](../core/ONL_RAD/README_TR.md) | Dinamik rank |
| [ONL-SORT](../algorithms/ONL_SORT/README_TR.md) | Kaynak sıralaması |

[44 methods](COMPUTATIONAL_METHODS.md) · [Geometry](GEOMETRY.md) · [P](ONL_UCM_P.md) · [N](ONL_UCM_N.md) · [Feedback](DYNAMIC_FEEDBACK.md)

Kapsam: doğrusal, doğrusal olmayan ve birleşik hesaplamalar; Öklidyen, Öklidyen olmayan, projektif ve diferansiyel geometriler; klasik, kuantum ve hibrit yöntemler; sonlu, değişken ve sonsuz boyut. Kayıtlı koşullu sonuçlar yeni evrensel teorem değildir.


## Omnium sıfırı — araştırma hipotezi (R03)

ONL'de görünür `0` işareti her zaman gerçek cebirsel sıfırın kendisini temsil etmek zorunda olmayabilir. Belirli koşullarda bu işaret, içsel kaynak durumu korunmuş bir **Omnium sıfırını** temsil ediyor olabilir. Bu, araştırma hipotezidir; yeni aksiyom veya zorunlu sembol değişikliği değildir. Önceki aritmetik ve işlem yasaları yürürlükte kalır.

$$N\ne 0_{\mathcal A},\qquad \pi_\chi(N)=0_K.$$

$\Omega_0$ tek kaynak merkezidir; $-0,+0$ aynı merkezin yönlü içsel durumlarıdır. $0_K$ skaler sıfır, $0_{\mathcal A}$ toplamsal sıfırdır. Kaynak durumunu ve izdüşümünü ayırmak gerekir. ONL-LAW-001 kaynak özdeşliği rejimi $0\oslash_{\chi_{id}}0=0$; ONL-AR terslenebilir NULL örneği $E^2=2I,N=3E,6I/N=E$; ONL-QD sıfır beklentili operatör bölümü ve ONL-SR tamamlayıcı geri kazanımı farklı mekanizmalardır. Gerçek toplamsal sıfırın çarpımsal tersi bu örneklerden çıkmaz. Yeni hipotez önceki araştırmayı yeniden açmaz.

[Technical note / Teknik not](../core/ONL_NULL/OMNIUM_ZERO_TR.md)

![Omnium zero](../figures/ucm/16_omnium_zero_tr.png)


## ONL-AR / ONL-MT — Dört işlem ve dinamik kaynak aritmetiği

Tek merkez $\Omega_0$ ve yönlü iç durumlar korunur. Radyal halkalar A, sektörler B girdisini gösterir. Açı ve yarıçaplar görsel indekslerdir. Her panel ayrı sabit koşulu temsil eder; koşul değişimi sırasında $T_{\chi\to\eta}(a)=a+\chi-\eta$ dönüşümü gerekir.

### Toplama

$$ A+B+\chi $$

$$ 2\oplus_1 2=5 $$

![Toplama](../figures/operations_R04/addition_tr.png)

[SVG](../figures/operations_R04/addition_tr.svg)

### Çıkarma

$$ A-B-\chi $$

$$ 5\ominus_1 2=2 $$

![Çıkarma](../figures/operations_R04/subtraction_tr.png)

[SVG](../figures/operations_R04/subtraction_tr.svg)

### Dinamik çarpım

$$ (A+\chi)(B+\chi)-\chi $$

$$ 2\otimes_1 2=8 $$

![Dinamik çarpım](../figures/operations_R04/multiplication_tr.png)

[SVG](../figures/operations_R04/multiplication_tr.svg)

### Koşullu bölüm

$$ \frac{A+\chi}{B+\chi}-\chi $$

$$ 3\oslash_1 2=1/3 $$

![Koşullu bölüm](../figures/operations_R04/division_tr.png)

[SVG](../figures/operations_R04/division_tr.svg)

Bölümde $B+\chi=0$ tekildir; grafikte × işaretidir. $\chi=1$ iken 0 koordinatı çarpımsal birim, −1 toplamsal sıfırdır. Bu koordinat taşıması gerçek cebirsel sıfırın tersini tanımlamaz. Grafikler χ = −1, 1, 2 için A,B = −1…5 değerlerini gösterir. CSV ayrıca χ = 0 ve daha geniş A,B = −2…10 aralığını içerir.

[CSV — exact operations](../figures/operations_R04/exact_operations.csv)

## ONL-SORT — Kaynak tabanlı sıralama

Özgün sonlu sıralama sözleşmesi: $J_t(p)=(p(t),p'(t),p''(t)/2)$. Aynı görünür değerli iki kaynak A=(0,2,0), B=(0,−1,3), t=0 için türev anahtarı B’yi A’dan önce sıralar. Özgün kayıt kimlikleri korunur. Tam eşitlerde girdi sırası korunur. Tekil sınıf sonraki anahtarları gerektirmez.

![ONL-SORT](../figures/operations_R04/sorting_trace_tr.png)

![ONL-SORT stages](../figures/operations_R04/sorting_stages_tr.png)

72 özgün benchmark senaryosunda 224.256 kayıt ve 857.992 etkin anahtar hesabı. Tam anahtarlı referans 1.345.536 çağrı yapmıştır; önbellekli karşılaştırıcı da 857.992 çağrı yapmıştır. 4.665 küçük doğruluk testinde ve 72 performans vakasında uyuşmazlık yoktur. Bu, evrensel hız üstünlüğü kanıtı değildir.

[CSV — sorting stages](../figures/operations_R04/sorting_stages.csv) · [SVG — trace](../figures/operations_R04/sorting_trace_tr.svg) · [SVG — stages](../figures/operations_R04/sorting_stages_tr.svg) · [Original benchmark](../experiments/10_ONL_SORT/original/benchmark.csv) · [Original implementation](../experiments/10_ONL_SORT/original/onl_sort.py)

