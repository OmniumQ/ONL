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

