# ONL-MT — Dinamik çarpım

$$a\otimes_\chi b=(a+\chi)(b+\chi)-\chi,\qquad a\oplus_\chi b=a+b+\chi.$$
$$T_{\chi\to\eta}(a)=a+\chi-\eta.$$
$$ (a,b)\otimes_\tau(c,d)=(ac+\tau bd,ad+bc).$$

$2\otimes_1 2=8$; taşınmış sıfır −1 ve birim 0. $T_\chi(a)=a+\chi$ sabit koşulda klasik cebir izomorfizmi kurar. Bölüm $(a+\chi)/(b+\chi)-\chi$ yalnız $b+\chi\ne0$. Koşullar arasında birleşme otomatik değildir. İkinci modelde $E^2=\tau$ kaynak çarpımı görünür izdüşümden farklılaşır. Kontrol kübitli çarpım örneği 64 baz permütasyonudur, sonuçlar önceden klasik hesaplanmıştır.

## Özgün kaynaklar, kod ve kayıtlar

- [research/2026-12-08/original/ONL_LAW001_MT/README.md](../../research/2026-12-08/original/ONL_LAW001_MT/README.md)
- [research/2026-12-08/original/ONL_LAW001_MT/results.json](../../research/2026-12-08/original/ONL_LAW001_MT/results.json)

Kayıtlı araştırma sonuçları; yeni deney yapılmadı.


## ONL-AR / ONL-MT — Dört işlem ve dinamik kaynak aritmetiği

Tek merkez $\Omega_0$ ve yönlü iç durumlar korunur. Radyal halkalar A, sektörler B girdisini gösterir. Açı ve yarıçaplar görsel indekslerdir. Her panel ayrı sabit koşulu temsil eder; koşul değişimi sırasında $T_{\chi\to\eta}(a)=a+\chi-\eta$ dönüşümü gerekir.

### Toplama

$$ A+B+\chi $$

$$ 2\oplus_1 2=5 $$

![Toplama](../../figures/operations_R04/addition_tr.png)

[SVG](../../figures/operations_R04/addition_tr.svg)

### Çıkarma

$$ A-B-\chi $$

$$ 5\ominus_1 2=2 $$

![Çıkarma](../../figures/operations_R04/subtraction_tr.png)

[SVG](../../figures/operations_R04/subtraction_tr.svg)

### Dinamik çarpım

$$ (A+\chi)(B+\chi)-\chi $$

$$ 2\otimes_1 2=8 $$

![Dinamik çarpım](../../figures/operations_R04/multiplication_tr.png)

[SVG](../../figures/operations_R04/multiplication_tr.svg)

### Koşullu bölüm

$$ \frac{A+\chi}{B+\chi}-\chi $$

$$ 3\oslash_1 2=1/3 $$

![Koşullu bölüm](../../figures/operations_R04/division_tr.png)

[SVG](../../figures/operations_R04/division_tr.svg)

Bölümde $B+\chi=0$ tekildir; grafikte × işaretidir. $\chi=1$ iken 0 koordinatı çarpımsal birim, −1 toplamsal sıfırdır. Bu koordinat taşıması gerçek cebirsel sıfırın tersini tanımlamaz. Grafikler χ = −1, 1, 2 için A,B = −1…5 değerlerini gösterir. CSV ayrıca χ = 0 ve daha geniş A,B = −2…10 aralığını içerir.

[CSV — exact operations](../../figures/operations_R04/exact_operations.csv)

