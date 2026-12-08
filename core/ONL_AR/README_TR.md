# ONL-AR — Temel aritmetik

$$A=a+bE,\quad B=c+dE,\quad E^2=\tau I.$$
$$A\pm B=(a\pm c)+(b\pm d)E.$$
$$AB=(ac+\tau bd)+(ad+bc)E.$$
$$AB^{-1}=\frac{(ac-\tau bd)+(bc-ad)E}{c^2-\tau d^2},\quad c^2-\tau d^2\ne0.$$
Örnek: $A=6+2E$, $B=3+E$, $\tau=1$. Toplam $9+3E$, fark $3+E$, çarpım $20+12E$, bölüm $2$. $\tau=9$ olduğunda B tekildir; $QB=A$ çözümü tek olmayabilir. Norm $a^2-\tau b^2$ çarpımsaldır. R1: 109375 üçlü kayıt, 3900 geçerli bölüm, 475 tekil payda; 45927 kuantum çift-durum kaydı. R2: 67500 temel işlem, 20800 bölüm, 1476 propagatör, 4428 Lindblad kontrolü. Sayımlar örtüşebilir; fiziksel ölçüm değildir.

## Özgün kaynaklar, kod ve kayıtlar

- [research/2026-12-08/original/ONL_AR_R1/README.md](../../research/2026-12-08/original/ONL_AR_R1/README.md)
- [research/2026-12-08/original/ONL_AR_R1/tables.csv](../../research/2026-12-08/original/ONL_AR_R1/tables.csv)
- [research/2026-12-08/original/ONL_AR_R2/README.md](../../research/2026-12-08/original/ONL_AR_R2/README.md)

Kayıtlı araştırma sonuçları; yeni deney yapılmadı.

[İşlem tabloları / Operation tables](TABLES_TR_EN.md)


## Omnium sıfırı — araştırma hipotezi (R03)

ONL'de görünür `0` işareti her zaman gerçek cebirsel sıfırın kendisini temsil etmek zorunda olmayabilir. Belirli koşullarda bu işaret, içsel kaynak durumu korunmuş bir **Omnium sıfırını** temsil ediyor olabilir. Bu, araştırma hipotezidir; yeni aksiyom veya zorunlu sembol değişikliği değildir. Önceki aritmetik ve işlem yasaları yürürlükte kalır.

$$N\ne 0_{\mathcal A},\qquad \pi_\chi(N)=0_K.$$

$\Omega_0$ tek kaynak merkezidir; $-0,+0$ aynı merkezin yönlü içsel durumlarıdır. $0_K$ skaler sıfır, $0_{\mathcal A}$ toplamsal sıfırdır. Kaynak durumunu ve izdüşümünü ayırmak gerekir. ONL-LAW-001 kaynak özdeşliği rejimi $0\oslash_{\chi_{id}}0=0$; ONL-AR terslenebilir NULL örneği $E^2=2I,N=3E,6I/N=E$; ONL-QD sıfır beklentili operatör bölümü ve ONL-SR tamamlayıcı geri kazanımı farklı mekanizmalardır. Gerçek toplamsal sıfırın çarpımsal tersi bu örneklerden çıkmaz. Yeni hipotez önceki araştırmayı yeniden açmaz.

[Technical note / Teknik not](../ONL_NULL/OMNIUM_ZERO_TR.md)

![Omnium zero](../../figures/ucm/16_omnium_zero_tr.png)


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

