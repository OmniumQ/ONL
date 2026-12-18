# ONL-AR — Source arithmetic

$$A=a+bE,\quad B=c+dE,\quad E^2=\tau I.$$
$$A\pm B=(a\pm c)+(b\pm d)E.$$
$$AB=(ac+\tau bd)+(ad+bc)E.$$
$$AB^{-1}=\frac{(ac-\tau bd)+(bc-ad)E}{c^2-\tau d^2},\quad c^2-\tau d^2\ne0.$$
Example: $A=6+2E$, $B=3+E$, $\tau=1$. Sum $9+3E$, difference $3+E$, product $20+12E$, quotient $2$. At $\tau=9$, B is singular; $QB=A$ may have multiple solutions. Norm $a^2-\tau b^2$ is multiplicative. R1: 109375 triple records, 3900 valid divisions, 475 singular denominators; 45927 quantum pair-state records. R2: 67500 arithmetic, 20800 division, 1476 propagator and 4428 Lindblad checks. Counts may overlap; not physical measurements.

## Original sources, code and records

- [research/2026-12-08/original/ONL_AR_R1/README.md](../../research/2026-12-08/original/ONL_AR_R1/README.md)
- [research/2026-12-08/original/ONL_AR_R1/tables.csv](../../research/2026-12-08/original/ONL_AR_R1/tables.csv)
- [research/2026-12-08/original/ONL_AR_R2/README.md](../../research/2026-12-08/original/ONL_AR_R2/README.md)

Archived research results; no new experiment performed.

[İşlem tabloları / Operation tables](TABLES_TR_EN.md)


## Omnium zero — research hypothesis (R03)

In ONL, a displayed `0` need not always represent the actual additive zero of an algebra. Under specified conditions it may represent an **Omnium zero**, with retained internal source state. This is a research hypothesis, not a new axiom or mandatory notation change. Existing arithmetic and operation laws remain in force.

$$N\ne 0_{\mathcal A},\qquad \pi_\chi(N)=0_K.$$

$\Omega_0$ is the single source centre; $-0,+0$ are directional internal states of that centre. $0_K$ is scalar zero and $0_{\mathcal A}$ is additive zero. Distinguish the source state from its projection. The ONL-LAW-001 identity regime $0\oslash_{\chi_{id}}0=0$, the ONL-AR invertible NULL example $E^2=2I,N=3E,6I/N=E$, ONL-QD zero-expectation operator division and ONL-SR complementary recovery are distinct mechanisms. These examples do not establish a multiplicative inverse of actual additive zero. This hypothesis does not reopen archived experiments.

[Technical note / Teknik not](../ONL_NULL/OMNIUM_ZERO_EN.md)

![Omnium zero](../../figures/ucm/16_omnium_zero_en.png)


## ONL-AR / ONL-MT — Four operations and dynamic source arithmetic

The single centre $\Omega_0$ and directional internal states are retained. Rings encode A and sectors encode B. Angles and radii are visual indices. Each panel represents a fixed context; changing contexts requires $T_{\chi\to\eta}(a)=a+\chi-\eta$.

### Addition

$$ A+B+\chi $$

$$ 2\oplus_1 2=5 $$

![Addition](../../figures/operations_R04/addition_en.png)

[SVG](../../figures/operations_R04/addition_en.svg)

### Subtraction

$$ A-B-\chi $$

$$ 5\ominus_1 2=2 $$

![Subtraction](../../figures/operations_R04/subtraction_en.png)

[SVG](../../figures/operations_R04/subtraction_en.svg)

### Dynamic multiplication

$$ (A+\chi)(B+\chi)-\chi $$

$$ 2\otimes_1 2=8 $$

![Dynamic multiplication](../../figures/operations_R04/multiplication_en.png)

[SVG](../../figures/operations_R04/multiplication_en.svg)

### Conditional division

$$ \frac{A+\chi}{B+\chi}-\chi $$

$$ 3\oslash_1 2=1/3 $$

![Conditional division](../../figures/operations_R04/division_en.png)

[SVG](../../figures/operations_R04/division_en.svg)

Division is singular when $B+\chi=0$, marked ×. At $\chi=1$, coordinate 0 is the multiplicative identity and −1 is the additive zero. This transported arithmetic does not invert the actual additive zero. The panels show A,B = −1…5 for χ = −1, 1, 2; the CSV additionally includes χ = 0 and the wider range A,B = −2…10.

[CSV — exact operations](../../figures/operations_R04/exact_operations.csv)

