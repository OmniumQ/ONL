## ONL-AR / ONL-MT — Four operations and dynamic source arithmetic

The single centre $\Omega_0$ and directional internal states are retained. Rings encode A and sectors encode B. Angles and radii are visual indices. Each panel represents a fixed context; changing contexts requires $T_{\chi\to\eta}(a)=a+\chi-\eta$.

### Addition

$$ A+B+\chi $$

$$ 2\oplus_1 2=5 $$

![Addition](figures/operations_R04/addition_en.png)

[SVG](figures/operations_R04/addition_en.svg)

### Subtraction

$$ A-B-\chi $$

$$ 5\ominus_1 2=2 $$

![Subtraction](figures/operations_R04/subtraction_en.png)

[SVG](figures/operations_R04/subtraction_en.svg)

### Dynamic multiplication

$$ (A+\chi)(B+\chi)-\chi $$

$$ 2\otimes_1 2=8 $$

![Dynamic multiplication](figures/operations_R04/multiplication_en.png)

[SVG](figures/operations_R04/multiplication_en.svg)

### Conditional division

$$ \frac{A+\chi}{B+\chi}-\chi $$

$$ 3\oslash_1 2=1/3 $$

![Conditional division](figures/operations_R04/division_en.png)

[SVG](figures/operations_R04/division_en.svg)

Division is singular when $B+\chi=0$, marked ×. At $\chi=1$, coordinate 0 is the multiplicative identity and −1 is the additive zero. This transported arithmetic does not invert the actual additive zero. The panels show A,B = −1…5 for χ = −1, 1, 2; the CSV additionally includes χ = 0 and the wider range A,B = −2…10.

[CSV — exact operations](figures/operations_R04/exact_operations.csv)

## ONL-SORT — Source-based ordering

Original finite sorting contract: $J_t(p)=(p(t),p'(t),p''(t)/2)$. For equal visible values A=(0,2,0), B=(0,−1,3), t=0, the derivative key orders B before A. Original record identities are retained. Complete ties preserve input order. Singleton classes need no further key evaluations.

![ONL-SORT](figures/operations_R04/sorting_trace_en.png)

![ONL-SORT stages](figures/operations_R04/sorting_stages_en.png)

The 72 archived benchmark scenarios contain 224,256 records and 857,992 active key evaluations. Eager full-key evaluation uses 1,345,536 calls; the cached comparator also uses 857,992. No mismatches in 4,665 small correctness tests and 72 performance cases. This is not proof of universal speed superiority.

[CSV — sorting stages](figures/operations_R04/sorting_stages.csv) · [SVG — trace](figures/operations_R04/sorting_trace_en.svg) · [SVG — stages](figures/operations_R04/sorting_stages_en.svg) · [Original benchmark](experiments/10_ONL_SORT/original/benchmark.csv) · [Original implementation](experiments/10_ONL_SORT/original/onl_sort.py)

