# ONL — English

[Main English text](README.md#english) · [Detailed ONL-UCM English architecture](ONL_UCM/README_EN.md)


### What is ONL?

ONL is an independent mathematical research programme, not a completed universal theory. It models number systems, directional internal states, geometry and computational resources through a single-centre adaptive source architecture. $\Omega_0$ is the Source Number reference; $-0$ and $+0$ are internal directional states of that same centre. The source is a typed, extensible family of admissible structures, not free unlimited computation.

### Two foundational motivations

1. **Division by zero.** The programming error initiated a long investigation of zero, direction, source identity and retained mathematical information. ONL offers a source-level solution mechanism: retain the complete source representation and its conditions, rather than replacing the object by a scalar zero. The archived ONL-QD models calculate quotients of invertible operators whose expectations are both zero; ONL-LAW-001 defines a separate source-identity operation, including $0\oslash_{\chi_{id}}0=0$. Context-transported arithmetic also permits division by a displayed zero when it is not the additive zero of that algebra. These are precisely scoped solutions from the ONL perspective, not a claim that the actual zero of a field or the zero operator has an inverse.
2. **Exploring the structure behind physical reality.** Imagine opening reality like a zipper and seeing the structure behind it. What new questions, problems and mathematical or physical relationships would arise? Could our present computational tools address them? ONL seeks to contribute to physics and mathematics by investigating these questions with current scientific methods. This thought experiment motivates research, not an assertion of a discovered hidden physical structure.

### Why ONL works — within its tested models

Existing number systems and algebras are retained; ONL-AS selects admissible resources and representations according to the state, conditions, target and error budget. ONL-NULL retains source components even at zero projection; ONL-SR retains complementary information; ONL-QD evaluates operators rather than dividing scalar expectations. ONL-SIM distinguishes indexing, origin, ordinal and quantity. ONL-SORT refines equal-prefix classes without computing unnecessary source keys. ONL-RAD adapts the representation rank. These mechanisms address representation, indexing, computation, optimisation, stability, precision, information recovery and conditional resource costs. Their performance and scope are documented rather than assumed.

ONL uses existing problems in their own disciplines as research inputs. Reverse engineering of equations, algorithms and assumptions produces positive and negative outputs. ONL-UCM-P and ONL-UCM-N feed both into the ongoing programme. The objective is to improve and extend established scientific paradigms, not invalidate them.


![ONL](figures/ucm/ONL_number_line_TR_EN.png)
![Architecture](figures/ucm/01_architecture_en.png)

[Examples](README.md#examples--örnekler) · [Experiments](README.md#experiments--deneyler)


## Omnium zero — research hypothesis (R03)

In ONL, a displayed `0` need not always represent the actual additive zero of an algebra. Under specified conditions it may represent an **Omnium zero**, with retained internal source state. This is a research hypothesis, not a new axiom or mandatory notation change. Existing arithmetic and operation laws remain in force.

$$N\ne 0_{\mathcal A},\qquad \pi_\chi(N)=0_K.$$

$\Omega_0$ is the single source centre; $-0,+0$ are directional internal states of that centre. $0_K$ is scalar zero and $0_{\mathcal A}$ is additive zero. Distinguish the source state from its projection. The ONL-LAW-001 identity regime $0\oslash_{\chi_{id}}0=0$, the ONL-AR invertible NULL example $E^2=2I,N=3E,6I/N=E$, ONL-QD zero-expectation operator division and ONL-SR complementary recovery are distinct mechanisms. These examples do not establish a multiplicative inverse of actual additive zero. This hypothesis does not reopen archived experiments.

[Technical note / Teknik not](core/ONL_NULL/OMNIUM_ZERO_EN.md)

![Omnium zero](figures/ucm/16_omnium_zero_en.png)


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

