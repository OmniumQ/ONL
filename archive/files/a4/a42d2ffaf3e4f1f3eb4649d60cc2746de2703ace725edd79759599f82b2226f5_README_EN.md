# ONL-SORT — Source sorting

$$J_t(p)=(p(t),p'(t),p''(t)/2),\quad H=J_t(p)J_t(q)+J_t(q)^2.$$

Full key $(J,H,G_E,G_L,T,v,Q,i)$: jet, source product, Euclidean/Lorentz squared norms, topology, lattice coordinate, Pauli expectations, original index. Earlier limitation: scalar-only keys cannot distinguish equal-projection sources. ONL-SORT refines equal-prefix groups by the next source component; singleton groups need no further keys. Induction: each stage produces ordered equal-prefix classes. Example $(0,2,0)$ and $(0,-1,3)$ at t=0: both visible values 0; second record precedes first. 4665 small tests, 72 performance cases, 224256 records, zero ordering mismatches. Key calls 1345536 → 857992 (36.234% reduction); lazy comparator reaches the same count. Median ratios 1.20 and 1.55; slower for scalar-only target. Fixed dimension/key count and expected O(1) hashing: O(n log n), O(n) extra space; no general lower-bound breakthrough. R6 reversible network uses precomputed classical ranks, no actual QPU.

## Original sources, code and records

- [experiments/10_ONL_SORT/original/README.md](../../experiments/10_ONL_SORT/original/README.md)
- [experiments/10_ONL_SORT/original/onl_sort.py](../../experiments/10_ONL_SORT/original/onl_sort.py)
- [experiments/10_ONL_SORT/original/benchmark.csv](../../experiments/10_ONL_SORT/original/benchmark.csv)

Archived research results; no new experiment performed.


## ONL-SORT — Source-based ordering

Original finite sorting contract: $J_t(p)=(p(t),p'(t),p''(t)/2)$. For equal visible values A=(0,2,0), B=(0,−1,3), t=0, the derivative key orders B before A. Original record identities are retained. Complete ties preserve input order. Singleton classes need no further key evaluations.

![ONL-SORT](../../figures/operations_R04/sorting_trace_en.png)

![ONL-SORT stages](../../figures/operations_R04/sorting_stages_en.png)

The 72 archived benchmark scenarios contain 224,256 records and 857,992 active key evaluations. Eager full-key evaluation uses 1,345,536 calls; the cached comparator also uses 857,992. No mismatches in 4,665 small correctness tests and 72 performance cases. This is not proof of universal speed superiority.

[CSV — sorting stages](../../figures/operations_R04/sorting_stages.csv) · [SVG — trace](../../figures/operations_R04/sorting_trace_en.svg) · [SVG — stages](../../figures/operations_R04/sorting_stages_en.svg) · [Original benchmark](../../experiments/10_ONL_SORT/original/benchmark.csv) · [Original implementation](../../experiments/10_ONL_SORT/original/onl_sort.py)

