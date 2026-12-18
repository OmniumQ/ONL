# Arithmetic and thirteen operation tables

[Original complete operation tables](../../experiments/operation_tables/ONL_13_Matematiksel_Tablo_TR.md) · [CSV and code](../../experiments/operation_tables/) · [English table translation](operation_tables_full.md)

The elementary arithmetic candidate uses S(n)=n+h; example contexts are classical h=0, ONL h=ε, OMNL h=2ε, OONL h=−ε, ONNL+ h=ε².
| Example | Classical | ONL | OMNL | OONL | ONNL+ |
|---|---|---|---|---|---|
| S(1)+S(2) | 3 | 3+2ε | 3+4ε | 3−2ε | 3+2ε² |
| S(2)−S(1) | 1 | 1 | 1 | 1 | 1 |
| S(2)·S(3) | 6 | 6+5ε+ε² | 6+10ε+4ε² | 6−5ε+ε² | 6+5ε²+ε⁴ |
| S(1)/S(0) | undefined | 1+1/ε | 1+1/(2ε) | 1−1/ε | 1+1/ε² |

These illustrate the archived rational candidate; h values are not fixed definitions of the layers. General candidate operations are (a+h)+(b+h), (a+h)−(b+h), (a+h)(b+h), (a+h)/(b+h); resulting source identities and contexts are retained separately.

| Topic | Archival CSV |
|---|---|
| Powers | 01_us.csv |
| Roots | 02_kok.csv |
| Logarithms | 03_log.csv |
| Modular arithmetic | 04_mod.csv |
| Equality/equivalence | 05_esitlik.csv |
| Comparison/order | 06_siralama.csv |
| Infinity | 07_sonsuz.csv |
| NULL/NaN | 08_null_nan.csv |
| Logic | 09_mantik.csv, 09b_mantik_tam_dogruluk.csv |
| Sets | 10_kumeler.csv |
| Differentiation/integration | 11_turev_integral.csv |
| Geometric transformations | 12_geometri.csv |
| Cross-source transformations | 13_donusum.csv |

Full tables contain 87 example rows, 435 comparison cells and 159 additional checks. Equivalent classical symbolic computation matches these results. The development focus is retaining source context across operations, specifying independent algebraic laws, and testing new problems.
