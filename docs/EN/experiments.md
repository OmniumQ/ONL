# Experiments — archive and recent results

Accessible historical versions are listed in the [archive index](../../archive/manifest.csv). Earlier model names and prototypes remain historical records; the current family is ONL, OMNL, OONL, ONNL+. The archive preserves prior code and data across experiments 1–20: computation, physics, sorting, geometry, number representation, source sets, logic and operators. Use source ZIP names and member entries to identify each scope. Historical UST-related records may occur; the separate UST programme was not reopened.

## Experiment 21 — 18 December 2026
| Revision | Research | Recorded result |
|---|---|---|
| R01 | Real USGS records; source-centred time, distance, scale, counting, encoding | 8 records; absolute FP32 time max error 37 s, source and classical centred FP32 0 s; 24 coordinate/depth values recovered exactly; time encoding 64→40 B; AES-GCM 92→68 B |
| R02 | Preserve rational source expression before projection | 30 selected operations, 28 symbolic results; 22 of 23 IEEE NaN cases computed with prior source context, 18 finite including zero and 4 infinite; 242 monomial checks |
| R03 | Typed source division and transformation | 35/35 source recovery; 16 source ratios, 5 context-free formal objects; ε_B=λ ε_A^r |
| R04 | Source arithmetic, sets, logic, 32 operators | 144 states; 120 context-supported, 24 formal; 11 observable classes; 144/144 recovered using trace and codebook; 74,226 selected checks (512+96+720+8384+62208+2306) |

R01 local coordinates and delta coding match equivalent classical computation. Distance improvement concerns numerical rounding of published coordinates, not physical positional accuracy. AES-GCM uses the same cipher; the encoded input shrinks. R02 shows how preserving expressions retains source information in boundary cases. R03 separates formal and numerical outcomes. R04 unifies operators and recovery on a finite candidate carrier; check counts are not counts of independent theorems. Its quantum tests are simulations rather than physical device measurements. GPU, energy and cost measurements are future benchmarks.

[Source code and data](../../experiments/21/). Each revision's README_TR.txt, run.py, results.json and available CSVs preserve the original record. Python dependencies are given in the original readme. Experiment 21 is closed; no new experiments were run for this compilation.

## Financial mathematics
Original reports using real monthly market data for 2019–2023 and earlier comparative problems are in [experiments](../../experiments/). They preserve original calculations, charts and data references. Portfolio and risk calculations are research benchmarks, not investment advice.

## Latest stage
[Thirteen operation tables](operation_tables.md) provide a prototype for explicitly comparing contexts and layers. Precise, independently checkable problems are a priority for academic collaboration.
