# ONL mathematical solver — 13 comparative operation tables

18 December 2026 | Niyazi Öcal | AI-assisted example calculations

Common source centre Ω₀. Classical h=0; ONL h=ε; OMNL h=2ε; OONL h=−ε; ONNL+ h=ε². S(n)=n+h, 0<ε<1/10. These are selected finite sample contexts rather than general definitions of each model. Based on the R02/R03 rational-function candidate and R04 source sets and evidence logic. Equivalent classical symbolic computations match the results. Exact algebraic zero, directional source zero, formal division and NaN/NULL are separate types. This table work was explicitly requested; closed experiments were not reopened.

## 01. Powers

a+h carrier; the exponent is a fixed classical integer. 0^0 requires a separate mathematical policy.

| Operation | Classical | ONL | OMNL | OONL | ONNL+ |
|---|---|---|---|---|---|
| 2^2 | 4 | ε^2 + 4*ε + 4 | 4*ε^2 + 8*ε + 4 | ε^2 - 4*ε + 4 | ε^4 + 4*ε^2 + 4 |
| 2^3 | 8 | ε^3 + 6*ε^2 + 12*ε + 8 | 8*ε^3 + 24*ε^2 + 24*ε + 8 | -ε^3 + 6*ε^2 - 12*ε + 8 | ε^6 + 6*ε^4 + 12*ε^2 + 8 |
| 0^2 | 0 | ε^2 | 4*ε^2 | ε^2 | ε^4 |
| 0^3 | 0 | ε^3 | 8*ε^3 | -ε^3 | ε^6 |
| 1^(-1) | 1 | 1/(ε + 1) | 1/(2*ε + 1) | 1/(1 - ε) | 1/(ε^2 + 1) |
| 0^(-1) | undefined | 1/ε | 1/(2*ε) | -1/ε | ε^(-2) |
| 0^0 | indeterminate (mathematical policy) | 1 | 1 | 1 | 1 |

## 02. Roots

Positive, sufficiently small ε (<1/2); real roots and explicitly selected principal complex root.

| Operation | Classical | ONL | OMNL | OONL | ONNL+ |
|---|---|---|---|---|---|
| sqrt(0) | 0 | sqrt(ε) | sqrt(2)*sqrt(ε) | undefined over reals; separate complex branch | ε |
| sqrt(1) | 1 | sqrt(ε + 1) | sqrt(2*ε + 1) | sqrt(1 - ε) | sqrt(ε^2 + 1) |
| sqrt(4) | 2 | sqrt(ε + 4) | sqrt(2*ε + 4) | sqrt(4 - ε) | sqrt(ε^2 + 4) |
| cbrt(0) | 0 | ε^(1/3) | 2^(1/3)*ε^(1/3) | -ε^(1/3) | ε^(2/3) |
| cbrt(8) | 2 | (ε + 8)^(1/3) | (2*ε + 8)^(1/3) | (8 - ε)^(1/3) | (ε^2 + 8)^(1/3) |
| sqrt(-1) | undefined over reals; separate complex branch | undefined over reals; separate complex branch | undefined over reals; separate complex branch | undefined over reals; separate complex branch | undefined over reals; separate complex branch |
| sqrt(0), principal complex branch | 0 | sqrt(ε) | sqrt(2)*sqrt(ε) | I*sqrt(ε) | ε |
| sqrt(-1), principal complex branch | I | I*sqrt(1 - ε) | I*sqrt(1 - 2*ε) | I*sqrt(ε + 1) | I*sqrt(1 - ε^2) |

## 03. Logarithms

Real natural log or base 2/10; principal complex argument Arg∈(-π,π] is also selected. Log(0) is undefined; the classical limit row denotes the right-hand limit of ln(t) as t→0+.

| Operation | Classical | ONL | OMNL | OONL | ONNL+ |
|---|---|---|---|---|---|
| ln(0) | undefined over reals | log(ε) | log(2*ε) | undefined over reals | log(ε^2) |
| ln(1) | 0 | log(ε + 1) | log(2*ε + 1) | log(1 - ε) | log(ε^2 + 1) |
| ln(2) | log(2) | log(ε + 2) | log(2*ε + 2) | log(2 - ε) | log(ε^2 + 2) |
| log2(8) | 3 | log(ε + 8)/log(2) | log(2*ε + 8)/log(2) | log(8 - ε)/log(2) | log(ε^2 + 8)/log(2) |
| log10(100) | 2 | log(ε + 100)/log(10) | log(2*ε + 100)/log(10) | log(100 - ε)/log(10) | log(ε^2 + 100)/log(10) |
| ln(-1) | undefined over reals | undefined over reals | undefined over reals | undefined over reals | undefined over reals |
| Log(0), principal complex value | undefined | log(ε) | log(2*ε) | log(ε) + I*pi | log(ε^2) |
| Log(-1), principal complex value | I*pi | log(1 - ε) + I*pi | log(1 - 2*ε) + I*pi | log(ε + 1) + I*pi | log(1 - ε^2) + I*pi |
| lim ln(S(0)) | -∞ | -∞ | -∞ | undefined over reals | -∞ |

## 04. Modular arithmetic

Classical integer modulus and local real remainder candidate: a-b floor(a/b), b>0. a=n+h, b=m+h; last row uses a specified common source scale.

| Operation | Classical | ONL | OMNL | OONL | ONNL+ |
|---|---|---|---|---|---|
| 5 mod 2 | 1 | 1 - ε | 1 - 2*ε | ε + 1 | 1 - ε^2 |
| 7 mod 3 | 1 | 1 - ε | 1 - 2*ε | ε + 1 | 1 - ε^2 |
| 4 mod 2 | 0 | 2 | 2 | ε | 2 |
| -3 mod 2 | 1 | 3*ε + 1 | 6*ε + 1 | 1 - 3*ε | 3*ε^2 + 1 |
| 0 mod 2 | 0 | ε | 2*ε | 2 - 2*ε | ε^2 |
| 5h mod 2h | positive divisor required | ε | 2*ε | positive divisor required | ε^2 |

## 05. Equality and equivalence

Cells: exact expression equality / numeric limit equality. Different context identities additionally require explicit alignment.

| Operation | Classical | ONL | OMNL | OONL | ONNL+ |
|---|---|---|---|---|---|
| S(0) vs -S(0) | equal / equal | different / equal | different / equal | different / equal | different / equal |
| S(1) vs 1 | equal / equal | different / equal | different / equal | different / equal | different / equal |
| S(1) vs S(1) | equal / equal | equal / equal | equal / equal | equal / equal | equal / equal |
| S(1) vs S(2) | different / different | different / different | different / different | different / different | different / different |
| S(1)+S(0) vs S(1) | equal / equal | different / equal | different / equal | different / equal | different / equal |

## 06. Comparison and order

Real source germ order for sufficiently small positive ε; geometric, partial and conditional order require separate policies.

| Operation | Classical | ONL | OMNL | OONL | ONNL+ |
|---|---|---|---|---|---|
| S(0) ? 0 | = | > | > | < | > |
| S(1) ? 1 | = | > | > | < | > |
| S(1) ? S(2) | < | < | < | < | < |
| S(0) ? -S(0) | = | > | > | < | > |
| S(2)+S(0) ? S(2) | = | > | > | < | > |

## 07. Infinity operations

I=1/h; in the OONL example I tends to negative infinity. Classical column uses IEEE +∞ and 0; source columns compute with expressions before projection.

| Operation | Classical | ONL | OMNL | OONL | ONNL+ |
|---|---|---|---|---|---|
| I+7 | +∞ | 7 + 1/ε | 7 + 1/(2*ε) | 7 - 1/ε | 7 + ε^(-2) |
| I*(-2) | -∞ | -2/ε | -1/ε | 2/ε | -2/ε^2 |
| I*h (classical h=0) | NaN | 1 | 1 | 1 | 1 |
| I*h^2 | NaN | ε | 2*ε | -ε | ε^2 |
| I/I | NaN | 1 | 1 | 1 | 1 |
| (I+7)-I | NaN | 7 | 7 | 7 | 7 |
| 1/I | 0 | ε | 2*ε | -ε | ε^2 |

## 08. NULL and NaN source states

Proposed typed transition policy: NULL and NaN are distinct. Recovery uses external evidence or a retained source.

| Operation | Classical | ONL | OMNL | OONL | ONNL+ |
|---|---|---|---|---|---|
| NULL+7 | NULL: outside IEEE scope | ABSENT (missing data) | ABSENT (missing data) | ABSENT (missing data) | ABSENT (missing data) |
| NaN+7 | NaN | INVALID (no expression) | INVALID (no expression) | INVALID (no expression) | INVALID (no expression) |
| exact 0/0 (no context) | NaN | FORMAL (no source condition) | FORMAL (no source condition) | FORMAL (no source condition) | FORMAL (no source condition) |
| recovery of raw NaN alone | NaN: no expression | INVALID: no source trace | INVALID: no source trace | INVALID: no source trace | INVALID: no source trace |
| h/h with retained trace | NaN (projection first) | 1 (retained source expression) | 1 (retained source expression) | 1 (retained source expression) | 1 (retained source expression) |
| verified S(7) supplied for NULL | external context required | PRESENT: ε + 7 (with external evidence) | PRESENT: 2*ε + 7 (with external evidence) | PRESENT: 7 - ε (with external evidence) | PRESENT: ε^2 + 7 (with external evidence) |

## 09. Logical operators

Two independent evidence types as in R04: support=nonzero source lift, objection=negative lift or order>1 (example selection policy). J is archived residual implication; classical material implication applies only in the Boolean subdomain. In the classical column, A=(nonzero source lift exists) is false; D/Y denote Boolean true/false; Ç has no Boolean equivalent.

| Operation | Classical | ONL | OMNL | OONL | ONNL+ |
|---|---|---|---|---|---|
| A: source acceptance | False | D: support | D: support | Ç: both | Ç: both |
| NOT A | True | Y: objection | Y: objection | Ç: both | Ç: both |
| A AND Ç | Ç: no Boolean equivalent | Ç: both | Ç: both | Ç: both | Ç: both |
| A OR Y | False | D: support | D: support | Ç: both | Ç: both |
| A J D | True | D: support | D: support | D: support | D: support |
| A J Y | True | Y: objection | Y: objection | B: no evidence | B: no evidence |

## 10. Set theory

Archived SET rules in a fixed context. A={h,1+h}, B={-h,1+h}; universe U=A∪B; ±0 project to the same visible value.

| Operation | Classical | ONL | OMNL | OONL | ONNL+ |
|---|---|---|---|---|---|
| A ∪ B | {0, 1} | {-ε, ε, ε + 1} | {-2*ε, 2*ε, 2*ε + 1} | {-ε, 1 - ε, ε} | {-ε^2, ε^2, ε^2 + 1} |
| A ∩ B | {0, 1} | {ε + 1} | {2*ε + 1} | {1 - ε} | {ε^2 + 1} |
| A \ B | ∅ | {ε} | {2*ε} | {-ε} | {ε^2} |
| A △ B | ∅ | {-ε, ε} | {-2*ε, 2*ε} | {-ε, ε} | {-ε^2, ε^2} |
| U \ A | ∅ | {-ε} | {-2*ε} | {ε} | {-ε^2} |
| π(A) ∩ π(B) | {0, 1} | {0, 1} | {0, 1} | {0, 1} | {0, 1} |
| \|A\| | 2 | 2 | 2 | 2 | 2 |
| \|P(A)\| | 4 | 4 | 4 | 4 | 4 |
| \|A×B\| | 4 | 4 | 4 | 4 | 4 |

## 11. Derivatives and integrals

In first four rows h is fixed; last two include source variation ε=x via the chain rule. Polynomials in the dynamic example extend to [0,1]; local sign order is not inferred from that extension. Candidate calculation using standard symbolic analysis.

| Operation | Classical | ONL | OMNL | OONL | ONNL+ |
|---|---|---|---|---|---|
| d(S(x)^2)/dx | 2*x | 2*ε + 2*x | 4*ε + 2*x | -2*ε + 2*x | 2*ε^2 + 2*x |
| d²(S(x)^2)/dx² | 2 | 2 | 2 | 2 | 2 |
| ∫ S(x)^2 dx | x^3/3 + C | ε^2*x + ε*x^2 + x^3/3 + C | 4*ε^2*x + 2*ε*x^2 + x^3/3 + C | ε^2*x - ε*x^2 + x^3/3 + C | ε^4*x + ε^2*x^2 + x^3/3 + C |
| ∫[0,1] S(x)^2 dx | 1/3 | ε^2 + ε + 1/3 | 4*ε^2 + 2*ε + 1/3 | ε^2 - ε + 1/3 | ε^4 + ε^2 + 1/3 |
| dynamic h(x): d(S(x)^2)/dx | 2*x | 8*x | 18*x | 0 | 4*x^3 + 6*x^2 + 2*x |
| dynamic h(x): ∫[0,1] S(x)^2 dx | 1/3 | 4/3 | 3 | 0 | 31/30 |

## 12. Geometric transformations

Example direction vectors: classical/ONL 1D, upper OMNL 2D, OONL sample 3D, ONNL+ sample 4D. These are sample dimensions. Rotations use the standard Euclidean candidate.

| Operation | Classical | ONL | OMNL | OONL | ONNL+ |
|---|---|---|---|---|---|
| direction v | (1) | (1) | (0, 1) | (1, 1, 1) | (1, 1, 1, 1) |
| scale 2v | (2) | (2) | (0, 2) | (2, 2, 2) | (2, 2, 2, 2) |
| reflection -v | (-1) | (-1) | (0, -1) | (-1, -1, -1) | (-1, -1, -1, -1) |
| norm \|\|v\|\| | 1 | 1 | 1 | sqrt(3) | 2 |
| 90° rotation in first plane | 1D: planar rotation undefined | 1D: planar rotation undefined | (-1, 0) | (-1, 1, 1) | (-1, 1, 1, 1) |
| local source h v | (0) | (ε) | (0, 2*ε) | (-ε, -ε, -ε) | (ε^2, ε^2, ε^2, ε^2) |
| squared fraction of first two components | 1 | 1 | 1 | 2/3 | 1/2 |

## 13. Cross-source transformations

R03: ε_B=λ ε_A^r; λ>0, r positive integer. r=1 is invertible; r>1 lacks a general inverse within rational functions. Common Ω₀ is preserved.

| Operation | Classical | ONL | OMNL | OONL | ONNL+ |
|---|---|---|---|---|---|
| h, λ=2 | 0 | 2*ε | 4*ε | -2*ε | 4*ε^2 |
| h, λ=3 r=2 | 0 | 3*ε^2 | 6*ε^2 | -3*ε^2 | 9*ε^4 |
| h, λ=2 then λ=1/2 | 0 | ε | 2*ε | -ε | ε^2 |
| S(1), λ=2 | 1 | 2*ε + 1 | 4*ε + 1 | 1 - 2*ε | 4*ε^2 + 1 |
| 7/h, λ=2 | undefined | 7/(2*ε) | 7/(4*ε) | -7/(2*ε) | 7/(4*ε^2) |
| T(7/h)T(h) | undefined | 7 | 7 | 7 | 7 |

## Appendix: full four-state logic table

| A | B | AND | OR | J |
|---|---|---|---|---|
| B: no evidence | B: no evidence | B: no evidence | B: no evidence | D: support |
| B: no evidence | D: support | B: no evidence | D: support | D: support |
| B: no evidence | Y: objection | Y: objection | B: no evidence | Ç: both |
| B: no evidence | Ç: both | Y: objection | D: support | Ç: both |
| D: support | B: no evidence | B: no evidence | D: support | B: no evidence |
| D: support | D: support | D: support | D: support | D: support |
| D: support | Y: objection | Y: objection | D: support | Y: objection |
| D: support | Ç: both | Ç: both | D: support | Ç: both |
| Y: objection | B: no evidence | Y: objection | B: no evidence | D: support |
| Y: objection | D: support | Y: objection | D: support | D: support |
| Y: objection | Y: objection | Y: objection | Y: objection | D: support |
| Y: objection | Ç: both | Y: objection | Ç: both | D: support |
| Ç: both | B: no evidence | Y: objection | D: support | B: no evidence |
| Ç: both | D: support | Ç: both | D: support | D: support |
| Ç: both | Y: objection | Y: objection | Ç: both | B: no evidence |
| Ç: both | Ç: both | Ç: both | Ç: both | D: support |

Additional algebraic/inference checks: 159 passed.

These synthetic examples document the selected context, transformation, root, logarithm, modular remainder and special-state policies. They provide a reproducible basis for developing general source algebra, geometry and algorithmic comparisons.
