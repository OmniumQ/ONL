# Deney 1 R10 — bagimsiz kuplaj denetimi
Python 3, numpy, scipy, mpmath. Run `python test.py`.
No UST numerical constants used. All inputs are dimensionless test parameters, not measured Q-C coupling data.
- barrier.csv: 21 asymmetric rectangular barrier cases (Vb=1, Vc=0.5), flux-normalized exact transmission, WKB, stable log formula, 100-digit reference.
- three_level.csv: 9 resonant three-state Hamiltonians, fixed sqrt(gQ^2+gC^2)=1; eigensolver and matrix exponential comparison. C is a state label in common Q-time evolution, not a strictly timeless auxiliary field.
- matching.csv: 16 rank-one tree-level Wilson coefficient matrices, M=1, independent inputs mu and g; actual covariant matching uses dimensionful mu,g,M with mass dimension 1 and R,phi^2 with dimension 2.
- loop.csv: 36 finite subtracted Euclidean scalar bubble quadratures, m=1; local kinetic derivative approximation tested. A renormalization condition can change local coefficients; the full momentum dependence is not removed by one local counterterm. This is not full SM or quantum gravity.
- trace.csv: 7 fixed-energy-density monoenergetic isotropic classical gas cases, trace suppression; anomaly excluded.
Total 89 rows. No actual dark sector, cosmological cycle or unique physical coupling is determined. Nonminimal metric mixing can generate a propagating scalar even for an algebraic variation at fixed metric. No full stability test or 500-item rerun.
