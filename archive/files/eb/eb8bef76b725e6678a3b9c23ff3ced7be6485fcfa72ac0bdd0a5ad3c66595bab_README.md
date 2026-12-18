# ONL Deney 2 — R5
Tek merkezli Hilbert uzayı için boyutsuz matematiksel deney. UST sabitleri yoktur.

## Analitik yapı
H_d = L²(R^d) ⊕ K_d, K_d=L²(S^{d-1}), d>=2. Tek geometrik merkez orijin, K_d içsel lif. A=-Δ+|x|², C=1-Δ_S/(d-1). B Y_lm = g/(l+1) times normalized radial ground oscillator mode r^l exp(-r²/2) Y_lm. B bounded (norm |g|). H=[A,B;B*,C] self-adjoint on D(A)⊕D(C), positive for |g|<sqrt(d); remaining radial excitations unaffected. Blocks eigenvalues computed via stable correction formula. K is infinite-dimensional even for finite d. This is a nonlocal, smooth finite-width coupling, not a point interaction or an established physical theory. All quantities dimensionless.

Common center star model: ℓ²(N;C^6) with j=0,... and one central mode plus four representative finite geometry channels and one abstract infinite-mode channel. Diagonal energies j+1 and 2j+d for d=2,3,4,5,6 (6 only labels a surrogate, not a geometric infinity). Coupling g*w_d*(1+0.2 sin(t+d-1))/(j+1), normalized weights from (1,.8,.6,.4,.2), g=.5. H(t) self-adjoint with common domain, lower bound 1-.6=.4. This is a mode model, not full coupled PDE across dimensions. Truncation uses independent invariant blocks: initial central geometric coefficients sqrt(1-r²) r^j yield exact tail norm r^N, unchanged by block-norm-preserving evolution. No renormalization of truncated states.

Dynamic calculation: componentwise saturating nonlinearity lambda |z|² z/(1+|z|²), lambda=.7, diagonal Stratonovich phase noise with one shared Brownian motion. Midpoint linear exponential with symmetric phase splitting, deterministic reference DOP853, stochastic reference same Brownian path 512 steps (not exact). N=12, 32 paths, seed 20261206. Tail r^12=.068719476736 for r=.8; errors in dynamics.csv are time errors of truncated model, not full infinite-state error. All parameters illustrative. Checks count individual tolerances, not research topics or proofs of novelty. Historical 500-topic inventory copied for reference only, not rerun.

## Reproduce
Python 3, numpy, scipy. `OPENBLAS_NUM_THREADS=1 python run.py`. The script regenerates results and raw stochastic inputs. Standard numerical methods are used, no demonstrated advantage against optimized baselines.

## References
Kato review https://link.springer.com/article/10.1007/s13373-018-0118-0
Rigged Hilbert spaces https://www.mdpi.com/2227-7390/11/1/195
Fock spaces https://encyclopediaofmath.org/wiki/Fock_space
