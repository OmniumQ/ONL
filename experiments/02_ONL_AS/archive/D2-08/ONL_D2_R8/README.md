# ONL-AS R8 — Algoritma katalog deneyi

UST kapsam dışı. Tek geometrik kaynak sabit; yerel referanslar ve aktif modlar hesaplama nesneleri. 101 liste kalemi (slash ile birleştirilmiş varyantlar ayrı kalem sayılmadı). Temsilî testler formal doğruluk veya özgünlük ispatı değildir.

## Reproduction
Python 3.13; dependencies numpy scipy pandas networkx sympy scikit-learn cryptography argon2-cffi xgboost lightgbm, system libcrypt (bcrypt). Run from directory:
```
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 python run.py
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 python extra.py
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 python adaptive.py
```
Random seed fixed for synthetic workloads; cryptographic key generation uses system randomness. Runtimes hardware- and run-dependent; timings exclude input generation but include online sorting selector and conversion for TimSort. `run.py` first version had one Fibonacci Search boundary test failure, fixed before final run. Final logs/tables report corrected version. No exhaustive input coverage. Some checks compare invariants rather than independent complete algorithms.

## File map
- inventory_final.csv: 101 original list items, direct / partial / baseline distinctions. `direct` means a representative ONL-style coordinate/source transformation, not a novel algorithm. `baseline` means standard algorithm alone. `partial` means only part of the named algorithm or variant, not complete protocol validation.
- all_catalog_tests.csv: 1051 catalog cases. `tests.csv` and `extra_tests.csv` are component tables. No duplicate counting.
- adaptive_tests.csv: FFT source selection, 1-NN exact screening, combined discrete Hilbert model. FFT permits complex reconstruction; real-valued output with conjugate symmetry would need paired mode selection. FFT includes full transform; no claim of faster FFT kernel. 1-NN includes duplicate work and does not count orthogonal transform cost, not a speedup. Coupled discrete Hilbert tests use R7 model; no continuum integration error claim.
- portfolio_optimum.csv: 80 offline DP vs exhaustive (3 states, 5 stages). sorting_benchmark.csv: 36 online selection cases. portfolio_summary.json: offline model with assumed 0.1 ms per method switch; not measured actual switching time. Timing based on 3-repeat median for individual candidates and single online measurement; no independent test distribution or statistical confidence intervals.
- method_checks.csv: 81 reference, angle, integral, projection and infinite tail checks. Complementary coupled tests provide linear/nonlinear deterministic/stochastic evolution. The methods were applied at the collection level, not Cartesian product of all ONL methods with each algorithm.
- monte_carlo.csv: 20 control-variate samples, integrand x^2 on [0,1]; standard control variate, no novelty.

## Limitations
Full Paxos/Raft/PBFT implementations, network adversarial fault injection and general Chandy-Lamport verification not done (quorum/trace only). Ukkonen suffix tree not implemented; Boyer-Moore bad-character variant; suffix array comparison-sort implementation. LZ77 indirect via DEFLATE, LZ78 direct. DES / 3DES only 3DES. Diffie-Hellman toy algebra, not security. ACO partial example, outcome equality not general invariant. SGD/Adam permutation not general rotation invariance. bcrypt uses libcrypt and test-only salt/cost; AES CTR example fixed test key/IV, NEVER deploy these settings. MD5 and DES/3DES legacy/insecure for modern security uses. No change to crypto primitives. ML uses synthetic training data and agreement checks, not generalization benchmark. TimSort is Python sorted; NumPy stable may internally use different implementation; timing not a universal claim. Original 500 math/GR/QFT items not rerun in R8. No claim of quantum computing or physical microscopic speed.

## Portfolio recurrence
D_t(j)=c_t(j)+min_i[D_{t-1}(i)+gamma*1(i!=j)]. For gamma>=0 this equals c_t(j)+min(D_{t-1}(j),min_i D_{t-1}(i)+gamma). Thus uniform transition cost admits O(Tm) cost-only dynamic programming and O(Tm) backpointer space. Implemented reference uses O(Tm^2) matrix recurrence, not optimized linear version. Offline future costs known; no online optimality claim. Standard dynamic programming / metrical task systems.
