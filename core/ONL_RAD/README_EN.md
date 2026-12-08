# ONL-RAD — Rank-adaptive dynamics

$$Y=USV^\dagger,\quad \dot Y=F(t,Y),\quad N=(I-UU^\dagger)F(I-VV^\dagger).$$
$$e_{k+1}\le e^{Lh}e_k+\eta_k+\delta_k.$$

Assumes Lipschitz flow, local error and truncation error. Normal defect suggests rank enrichment. For factored $F=LR^T$, compute normal defect with two small factors and QR/SVD; $O(nrk+nk^2+k^3)$. R2: 492 records; 120 infinite-dimensional, 108 nonlinear chart, 60 stiff, 144 midpoint, 48 tensor, 12 factored. RAD lower error in 32/48 matched groups; 16 similar. Dense RK4+SVD has lower median error/time. n=512,k=6 about 180x kernel speedup in one run, not end-to-end. $u_j=j^{-p}(1-e^{-j^2t})$, tail $\le N^{1/2-p}/\sqrt{2p-1}$, $p>1/2$; general coupled infinite-dimensional case open.

## Original sources, code and records

- [research/2026-12-08/original/ONL_RAD_R1/README.md](../../research/2026-12-08/original/ONL_RAD_R1/README.md)
- [research/2026-12-08/original/ONL_RAD_R2/README.md](../../research/2026-12-08/original/ONL_RAD_R2/README.md)
- [research/2026-12-08/original/ONL_RAD_R2/defect.csv](../../research/2026-12-08/original/ONL_RAD_R2/defect.csv)

Archived research results; no new experiment performed.
