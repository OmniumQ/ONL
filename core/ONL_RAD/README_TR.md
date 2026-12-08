# ONL-RAD — Dinamik rank

$$Y=USV^\dagger,\quad \dot Y=F(t,Y),\quad N=(I-UU^\dagger)F(I-VV^\dagger).$$
$$e_{k+1}\le e^{Lh}e_k+\eta_k+\delta_k.$$

Lipschitz akış, yerel hata ve kesme hatası varsayılır. Normal kusur rank genişletme adayıdır. Faktörlü $F=LR^T$ için normal kusur iki küçük faktör ve QR/SVD ile hesaplanır; $O(nrk+nk^2+k^3)$. R2: 492 kayıt; 120 sonsuz boyut, 108 nonlinear chart, 60 stiff, 144 midpoint, 48 tensör, 12 faktör. 32/48 eşleşmede RAD daha düşük hata; 16 benzer. Yoğun RK4+SVD medyan hata/süre daha iyi. n=512,k=6 yaklaşık 180 kat çekirdek hızlanması tek koşu; uçtan uca değil. $u_j=j^{-p}(1-e^{-j^2t})$, kuyruk $\le N^{1/2-p}/\sqrt{2p-1}$, $p>1/2$; genel kuplajlı sonsuz boyut açık.

## Özgün kaynaklar, kod ve kayıtlar

- [research/2026-12-08/original/ONL_RAD_R1/README.md](../../research/2026-12-08/original/ONL_RAD_R1/README.md)
- [research/2026-12-08/original/ONL_RAD_R2/README.md](../../research/2026-12-08/original/ONL_RAD_R2/README.md)
- [research/2026-12-08/original/ONL_RAD_R2/defect.csv](../../research/2026-12-08/original/ONL_RAD_R2/defect.csv)

Kayıtlı araştırma sonuçları; yeni deney yapılmadı.
