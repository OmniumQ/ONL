# Deney 4 — ONL / Langlands (KAPALI)

**Sonuç:** Tanımlı sonlu spektral ve cebirsel modellerde olumlu, genel karşılıklılık ve otomorfiklik bakımından kısmi. Kapalı; yeniden araştırma yok.

## Problem ve kaynak modeli

Genel Langlands programı Galois ve otomorfik temsiller arasındaki karşılıklılık ve funktöriyel geçişi araştırır. $GL_2/\mathbb Q$ iyi indirgemeli asal $p$ için $a_p(E)=p+1-\#E(\mathbb F_p)$, Frobenius polinomu $X^2-a_p X+p$, modüler özform $T_p f=a_p(f) f$. Bilinen modülerlik altında izler eşleşir. ONL, yerel kaynakların ayırıcı altkümesini seçmeyi amaçlar. Sonlu veri eşleştirmesi genel otomorfik temsil varlığını ispatlamaz.

## L01 — Minimum spektral kaynak teoremi (T)

$\mathbb Q$-özdeğerli, ortak özbazı $f_1,\dots,f_d$ olan Hecke operatörleri. $S$ her özform çiftini en az bir özdeğerle ayırsın. $A_S=\sum_{p\in S}w_pT_p$. Her çift için çakışma rasyonel ağırlık uzayında gerçek bir hiperdüzlemdir; sonlu birleşim bütün rasyonel uzayı kaplamaz. Ayrı $\lambda_i$ elde edilir. Lagrange projektörü $\Pi_j=\prod_{k\ne j}(A_S-\lambda_k I)/(\lambda_j-\lambda_k)$ ortak özbazda $j$'yi seçer. Her $T_q=\sum_j a_q(f_j)\Pi_j$. Böylece $\mathbb Q[A_S]=\mathbb Q[T_p:p\text{ aday operatör ailesi}]$ (aynı kısıtlı uzay ve rasyonel özdeğerler). Katsayılar bilinmelidir; bilinmeyen aritmetik veriyi tek asal sihirli biçimde üretmez. Minimum ayırıcı kaynak seti sonlu ağırlıklı set cover olarak çözülebilir; genel polinomsallık iddiası yoktur.

Önceki konuşmadaki 210.a/b/d/e tablosu `reported_hecke.csv` (R). Ham LMFDB katsayı dosyası/önceki betik bulunmadı; tabloyu orijinal sohbet kaydı olarak koruyoruz. $p=19$ dört farklı değer verir; $p=29$ da ayırıcı. $c(p)=p$ ve tablo adayları için $\{19\}$ minimumdur: 19'dan küçük tek kaynaklar ayırıcı değil, en küçük iki asalın toplamı 24. $A=T_{19}$, $T_{11}=A^2/8-A/2-4I$, $T_{17}=-A^3/16+A^2/4+2A-6I$. Bunlar yalnız bu tabloya kısıtlı operatör eşitlikleridir.

İkinci kayıt: $E:y^2+y=x^3-x^2-10x-20$, $f(q)=q\prod_{n\ge1}(1-q^n)^2(1-q^{11n})^2$. Önceki 14 asalın iz eşitliği `reported_modularity.csv` içinde. Bu bilinen örnek; genel modülerlik ispatı değil.

## L02 — Koşullu deformasyon eşdeğerliği (T)

$\mathcal O$ tam DVR, uniformizer $\varpi$, artık cismi $k$. Yerel Noether $\mathcal O$-cebirleri $R,\mathbb T$, yerel yapı haritaları, örten $\varphi:R\to\mathbb T$, $\mathbb T$ düz $\mathcal O$-modül, $R/\varpi R$ sonlu $k$-boyutlu. $I=\ker\varphi$. $0\to I\to R\to\mathbb T\to0$ tensör $k$ ile $\operatorname{Tor}_1^{\mathcal O}(\mathbb T,k)=0$ nedeniyle soldan da tamdır. $\Delta=\dim_k R/\varpi R-\dim_k\mathbb T/\varpi\mathbb T=\dim_k I/\varpi I$. $\Delta=0\implies I=\varpi I$; $I$ Noether halkada sonlu üretilmiş ve $\varpi$ maksimal idealde, Nakayama ile $I=0$. Ters yön izomorfizmden. Bu eşdeğerlik **verilen örten harita** için geçerli, koşulları genel Galois/Hecke sisteminde sağlanmış saymaz.

Yüksek mertebe modeli $\bigoplus_{j=0}^m\operatorname{Sym}^j(E)$, kesilmiş çarpım. Oyuncak $R=\mathbb Z_5[[x,y]]/(x^3,y^2)$, $\mathbb T=R/(xy)$. Monom bazları $R:\{1,x,y,x^2,xy,x^2y\}$, $\mathbb T:\{1,x,y,x^2\}$; ikisi de serbest $\mathbb Z_5$-modül. Fark 2, çekirdek ideal $(xy)$; ilk mertebe aynı, ikinci/üçüncü farklı. Bu gerçek bir Galois deformasyon halkası ve Hecke cebiri hesaplaması değil.

Kaynak operatörü $\mathcal D^L_{\Omega_0}(R,\mathbb T,\varphi)\mapsto(\Delta,S_{\rm fark})$, hesaplanabilir sonlu sunumda sertifika. Taylor–Wiles'ın gerçek aritmetik koşullarının yerine geçmez. Arka plan: LMFDB https://www.lmfdb.org/EllipticCurve/Q/ ve https://www.lmfdb.org/ModularForm/GL2/Q/holomorphic/ ; Wiles, Modular elliptic curves and Fermat's Last Theorem, Ann. Math. 141 (1995); Taylor–Wiles, Ring-theoretic properties of certain Hecke algebras, Ann. Math. 141 (1995). Önceki atıf kimlikleri kalıcı URL olmadığından doğrudan kopyalanmadı.
