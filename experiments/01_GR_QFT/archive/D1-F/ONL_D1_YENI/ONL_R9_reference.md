# ONL Deney 2 R9 — Matematiksel temeller

UST ve ONL-AS algoritma optimizasyonu kapsam dışıdır. Bu revizyon, önceki tek geometrik merkez ilkesine uyumlu bir aday matematiksel model kurar. Geometrik taban X=R^d veya gerçek ayrılabilir Hilbert uzayı; içsel kompleks Hilbert uzayı E bağımsız seçilir. Aşağıdaki yapılar zorunlu olarak önceki ONL tanımından çıkmaz; bu revizyonun açık model seçimleridir. 500 eski başlık yeniden hesaplanmadı.

## 1. Aksiyomlar ve tutarlılık modeli
Tek kaynak, yön ayrımı, içsel çoğulluk ve süperpozisyon, klasik projeksiyon, cebirsel kapalılık, koşullu ters, sonlu/sonsuz boyut, tamlık, dinamik yön, koşula bağlı yapı, normalize ölçü, operatör tanım bölgeleri, üniter korunum, projeksiyon ayrımı, dönüşüm uyumu ve klasik tutarlılık. Aksiyomların birbirinden bağımsızlığı ispatlanmamıştır. Sabit kaynaklı sonlu örnek ve dinamik sınırlı operatörlü model birlikte tutarlılık örnekleri sağlar.

## 2. Kaynak cebiri
R(E)=K⊕E, K=R veya C (E aynı cisim üzerinde Banach/Hilbert uzayı). (a,u)+(b,v)=(a+b,u+v); (a,u)(b,v)=(ab,av+bu). Birim (1,0); sıfır (0,0); (a,u)^-1=(1/a,-u/a^2) sadece a≠0. Bölüm (a/b,u/b-av/b^2). İdeal I=0⊕E, I²=0. Augmentasyon s(a,u)=a; kesit i(a)=(a,0). s∘i=id. Norm |a|+||u|| tam ve altçarpımsaldır. Hilbert normu eşdeğer fakat genelde altçarpımsal değildir. E≠0 ise cisim veya integral bölge değildir. Her x=(a,u) için analitik fonksiyon f(x)=(f(a),f'(a)u) yakınsak fonksiyonel kalkülüsle; bu birinci mertebe jet cebiridir. Yönlü sıfırlar sıfır lifinde temsil edilir; e_- ve e_+ ayrı etiket veya bağımsız vektör olabilir; geometrik antipodun negatif genliği ile fiziksel kuantum ışınını karıştırmamak gerekir. Bu bilinen trivial square-zero extension yapısıdır. https://leanprover-community.github.io/mathlib_docs/algebra/triv_sq_zero_ext.html

## 3. Kaynak operatörleri
Geometrik çökertme beta(r,u)=ru; cebirsel s:R(E)→K; kuantum kaynak projektörü P:H→E (H=H_ext⊕E), Q=I-P. Bunlar farklı tiplerde dönüşümlerdir. Hareketli P normda C^1, H bounded norm-sürekli self-adjoint ise R=Q(H-iℏ Pdot)P; K=-(R+R*) minimal operatör normlu düzeltmedir. Kato taşıması Kgeo=iℏ[Pdot,P]. Q(H-Kgeo)P=R. Bütün P(t) sabit rankta; rank değişimi ayrı kesim olayı olarak ele alınır.

## 4. Geometri
X=R^d, merkez 0. Yönleri saklayan yardımcı radial blow-up [0,∞)×S^{d-1}; beta(r,u)=ru, tüm r=0 sınırı fiziksel/geometrik tek noktaya çöker. Bu yardımcı uzay X ile homeomorfik değildir. r>0 metrik dr²+r²g_S, hacim r^(d-1) dr dσ. Metrik r=0 üzerinde dejenere; blow-up üzerinde başka düzgün Riemann metriği seçilebilir. X=ℓ² norm topolojisinde yerel kompakt değildir; bir noktalı Hausdorff kompaktlaştırma kullanılmaz. Hilbert manifold geometrisi ve yön küresi geçerlidir. Sonlu d'de bir noktalı kompaktlaştırma S^d, reel projektif kompaktlaştırma RP^d farklı yapılardır (d=1 istisna). Kaynak merkezindeki ek E kuantum uzayı taban geometrisiyle özdeş değildir.

## 5. Tensör ve dış cebir
E⊗_2 F Hilbert tensör çarpımı, simetrik/antisimetrik izdüşümler; u∧v=(u⊗v-v⊗u)/sqrt(2), norm²=||u||²||v||²-|<u,v>|². Sonlu d için dim Λ^k E=C(d,k), toplam 2^d. Sonsuz boyutta Hilbert tamamlamalı Λ^k ve Fock doğrudan toplamı; geometrik d ile içsel dim E ayrı. Square-zero ürün ile tensör/dış ürün aynı işlem değildir.

## 6. Lie teorisi
SO(d), U(E) ve Lie cebirleri so(d), u(E); [A,B]=AB-BA, Jacobi. Sonlu d: dim SO(d)=d(d-1)/2, dim U(d)=d². U(E) sonsuz boyutta operatör normuyla Banach Lie grubu, bounded anti-self-adjoint Lie cebiri. Kaynak cebirinin scalar-preserving bounded algebra automorphisms GL(E), Hilbert metrik koruyanlar U(E). Cebir birim grubu K^××(E,+) izomorfizmi (a,u)→(a,u/a). Dinamik açılar zaman sıralı üstel; sabit H şartı olmadan e^{-i∫H} formülü genel geçerli değildir.

## 7. Simplektik ve projektif
T*R^d kanonik omega=sum dq_i∧dp_i; oblique lineer koordinat dönüşümü diag(M,M^{-T}) simplektik. Hilbert faz uzayında omega=2 Im <u,v> (iç çarpım ikinci argümanda lineer). Projektif E ışınları, FS mesafe arccos |<u,v>|, Kähler geometrisi. Geometrik ±u ile kuantum ışını ±z aynı şey değildir. https://arxiv.org/abs/gr-qc/9706069

## 8. Ölçü
Sonlu boyutta μ=(1-w)ν+wδ_0, ν normalize edilmiş Borel olasılık (örnek Gaussian), 0≤w≤1; merkezde ayrıca E üzerinde yoğunluk operatörü ρ. Born kuralı Tr(ρ P_i). Yönlerin klasik ölçüsü ve kuantum genlikleri ayrı yapılardır. Sonsuz boyutlu kürede tam ortogonal-invariant olasılık yok (koordinat ikinci momentleri eşit olup toplam 1 olamaz). ℓ² üzerinde trace-class Gaussian örneği x_j=2^{-j/2}Z_j, j≥1; E||x||²=1, a.s. ℓ². Lebesgue ölçüsünün sonsuz boyutlu eşdeğeri varsayılmaz.

## 9. Operatör cebiri
T(a,u)=[[a,0],[u,a I_E]] on K⊕E, faithful multiplicative representation. Bu commutative algebra *-kapalı değildir. Komütatif C*-cebirde nonzero nilpotent olamaz, dolayısıyla R(E) ile C*-gözlenebilirleri ayrı tutulur. Kompleks E için C*(T(R(E)))=K(C⊕E)+C I (sonsuz boyut), sonlu E için M_{d+1}(C); rank-one matrix units via T(0,e_i) and adjoints. Strong closure B(C⊕E). Fiziksel Hilbert ayrışımında marked vN algebra {P}'=B(PH)⊕B(QH); E_P(A)=PAP+QAQ conditional expectation. Full B(H) and marked block algebra are distinct.

## 10. Değişmeli olmayan geometri ve birleşik önerme
Sonlu spektral üçlü (C^{m+1},C^{m+1},D), diagonal representation and star coupling D=[[0,g*],[g,0]], all g_i≠0. L(f)=||[D,diag f]||=(Σ|g_i|²|f_i-f_0|²)^1/2 for real f. d(0,i)=1/|g_i| and d(i,j)=sqrt(|g_i|^-2+|g_j|^-2). If all leaf values must coincide, two-sector algebra yields aggregate distance d_*=1/||g||, not the distance to each individual leaf. Evolution with Hamiltonian D from e0 yields p_out=sin²(||g||t/ℏ). The metric is an internal operator metric; if D is energy its units are inverse energy, not physical spatial distance. Known related graph spectral distances: https://doi.org/10.1088/0305-4470/35/3/319 and https://arxiv.org/abs/2105.09056.

General bounded H(t) norm-continuous, norm-C¹ P(t), both sectors nonzero. D_eff=H-iℏ[Pdot,P] is self-adjoint. On two-point algebra aP+bQ, commutator norm=|a-b| ||R||, R=Q D_eff P. Two characters spectral distance d_t=1/||R|| (∞ when R=0). For initial normalized ψ in ran P(0), p=||Qψ||²; p'=2 Re< Qψ, (-i/ℏ)R Pψ> (using Qdot and Schr eq; sign convention equivalent). Thus |p'|≤2||R|| sqrt(p(1-p))/ℏ. Integrating angle (or applying regularization at endpoints) gives arcsin sqrt(p(T))≤min(π/2,∫ ||R||dt/ℏ). Hence p(T)≤sin²(min(π/2,∫dt/(ℏ d_t))). Sharp constant: stationary two-level offdiagonal H, or moving frame with H(t)=iℏ Udot U*+U gσ_x U*, P(t)=U P0 U*. This is an ONL-specific formulation combining standard spectral metric and subspace leakage; priority/novelty not established. It does not give an interacting physical QFT.

## 11. Kategori
Objects E complex Banach spaces (Hilbert objects subcategory), arrows bounded linear maps. Functor F(E)=C⊕E, F(T)(a,u)=(a,Tu). Id/composition preserved, full and faithful to split augmented square-zero Banach algebras with scalar-preserving bounded algebra maps; proof: such map preserves kernel and scalar part, hence unique T. Conversely every split square-zero Banach algebra over C is continuously isomorphic to this extension with appropriate equivalent norm. Thus equivalence with this specified algebra category, not all algebras. For Hilbert-compatible transformations choose unitary maps preserving designated projection and operators. Infinite spectral triples with full domain conditions, interacting QFT and general nonlinear stochastic evolution are still open. 

## Reproduction
Python 3, NumPy, SciPy; `OPENBLAS_NUM_THREADS=1 python run.py`. Seed 20261206. `checks.csv` all tolerances (exact rational 336 tests; others numerical), `star_metric.csv` and `leakage.csv` star models, `dynamic_metric_bounds.csv` moving projector examples, `summary.json` counts. Numerical identities checked for d=2,3,4,5,8,16,32 and special infinite-series truncations N≤256; angular rates up to 1e12 normalized. All 868 checks pass. Not 868 independent theorems; no exhaustive testing over infinite dimensions. No claim of literature novelty or of completion of entire branches of mathematics.
