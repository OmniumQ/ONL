# ONL — Omnium Number Line

**Niyazi ÖCAL — Independent Researcher / Bağımsız Araştırmacı**  
Ankara, Türkiye · 8 December / Aralık 2026

**Research and development ongoing / Araştırma ve geliştirme devam ediyor.**

[English](#english) · [Türkçe](#türkçe) · [Architecture / Mimari](#architecture--mimari) · [Examples / Örnekler](#examples--örnekler) · [Experiments / Deneyler](#experiments--deneyler) · [Repository / Depo](#repository--depo)

![ONL-UCM](figures/ucm/01_architecture_en.png)

## English

### What is ONL?

ONL is an independent mathematical research programme, not a completed universal theory. It models number systems, directional internal states, geometry and computational resources through a single-centre adaptive source architecture. $\Omega_0$ is the Source Number reference; $-0$ and $+0$ are internal directional states of that same centre. The source is a typed, extensible family of admissible structures, not free unlimited computation.

### Two foundational motivations

1. **Division by zero.** The programming error initiated a long investigation of zero, direction, source identity and retained mathematical information. ONL offers a source-level solution mechanism: retain the complete source representation and its conditions, rather than replacing the object by a scalar zero. The archived ONL-QD models calculate quotients of invertible operators whose expectations are both zero; ONL-LAW-001 defines a separate source-identity operation, including $0\oslash_{\chi_{id}}0=0$. Context-transported arithmetic also permits division by a displayed zero when it is not the additive zero of that algebra. These are precisely scoped solutions from the ONL perspective, not a claim that the actual zero of a field or the zero operator has an inverse.
2. **Exploring the structure behind physical reality.** Imagine opening reality like a zipper and seeing the structure behind it. What new questions, problems and mathematical or physical relationships would arise? Could our present computational tools address them? ONL seeks to contribute to physics and mathematics by investigating these questions with current scientific methods. This thought experiment motivates research, not an assertion of a discovered hidden physical structure.

### Why ONL works — within its tested models

Existing number systems and algebras are retained; ONL-AS selects admissible resources and representations according to the state, conditions, target and error budget. ONL-NULL retains source components even at zero projection; ONL-SR retains complementary information; ONL-QD evaluates operators rather than dividing scalar expectations. ONL-SIM distinguishes indexing, origin, ordinal and quantity. ONL-SORT refines equal-prefix classes without computing unnecessary source keys. ONL-RAD adapts the representation rank. These mechanisms address representation, indexing, computation, optimisation, stability, precision, information recovery and conditional resource costs. Their performance and scope are documented rather than assumed.

ONL uses existing problems in their own disciplines as research inputs. Reverse engineering of equations, algorithms and assumptions produces positive and negative outputs. ONL-UCM-P and ONL-UCM-N feed both into the ongoing programme. The objective is to improve and extend established scientific paradigms, not invalidate them.

## Türkçe

### ONL nedir?

ONL, tamamlanmış evrensel bir teori değil, bağımsız bir matematiksel araştırma programıdır. Sayı sistemlerini, yönlü içsel durumları, geometriyi ve hesaplama kaynaklarını tek merkezli adaptif kaynak mimarisinde ele alır. $\Omega_0$ Kaynak Sayı referansıdır; $-0$ ve $+0$ aynı merkezin içsel yön durumlarıdır. Kaynak, izinli yapıların türlendirilmiş ve genişletilebilir ailesidir; ücretsiz sınırsız hesaplama değildir.

### İki kurucu motivasyon

1. **Sıfıra bölünme problemi.** Programlamadaki sıfıra bölünme hatası, sıfırın, yönün, kaynak özdeşliğinin ve matematiksel bilginin araştırılmasına yol açtı. ONL bakışıyla çözüm mekanizması, nesneyi skaler sıfıra indirgemek yerine bütün kaynak temsili ve koşullarını korumaktır. Kayıtlı ONL-QD modellerinde beklentileri sıfır olan terslenebilir operatörlerin bölümü hesaplanır. ONL-LAW-001, $0\oslash_{\chi_{id}}0=0$ dahil ayrı kaynak özdeşliği işlemini tanımlar. Taşınmış aritmetikte de gösterilen sıfır, ilgili cebirin toplamsal sıfırı değilse bölen olabilir. Bunlar ONL bakışıyla sınırları belirlenmiş çözüm mekanizmalarıdır; gerçek cisim sıfırının veya sıfır operatörünün terslendiği iddiası değildir.
2. **Fiziksel gerçekliğin arkasındaki yapıyı araştırmak.** Hayal edin, gerçekliğimizi bir fermuar gibi açabilsek ve arkasındaki yapıyı görebilsek karşımıza hangi yeni sorular, problemler ve matematiksel ya da fiziksel ilişkiler çıkardı? Günümüzün hesaplama araçlarıyla bu merakımızı giderebilir miydik? ONL, mevcut bilimsel yöntemlerle bu soruların araştırılmasına, matematiğe ve fiziğe katkı sağlamaya çalışır. Bu düşünce deneyi bir araştırma motivasyonudur; keşfedilmiş gizli fiziksel yapı iddiası değildir.

### ONL neden işe yarıyor? — Sınanmış modeller kapsamında

Mevcut sayı sistemleri ve cebirler korunur; ONL-AS koşul, durum, hedef ve hata bütçesine göre izinli kaynakları seçer. ONL-NULL sıfır izdüşümde de kaynak bileşenlerini, ONL-SR tamamlayıcı bilgiyi korur. ONL-QD skaler beklentilerin bölümü yerine operatör bölümünü hesaplar. ONL-SIM indeks, sıra, miktar ve başlangıcı ayrıştırır. ONL-SORT eşit ön ek sınıflarını rafine ederek gereksiz anahtar hesaplarını önler. ONL-RAD temsil rankını uyarlamayı araştırır. Böylece hesaplama, optimizasyon, indeksleme, kararlılık, hassasiyet, kaynak maliyeti, bilgi korunumu ve geri kazanımı için koşullu mekanizmalar geliştirilir.

ONL mevcut problemleri kendi bilimsel alanları içerisinde ele alır; denklemler, algoritmalar ve varsayımlar üzerinde tersine mühendislik uygular. Olumlu ve olumsuz çıktılar ONL-UCM-P ve ONL-UCM-N üzerinden kurucu araştırmaya geri beslenir. Amaç mevcut paradigmaları geçersiz kılmak değil, daha ileri bir seviyeye taşımaya katkıda bulunmaktır.

## Architecture / Mimari

![ONL-UCM TR](figures/ucm/01_architecture_tr.png)

| Component / Bileşen | Türkçe | English |
|---|---|---|
| SOURCE-NUMBER | [Kaynak Sayı](core/SOURCE_NUMBER/README_TR.md) | [Source Number](core/SOURCE_NUMBER/README_EN.md) |
| ONL-LAW-001 | [Kurucu işlem yasası](core/ONL_LAW_001/README_TR.md) | [Foundational operation law](core/ONL_LAW_001/README_EN.md) |
| ONL-AR | [Aritmetik](core/ONL_AR/README_TR.md) | [Arithmetic](core/ONL_AR/README_EN.md) |
| ONL-NULL | [Kaynak durumları](core/ONL_NULL/README_TR.md) | [Source states](core/ONL_NULL/README_EN.md) |
| ONL-MT | [Dinamik çarpım](core/ONL_MT/README_TR.md) | [Dynamic multiplication](core/ONL_MT/README_EN.md) |
| ONL-SR | [Bilgi geri kazanımı](core/ONL_SR/README_TR.md) | [Source recovery](core/ONL_SR/README_EN.md) |
| ONL-QD | [Kuantumsal bölüm](core/ONL_QD/README_TR.md) | [Quantum division](core/ONL_QD/README_EN.md) |
| ONL-SIM | [Kaynak indeksleme](core/ONL_SIM/README_TR.md) | [Source indexing](core/ONL_SIM/README_EN.md) |
| ONL-AS | [Adaptif kaynak](core/ONL_AS/README_TR.md) | [Adaptive sources](core/ONL_AS/README_EN.md) |
| ONL-RAD | [Dinamik rank](core/ONL_RAD/README_TR.md) | [Dynamic rank](core/ONL_RAD/README_EN.md) |
| ONL-SORT | [Kaynak sıralaması](algorithms/ONL_SORT/README_TR.md) | [Source sorting](algorithms/ONL_SORT/README_EN.md) |

[ONL-UCM TR](ONL_UCM/README_TR.md) · [ONL-UCM EN](ONL_UCM/README_EN.md) · [ONL-UCM-P](ONL_UCM/ONL_UCM_P.md) · [ONL-UCM-N](ONL_UCM/ONL_UCM_N.md) · [Dynamic feedback / Dinamik geri besleme](ONL_UCM/DYNAMIC_FEEDBACK.md)

## Examples / Örnekler

$$A=a+bE,\quad B=c+dE,\quad E^2=\tau I.$$
$$A\pm B=(a\pm c)+(b\pm d)E$$
$$AB=(ac+\tau bd)+(ad+bc)E$$
$$AB^{-1}=\frac{(ac-\tau bd)+(bc-ad)E}{c^2-\tau d^2},\quad c^2-\tau d^2\ne0.$$

For $A=6+2E,B=3+E,\tau=1$: sum $9+3E$, difference $3+E$, product $20+12E$, quotient $2$. / Toplam, fark, çarpım ve bölüm örneği.

[ONL arithmetic tables 0–10 / ONL dört işlem tabloları](core/ONL_AR/TABLES_TR_EN.md)

| ONL-MT | ONL-AR |
|---|---|
| ![Multiplication](figures/ucm/03_multiplication_en.png) | ![Division](figures/ucm/04_division_en.png) |

Transported context χ=1: $2\otimes_1 2=8$; additive zero −1, unit 0. / Taşınmış koşul χ=1: toplamsal sıfır −1, birim 0. The source-identity rule is distinct from inverse division. / Kaynak özdeşliği ayrı işlemdir.

### ONL-NULL / ONL-SR / ONL-QD

| NULL | SR |
|---|---|
| ![NULL](figures/ucm/05_null_en.png) | ![Recovery](figures/ucm/06_recovery_en.png) |

$$\langle A\rangle=\langle B\rangle=0,\qquad \langle AB^{-1}\rangle=L(2\alpha-1).$$

![QD](figures/ucm/07_quantum_division_en.png)

![QFT](figures/ucm/08_qft_en.png)

636 exact quantum state examples and 48 free-field lattice scenarios; full interacting QFT and physical QPU tests are not claimed. / 636 kesin kuantum durum örneği ve 48 serbest alan örgüsü senaryosu; tam etkileşimli QFT veya fiziksel QPU testi iddiası yok.

### ONL-SIM / ONL-SORT

![SIM](figures/ucm/09_indexing_en.png)

![SORT](figures/ucm/10_sort_refinement_en.png)

![SORT activity](figures/ucm/11_sort_activity_en.png)

The earlier scalar-only order could not distinguish equal-projection sources. Full source keys and adaptive refinement close this limitation for the specified finite ordering contract. 4665 small tests and 72 performance scenarios, zero mismatches. 36.234% fewer key evaluations than eager full-key evaluation; the lazy comparator achieves the same count. No universal speed advantage. / Önceki skaler sıra eşit izdüşümlü kaynakları ayıramıyordu. Tam kaynak anahtarı ve adaptif rafine etme, belirli sonlu sıralama sözleşmesinde bu eksikliği giderir. 4665 küçük test, 72 performans senaryosu, sıfır uyuşmazlık. Tam anahtar hesabına göre %36,234 daha az çağrı; lazy comparator aynı sayıya ulaşır. Evrensel hız üstünlüğü iddiası yok.

### ONL-AS / ONL-RAD

| AS | RAD |
|---|---|
| ![AS](figures/ucm/12_adaptive_en.png) | ![RAD](figures/ucm/13_rank_en.png) |

![Defect](figures/ucm/14_defect_en.png)

R2: 492 records; 32 of 48 matched groups have lower RAD error than the tested midpoint BUG implementation, while dense RK4+SVD has better median error and time. / R2: 492 kayıt; test edilen midpoint BUG uygulamasına karşı 48 grubun 32'sinde daha düşük RAD hatası, ancak yoğun RK4+SVD medyan hata ve sürede daha iyi.

## Computational scope / Hesaplama kapsamı

**Linear, nonlinear, combined linear–nonlinear; Euclidean, non-Euclidean, projective and differential geometry; classical, quantum and hybrid computation.** / **Lineer, nonlineer, birleşik; Öklidyen, Öklidyen olmayan, projektif ve diferansiyel geometri; klasik, kuantum ve hibrit hesaplama.**

[44 original computational forms / Özgün 44 hesaplama biçimi](ONL_UCM/COMPUTATIONAL_METHODS.md) · [Full geometry scope / Geometri kapsamı](ONL_UCM/GEOMETRY.md) · [Foundations / Kurucu matematik](core/FOUNDATIONS_TR.md) · [Proofs / İspatlar](theorems/PROOFS_TR.md)

## Dimensional atlas / Boyut atlası

![Source centre](figures/ucm/02_source_en.png)

![Original dimensional atlas](figures/readme/onl_dimensional_atlas.png)

| 1D | 2D | 3D |
|---|---|---|
| ![1D](figures/readme/onl_1d.png) | ![2D](figures/readme/onl_2d.png) | ![3D](figures/readme/onl_3d.png) |
| **4D** | **5D** | **∞D** |
| ![4D](figures/readme/onl_4d.png) | ![5D](figures/readme/onl_5d.png) | ![∞D](figures/readme/onl_infinite.png) |

Original ONL monograph atlas retained. Higher-dimensional images are projections, and infinite-dimensional images are finite-mode illustrations. / Özgün ONL monografi atlası korundu. Yüksek boyutlar izdüşüm, sonsuz boyut sonlu mod gösterimidir.

## Experiments / Deneyler

| Deney / Experiment | Alan / Field | English | Türkçe | Status |
|---|---|---|---|---|
| [01_GR_QFT](experiments/01_GR_QFT/README.md) | GR–QFT | Conditional EFT models; no full unification | Koşullu EFT modelleri; tam birleşim yok | Closed / Kapalı |
| [02_ONL_AS](experiments/02_ONL_AS/README.md) | ONL-AS | Source algebra and error certificates | Kaynak cebiri ve hata sertifikaları | Closed / Kapalı |
| [03_P_NP](experiments/03_P_NP/README.md) | P–NP | Conditional algorithms and R10 source recovery; no P–NP solution | Koşullu algoritmalar ve R10 kaynak geri kazanımı; P–NP çözümü yok | Closed / Kapalı |
| [04_Langlands](experiments/04_Langlands/README.md) | Langlands | Finite spectral and deformation models | Sonlu spektral ve deformasyon modelleri | Closed / Kapalı |
| [05_Riemann](experiments/05_Riemann/README.md) | Riemann | Finite checks; no proof of RH | Sonlu kontroller; RH ispatı yok | Closed / Kapalı |
| [06_Hilbert16](experiments/06_Hilbert16/README.md) | Hilbert 16 | Restricted limit-cycle models | Kısıtlı limit çevrim modelleri | Closed / Kapalı |
| [07_Navier_Stokes](experiments/07_Navier_Stokes/README.md) | Navier–Stokes | Finite-time conditional residual bounds | Sonlu süreli koşullu artık sınırları | Closed / Kapalı |
| [08_Source_Element](experiments/08_Source_Element/README.md) | SE / E₀ | Candidate quantum models, physical existence unverified | Aday kuantum modelleri, fiziksel varlık doğrulanmadı | Closed / Kapalı |
| [09_ONL_S_NULL](experiments/09_ONL_S_NULL/README.md) | ONL-S / NULL | Geometric and spectral models | Geometrik ve spektral modeller | Closed / Kapalı |
| [10_ONL_SORT](experiments/10_ONL_SORT/README.md) | ONL-SORT | Exact source ordering; conditional performance | Tam kaynak sıralaması; koşullu performans | Closed / Kapalı |
| [10_RAD](experiments/10_RAD/README.md) | ONL-RAD | Adaptive rank and normal defect; R1–R2 | Adaptif rank ve normal kusur; R1–R2 | Closed / Kapalı |

Historical duplicate experiment number 10 is retained. All current experiment phases are closed, including UST and historical QEC; independent ONL research remains open. / Tarihsel 10 numarası tekrarı korundu. UST ve tarihsel QEC dahil kapalı deneyler yeniden açılmadı; ONL ana araştırması açık.

## Research methodology / Araştırma metodolojisi

![Feedback](figures/ucm/15_feedback_tr.png)

Analytical proofs, symbolic and exact arithmetic, numerical validation, source-aware reverse engineering, conditional optimisation and counterexamples. / Analitik ispat, sembolik ve kesin aritmetik, sayısal denetim, kaynak temelli tersine mühendislik, koşullu optimizasyon ve karşı örnekler. Tools recorded in previous research include Python, NumPy, SciPy, SymPy, Mathematica, MATLAB and Google Colab; specific reproducibility commands are in each original report. / Kullanılan araç ve komutların özgün kayıtları ilgili raporlardadır.

## Repository / Depo

- [Current status / Güncel durum](STATUS.md)
- [Change log / Değişiklik kaydı](CHANGELOG.md)
- [Original README supplied on 8 Dec / Yüklenen eski README](research_logs/2026-12-08/README%2810%29.md)
- [Historical repository README / Tarihsel depo README](historical/repository_2026-12-07/README.md)
- [Original 7 Dec record / 7 Aralık özgün kayıt](research/2026-12-07/GUNCEL_KAYIT/01_GUNCEL_ARASTIRMA_KAYDI_TR.md)
- [Recent original packages / Son özgün paketler](research/2026-12-08/original/)
- [New bilingual figures / İki dilli yeni görseller](figures/ucm/README.md)
- [Source archive reconstruction / Özgün arşiv birleştirme](archives/split/README.md)
- [Session record / Görüşme kaydı](research_logs/2026-12-08/ONL_GITHUB_RELEASE_R03.md)
- [CITATION.cff](CITATION.cff) · [NOTICE.md](NOTICE.md) · [MANIFEST.csv](MANIFEST.csv)

**Research and development ongoing / Araştırma ve geliştirme devam ediyor.**
