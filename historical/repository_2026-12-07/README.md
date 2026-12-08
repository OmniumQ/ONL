# Omnium Number Line (ONL)

**Niyazi ÖCAL — Bilgisayar Programcısı ve Bağımsız Araştırmacı**  
Ankara, Türkiye · 7 Aralık 2026 · Arşiv sürümü 2026.12.07

**ONL is an ongoing research programme. Experiments 1–4 are closed; independent ONL mathematics remains active.**

![ONL source architecture](figures/01_source_architecture.png)

ONL (Omnium Sayı Doğrusu), mevcut matematiği koruyarak sayıların türünü, yönünü, içsel durumunu, geometrisini ve hesaplama için gereken etkin kaynakları birlikte modelleyen araştırma çerçevesidir. Tek geometrik merkez $\Omega_0$ ve bu merkezin yönlü içsel durumları $-0,+0$ kullanılır. Kaynak Sayısı, izinli sayı/cebir sistemlerinin sınırsız türlendirilmiş kaynağıdır; sonsuz bir doğal sayı veya maliyetsiz bir hesaplama oracle'ı değildir.

**Hedef:** Bir matematiksel hesaplamada gerekli kaynakları dinamik olarak seçmek, matematiksel bilgiyi ve doğruluğu korumak, belirtilen maliyet modeli altında kaynak kullanımını optimize etmek.

$$
\mathcal D_{\Omega_0}:(\Psi,\mathcal P,g,\nabla,\varepsilon;F,\mathcal C,T,\mathcal A)\longmapsto S^*.
$$

Ek argümanlar dinamik, maliyet, zaman ufku ve kabul edilebilir çözüm ailesini açık kılar; bunlar önceki kısa gösterimde örtüktür. Evrensel polinomsal seçim iddiası yoktur.

## Başlangıç / Start here

| Bölüm | İçerik |
|---|---|
| [Kurucu matematik](core/FOUNDATIONS_TR.md) | Tanım, aksiyom, cebir, geometri, hesaplama biçimleri |
| [15 teorem ve ispat](theorems/PROOFS_TR.md) | Son konuşmadaki sonuçların koşulları, ispatlar ve sınırlar |
| [Önceki teknik monografi](docs/ONL_Teknik_Monografi_TR.pdf) | 70 sayfalık tarihsel kaynak; eski ispatlar ve görsel atlas |
| [Yayınlar](docs/publications/) | İlk Türkçe/İngilizce PDF ve LaTeX metinleri |
| [Güncel durum](STATUS.md) | Son gelinen nokta ve kapanışlar |
| [Araştırma kayıtları](research/) | X1, X2/R1–R8/U1/FINAL ve birleşik 7 Aralık hesapları |
| [Grafikler](figures/README.md) | Arşiv verilerinden ve formüllerden üretilmiş PNG/SVG görseller |
| [Kaynak manifesti](archives/README.md) | 1.218 kayıt, 557 benzersiz içerik, SHA-256, geri yükleme |

## Dört kapalı deney

| Deney | Konu | Bilimsel değerlendirme |
|---|---|---|
| [1](experiments/01_GR_QFT/) | GR–QFT | Koşullu EFT ve temsilî hesaplar; fiziksel birleşim ispatlanmadı. |
| [2](experiments/02_ONL_AS/) | Bağımsız ONL matematiği / ONL-AS | Koşullu matematiksel kazanımlar; genel üstünlük yok. |
| [3](experiments/03_P_NP/) | Hesaplama karmaşıklığı / P–NP | Koşullu algoritmalar ve engeller; P–NP çözülmedi. |
| [4](experiments/04_Langlands/) | Langlands | Sonlu Hecke kaynak ayrıştırması ve koşullu cebirsel sertifika; genel otomorfiklik ispatlanmadı. |

Her deneyin kapanış statüsü korunmaktadır. Arşivler tarihsel kayıttır, yürütme talimatı değildir. `historical/` önceki UST/QEC ve erken model kaynaklarını içerir; bunlar güncel ONL'nin postulatları değildir.

## Yeniden üretim / Reproduction

```bash
python -m venv .venv
# Linux/macOS: source .venv/bin/activate
# Windows: .venv\Scripts\activate
pip install -r requirements.txt
python src/verify_archive.py
python -m unittest discover -s tests -v
python src/reproduce_core.py
python src/make_figures.py
```

Bu komutlar kaynak bütünlüğünü ve mevcut örneklerin yeniden üretimini denetler; kapatılan araştırmaları yeniden başlatmaz. Eski betikler kendi klasörlerinde, kendi README'lerinde belirtilen bağımlılıklarla çalıştırılır; tamamı otomatik olarak çalıştırılmaz. Yeni paket denetimi bağımsız hakem değerlendirmesi değildir.

**Kanıt statüleri:** `T` = varsayımları altında analitik türetim, `H` = özgün ham hesap kaydı, `V` = bu paketle yeniden üretilebilir doğrulama, `R` = geçmiş sohbet raporu (ham çıktı yok), `M` = model/tanım, `N` = sınırlılık/karşı örnek. Sayısal denetim sayısı teorem sayısı değildir.

## English summary

ONL is an adaptive, typed mathematical source framework centred on a single geometric origin with directional internal states. It combines established algebraic, geometric, classical and quantum representations with dynamic source selection and certified error control. The repository preserves the research history, proofs with explicit hypotheses, reproducible examples and four closed experimental programmes. It does not claim a solution to P versus NP, general Langlands reciprocity, quantum gravity, or division by zero. Independent ONL research continues.

## Attribution and publication

See [CITATION.cff](CITATION.cff) and [NOTICE.md](NOTICE.md). AI-assisted mathematical exploration and documentation were used. No open-source licence is assigned without the research owner's approval. Before public publication, review historical materials and third-party rights. No private correspondence is included deliberately.
