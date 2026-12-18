ONL — İkinci araştırma makalesi / Second research manuscript
Yazar / Author: Niyazi ÖCAL | Ankara, Türkiye | 2026

TR — Dosyalar
ONL_Research_TR.pdf / ONL_Research_TR.tex: Türkçe makale.
ONL_Research_EN.pdf / ONL_Research_EN.tex: İngilizce makale.
Her LaTeX dosyası bağımsızdır; şekiller TikZ/PGFPlots ile gömülüdür. pdfLaTeX ile iki veya üç kez derleyiniz.
code/: Üç ayrı Python betiği; planlanan 20 modül işlevlerine göre birleştirilmiştir. Makalelerin içinde Python kaynak kodu yoktur.
results/: Bu hazırlıkta çalıştırılan kodların çıktı özetleri. Sentetik simülasyonların tüm tekil deneme kayıtları saklanmamıştır; sabit tohumla yeniden üretilebilir.
requirements.txt: Kullanılan Python kütüphanelerinin sürümleri.

EN — Files
ONL_Research_TR.pdf / ONL_Research_TR.tex: Turkish article.
ONL_Research_EN.pdf / ONL_Research_EN.tex: English article.
Both LaTeX sources are standalone with embedded TikZ/PGFPlots figures. Compile with pdfLaTeX two or three times.
code/: Three standalone Python scripts consolidate the proposed twenty modules. No source code is embedded in the articles.
results/: Output summaries from the actual executions; individual synthetic trial histories are not archived and can be regenerated using the fixed seed.
requirements.txt: Library versions used.

Run from the package directory / Paket dizininden çalıştırınız:
python -m pip install -r requirements.txt
python code/onl_math_validation.py
python code/onl_qec_exact_benchmark.py
python code/onl_qec_simulation.py

Build / Derleme:
pdflatex ONL_Research_TR.tex
pdflatex ONL_Research_TR.tex
pdflatex ONL_Research_EN.tex
pdflatex ONL_Research_EN.tex

Scope / Kapsam:
50 sections in 16 parts, 30 structural rules, 36 standard axiom headings, 40 application topics, 34-result ledger, 24 embedded figures/charts in each language. The earlier larger figure and module plan is consolidated. No UST or physical Omnium models. No independent peer review, hardware verification, or claim of intrinsic superiority. The first manuscript DOI was reported by the author and could not be resolved during this preparation. Funding and competing-interest statements require author confirmation. This is a manuscript draft for author review, not a published second paper.

16 kısımda 50 bölüm, 30 yapısal kural, 36 standart aksiyom başlığı, 40 uygulama konusu, 34 sonuçluk envanter, her dilde 24 gömülü şekil/grafik. Önceki daha geniş şekil ve modül planı birleştirilmiştir. UST ve fiziksel Omnium modelleri yoktur. Bağımsız hakem değerlendirmesi, donanım doğrulaması veya özsel üstünlük iddiası yoktur. İlk makale DOI bilgisi yazar tarafından bildirilmiş olup hazırlık sırasında çözümlenememiştir. Finansman ve çıkar çatışması beyanları yazar teyidi gerektirir. Bu, yazar incelemesine sunulan taslaktır; yayımlanmış ikinci makale değildir.
