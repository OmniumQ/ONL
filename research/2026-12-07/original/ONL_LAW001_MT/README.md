# ONL-LAW-001 / ONL-MT matematiksel sınama

Deney 1–10 yeniden açılmadı. ONL ana matematiğine ait aday modeller.

- `check.py`: Python 3 + NumPy, kesin tamsayı/rasyonel aritmetik, küçük matrisler ve sayısal kuantum simülasyonu. `python check.py` ile sonuçları yeniden üretir.
- `results.json`: test sayıları, başarısız klasik/mixed özdeşlikler ve kuantum sonuçları.
- `vacuum.csv`: 8, 16, 32 boyutlu kesilmiş osilatör modlarında momentler.

## Matematiksel sonuçlar
T_chi(a)=a+chi ile taşınan toplama ve çarpma klasik cebire izomorftur. Koşul değişiminde T_(chi->eta)(a)=a+chi-eta gerekir; karışık işlemler genel olarak birleşmeli değildir. Taşınan bölme (a+chi)/(b+chi)-chi yalnızca b+chi != 0 için tanımlıdır. Sıfıra bölme çözülmemiştir.

Önerilen ikinci model R[e]/(e^2-tau): (a,b)*(c,d)=(ac+tau*bd,ad+bc). e, skaler izdüşümde NULL, karesi tau. tau<0 karmaşık sayılar, tau=0 dual sayılar, tau>0 R x R ile izomorf (reel katsayılar). Bunlar bilinen cebirlerdir; tüm işaret sınıfları birbirine izomorf değildir. Skaler izdüşüm tau != 0 iken çarpımsal değildir; klasik skaler altcebir korunur. chi kaydırması da bu cebire uygulanabilir, NULL=(-chi,1), karesi=(tau-chi,0). Pozitif tau için e=sqrt(tau) Z Hermit temsili; tau=0 için sıfır olmayan Hermit nilpotent mümkün değildir. Negatif tau için Hermit temsil mümkün değildir.

Kuantum kontrollü çarpım: 2 kontrol kübiti, 4 çıktı kübiti, XOR ile tersinir 64 baz durumu permütasyonu. Sabit 2,2 girdileri; çıktılar klasik olarak önceden hesaplanmıştır. Kuantum hızlanması veya fiziksel donanım uygulaması iddiası yok. Kuantum operatör çarpımında skaler kaydırma komütatörü değiştirmez. Tek normalize edilmiş osilatör modu için vakum ortalaması 1/2+chi^2-chi, varyans 1/2+2chi^2. Tam etkileşimli QFT veya fiziksel GR çözümü değildir. Tüm nicelikler boyutsuz. Birinci yasa aday aksiyomdur; sonuçlar evrensel yeni fizik ispatı değildir.
