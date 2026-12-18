# ONL-AR R1 — Temel kaynak aritmetiği

ONL ana matematiği, 2026-12-07. Deney 1–10 kapalı; yeniden açılmadı. Bu çalışma aday modeldir, fiziksel yasa veya özgünlük ispatı değildir.

## Kurulum
Tek kaynak merkezi Ω₀ bir referans etiketidir. D(n,b,τ) = a+bε (a=n) aday gerçekleştirimidir; b ve τ verili koşullardan gelir, fiziksel olarak türetilmiş değildir. Rτ = R[ε]/(ε²−τ). Kod kesin Q altcebirinde çalışır. NULL örneği (0,b), b≠0, sıfır (0,0) ile farklıdır. İzdüşüm π(a,b)=a toplamsaldır ama τ≠0 için genel olarak çarpımsal değildir. Bu yüzden π(A)=π(B) kaynak eşitliği değildir. Skaler gömme n→(n,0) standart aritmetiği korur. Tek/çift standart tamsayılar için tanımlıdır; kaynağın tekliği aritmetik teklik değildir.

Dört işlem: (a,b)±(c,d)=(a±c,b±d); çarpım=(ac+τbd,ad+bc); sağ bölüm=((ac−τbd)/(c²−τd²),(bc−ad)/(c²−τd²)), norm sıfır değilse. Norm çarpımsaldır; ters eleman ancak norm sıfır değilse vardır. Aynı terslenebilir kaynak kendine bölünürse birim elde edilir. Gerçek sıfır terslenemez. τ>0 için reel cebir R×R, τ<0 için C, τ=0 için dual sayı cebiridir. Q altcebirinde pozitif kare olmayan rasyonel τ için sıfırdan farklı elemanlar terslenebilir; reel genişlemede sıfır bölenler vardır.

Koşullar arası koordinat koruyan geçiş çarpımı genellikle korumaz. T(a+bετ)=a+sbεη, s²η=τ, s≠0 ise izomorfizm. Farklı işaret sınıfları arasında birimli reel cebir izomorfizmi yoktur. Koşullar arası işlem kodda açık geçiş olmadan reddedilir. ONL-SIM: tablo satırı özgün (τ, lift, a,b,op) koşulunu tutar; sıra etiketi matematiksel değerden ayrı. Dinamik koşul seçimi bir oracle değildir.

## Testler
`python check.py` (Python 3, NumPy). 7 τ değeri, a,b∈{-2,-1,0,1,2}. 109375 üçlü kayıt her biri toplama/çarpma birleşme ve dağılma; 4375 ikili kayıt; 3900 geçerli bölüm, 475 birim olmayan payda. 24/28 NULL örnek terslenebilir. 30625 koordinat geçişi; 16800 çarpım uyuşmazlığı; 12500 izomorfik taşıma denetimi. 847 klasik gömme kaydı. 6776 tablo satırı: 0–10 girişleri, 7 koşul, 2 gömme (n veya n+ε), 4 işlem. Sonuçlar kesirli ve tamdır. Sayımlar örtüşebilir, bağımsız test sayısı olarak toplanmamalı.

Kuantum katmanı: 81 Hermit 2×2 matris aI+bX+cY+dZ, katsayılar −1,0,1; 7 yoğunluk matrisi (I/2 ve Pauli özdurumları). 45927 çift-durum kaydı; 5508 terslenebilir paydalı çift, 1053 tekil paydalı çift; 4752 çiftte sağ/sol bölüm farklı. Sayısal tolerans 1e−12. 121 ek 4×4 durum için kesin kesirli beklenti hesabı. B=diag(1,−1/7,1/7,−1), A=I−7B², Q=AB⁻¹=diag(−6,−6,6,6); durum olasılıkları ((1−α)/8,7(1−α)/8,7α/8,α/8). Her α için E(A)=E(B)=0; E(A+B)=E(A−B)=0; E(AB)=(12α−6)/7; E(Q)=12α−6; Var(Q)=36−E(Q)². Tek ölçüm ±6; beklenti arada değişir. Hermit olmayan ürün/bölüm doğrudan tek gözlemlenebilir değildir. τ>0 için ε→√τ Z ve ρ=I/2 örneği; τ<0 için i√|τ| Z Hermit değildir; τ=0 için sıfır olmayan nilpotent Hermit olamaz. Tam QFT ve donanım deneyleri yapılmadı.

## Dosyalar
onl_ar.py: kesin kaynak aritmetiği. check.py: tekrar çalıştırılabilir denetimler. tables.csv: dört işlem tabloları. quantum_conditions.csv: kesin kuantum momentleri. results.json: sayımlar ve sayısal artık. 

## P/N
P: ortak dört işlem, klasik gömme, koşula bağlı terslenebilirlik, sıfır izdüşümlü çarpım ve bölüm, açık geçiş şartları, sol/sağ bölüm ayrımı. N: gerçek sıfıra bölme yok; ONL-NULL her koşulda terslenebilir değil; skaler izdüşüm çarpımı korumaz; dinamik geçişler otomatik tutarlı değil; kullanılan cebirler ve matris yöntemleri bilinen matematik; yeni fizik, genel hesaplama üstünlüğü veya özgünlük kanıtı yok. ONL-AS burada yalnızca geçerli bölüm seçimi kapsamında; genel optimizasyon ve 44 yöntemin tam uygulaması yapılmadı.
