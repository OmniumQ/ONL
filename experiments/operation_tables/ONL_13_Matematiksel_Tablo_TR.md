# ONL matematiksel çözücüsü — 13 karşılaştırmalı işlem tablosu

18 Aralık 2026 | Niyazi Öcal | YZ destekli örnek hesaplamalar

Ortak kaynak merkezi Ω₀. Klasik h=0; ONL h=ε; OMNL h=2ε; OONL h=−ε; ONNL+ h=ε². S(n)=n+h, 0<ε<1/10. Bunlar her model için tek ve genel tanım değil; aynı koşullu temsil ailesinden seçilmiş sonlu örneklerdir. R02/R03 rasyonel fonksiyon adayına, R04 kaynak kümeleri ve kanıt mantığına dayanır. Klasik eşdeğer sembolik hesap aynı sonucu verir. Kaynak cebirsel sıfır, yönlü kaynak sıfırı, formal bölme ve NaN/NULL ayrı türlerdir. Kapalı deneylerin yeniden açılması değil, açıkça talep edilen örnek tablo çalışmasıdır.

## 01. Üs alma

a+h taşıyıcısı; üs burada sabit klasik tamsayıdır; 0^0 için ayrı matematiksel politika gerekir.

| İşlem | Klasik | ONL | OMNL | OONL | ONNL+ |
|---|---|---|---|---|---|
| 2^2 | 4 | ε^2 + 4*ε + 4 | 4*ε^2 + 8*ε + 4 | ε^2 - 4*ε + 4 | ε^4 + 4*ε^2 + 4 |
| 2^3 | 8 | ε^3 + 6*ε^2 + 12*ε + 8 | 8*ε^3 + 24*ε^2 + 24*ε + 8 | -ε^3 + 6*ε^2 - 12*ε + 8 | ε^6 + 6*ε^4 + 12*ε^2 + 8 |
| 0^2 | 0 | ε^2 | 4*ε^2 | ε^2 | ε^4 |
| 0^3 | 0 | ε^3 | 8*ε^3 | -ε^3 | ε^6 |
| 1^(-1) | 1 | 1/(ε + 1) | 1/(2*ε + 1) | 1/(1 - ε) | 1/(ε^2 + 1) |
| 0^(-1) | tanımsız | 1/ε | 1/(2*ε) | -1/ε | ε^(-2) |
| 0^0 | belirsiz (matematiksel politika) | 1 | 1 | 1 | 1 |

## 02. Kök alma

Pozitif ε ve yeterince küçük ε (<1/2); reel kök ve ayrıca açıkça seçilen karmaşık ana kök.

| İşlem | Klasik | ONL | OMNL | OONL | ONNL+ |
|---|---|---|---|---|---|
| sqrt(0) | 0 | sqrt(ε) | sqrt(2)*sqrt(ε) | reel tanımsız; karmaşık dal ayrı | ε |
| sqrt(1) | 1 | sqrt(ε + 1) | sqrt(2*ε + 1) | sqrt(1 - ε) | sqrt(ε^2 + 1) |
| sqrt(4) | 2 | sqrt(ε + 4) | sqrt(2*ε + 4) | sqrt(4 - ε) | sqrt(ε^2 + 4) |
| cbrt(0) | 0 | ε^(1/3) | 2^(1/3)*ε^(1/3) | -ε^(1/3) | ε^(2/3) |
| cbrt(8) | 2 | (ε + 8)^(1/3) | (2*ε + 8)^(1/3) | (8 - ε)^(1/3) | (ε^2 + 8)^(1/3) |
| sqrt(-1) | reel tanımsız; karmaşık dal ayrı | reel tanımsız; karmaşık dal ayrı | reel tanımsız; karmaşık dal ayrı | reel tanımsız; karmaşık dal ayrı | reel tanımsız; karmaşık dal ayrı |
| sqrt(0), karmaşık ana dal | 0 | sqrt(ε) | sqrt(2)*sqrt(ε) | I*sqrt(ε) | ε |
| sqrt(-1), karmaşık ana dal | I | I*sqrt(1 - ε) | I*sqrt(1 - 2*ε) | I*sqrt(ε + 1) | I*sqrt(1 - ε^2) |

## 03. Logaritma

Reel doğal log veya taban 2/10; ek olarak karmaşık ana değer Arg∈(-π,π] seçilir. Log(0) tanımsızdır; klasik limit satırı sağdan lim ln(t), t→0+ anlamına gelir.

| İşlem | Klasik | ONL | OMNL | OONL | ONNL+ |
|---|---|---|---|---|---|
| ln(0) | reel tanımsız | log(ε) | log(2*ε) | reel tanımsız | log(ε^2) |
| ln(1) | 0 | log(ε + 1) | log(2*ε + 1) | log(1 - ε) | log(ε^2 + 1) |
| ln(2) | log(2) | log(ε + 2) | log(2*ε + 2) | log(2 - ε) | log(ε^2 + 2) |
| log2(8) | 3 | log(ε + 8)/log(2) | log(2*ε + 8)/log(2) | log(8 - ε)/log(2) | log(ε^2 + 8)/log(2) |
| log10(100) | 2 | log(ε + 100)/log(10) | log(2*ε + 100)/log(10) | log(100 - ε)/log(10) | log(ε^2 + 100)/log(10) |
| ln(-1) | reel tanımsız | reel tanımsız | reel tanımsız | reel tanımsız | reel tanımsız |
| Log(0), karmaşık ana değer | tanımsız | log(ε) | log(2*ε) | log(ε) + I*pi | log(ε^2) |
| Log(-1), karmaşık ana değer | I*pi | log(1 - ε) + I*pi | log(1 - 2*ε) + I*pi | log(ε + 1) + I*pi | log(1 - ε^2) + I*pi |
| lim ln(S(0)) | -∞ | -∞ | -∞ | reel tanımsız | -∞ |

## 04. Modüler aritmetik

Klasik tamsayı mod ve aday yerel reel kalan: a-b floor(a/b), b>0. a=n+h, b=m+h; son satır ortak kaynak ölçeği belirlenmiş özel işlem.

| İşlem | Klasik | ONL | OMNL | OONL | ONNL+ |
|---|---|---|---|---|---|
| 5 mod 2 | 1 | 1 - ε | 1 - 2*ε | ε + 1 | 1 - ε^2 |
| 7 mod 3 | 1 | 1 - ε | 1 - 2*ε | ε + 1 | 1 - ε^2 |
| 4 mod 2 | 0 | 2 | 2 | ε | 2 |
| -3 mod 2 | 1 | 3*ε + 1 | 6*ε + 1 | 1 - 3*ε | 3*ε^2 + 1 |
| 0 mod 2 | 0 | ε | 2*ε | 2 - 2*ε | ε^2 |
| 5h mod 2h | pozitif bölen gerekli | ε | 2*ε | pozitif bölen gerekli | ε^2 |

## 05. Eşitlik ve eşdeğerlik

Hücreler: tam ifade eşitliği / sayısal limit eşitliği. Farklı bağlam kimliklerinin eşitliği ayrıca eşleme gerektirir.

| İşlem | Klasik | ONL | OMNL | OONL | ONNL+ |
|---|---|---|---|---|---|
| S(0) vs -S(0) | eşit / eşit | farklı / eşit | farklı / eşit | farklı / eşit | farklı / eşit |
| S(1) vs 1 | eşit / eşit | farklı / eşit | farklı / eşit | farklı / eşit | farklı / eşit |
| S(1) vs S(1) | eşit / eşit | eşit / eşit | eşit / eşit | eşit / eşit | eşit / eşit |
| S(1) vs S(2) | farklı / farklı | farklı / farklı | farklı / farklı | farklı / farklı | farklı / farklı |
| S(1)+S(0) vs S(1) | eşit / eşit | farklı / eşit | farklı / eşit | farklı / eşit | farklı / eşit |

## 06. Karşılaştırma ve sıralama

Reel kaynak germleri için yeterince küçük pozitif ε altında sıralama; geometrik, kısmi ve koşullu sıralama bundan ayrı politika gerektirir.

| İşlem | Klasik | ONL | OMNL | OONL | ONNL+ |
|---|---|---|---|---|---|
| S(0) ? 0 | = | > | > | < | > |
| S(1) ? 1 | = | > | > | < | > |
| S(1) ? S(2) | < | < | < | < | < |
| S(0) ? -S(0) | = | > | > | < | > |
| S(2)+S(0) ? S(2) | = | > | > | < | > |

## 07. Sonsuzluk işlemleri

I=1/h; OONL örneğinde I negatif sonsuzluğa yönelir. Klasik sütun IEEE +∞ ve 0 değerleriyle; kaynak sütunları işlem öncesi ifadelerle hesaplanır.

| İşlem | Klasik | ONL | OMNL | OONL | ONNL+ |
|---|---|---|---|---|---|
| I+7 | +∞ | 7 + 1/ε | 7 + 1/(2*ε) | 7 - 1/ε | 7 + ε^(-2) |
| I*(-2) | -∞ | -2/ε | -1/ε | 2/ε | -2/ε^2 |
| I*h (klasik h=0) | NaN | 1 | 1 | 1 | 1 |
| I*h^2 | NaN | ε | 2*ε | -ε | ε^2 |
| I/I | NaN | 1 | 1 | 1 | 1 |
| (I+7)-I | NaN | 7 | 7 | 7 | 7 |
| 1/I | 0 | ε | 2*ε | -ε | ε^2 |

## 08. NULL ve NaN kaynak durumları

Önerilen tipli geçiş politikası; NULL ve NaN özdeş değildir. Dış kanıt veya saklanan kaynak olmadan geri kazanım yapılmaz.

| İşlem | Klasik | ONL | OMNL | OONL | ONNL+ |
|---|---|---|---|---|---|
| NULL+7 | NULL: IEEE kapsamı dışı | ABSENT (eksik veri) | ABSENT (eksik veri) | ABSENT (eksik veri) | ABSENT (eksik veri) |
| NaN+7 | NaN | INVALID (ifade yok) | INVALID (ifade yok) | INVALID (ifade yok) | INVALID (ifade yok) |
| tam 0/0 (bağlam yok) | NaN | FORMAL (kaynak koşulu yok) | FORMAL (kaynak koşulu yok) | FORMAL (kaynak koşulu yok) | FORMAL (kaynak koşulu yok) |
| yalnız ham NaN geri kazanımı | NaN: ifade yok | INVALID: kaynak izi yok | INVALID: kaynak izi yok | INVALID: kaynak izi yok | INVALID: kaynak izi yok |
| iz saklanmış h/h | NaN (önce izdüşüm) | 1 (saklanan kaynak ifadesi) | 1 (saklanan kaynak ifadesi) | 1 (saklanan kaynak ifadesi) | 1 (saklanan kaynak ifadesi) |
| NULL için doğrulanmış S(7) geldi | dış bağlam gerekir | PRESENT: ε + 7 (dış kanıtla) | PRESENT: 2*ε + 7 (dış kanıtla) | PRESENT: 7 - ε (dış kanıtla) | PRESENT: ε^2 + 7 (dış kanıtla) |

## 09. Mantıksal operatörler

R04 tipi iki bağımsız kanıt: destek=nonzero source lift, itiraz=negative lift or order>1 (örnek seçim politikası). J arşivdeki residüel gerektirme, klasik maddi gerektirme yalnız Boolean altbölgede. Klasik sütunda A=(sıfır dışı kaynak kaldırımı var) önermesi yanlış, D/Y Boolean doğru/yanlış; Ç için Boolean karşılık yok.

| İşlem | Klasik | ONL | OMNL | OONL | ONNL+ |
|---|---|---|---|---|---|
| A: kaynak kabulü | Yanlış | D: destek | D: destek | Ç: ikisi | Ç: ikisi |
| NOT A | Doğru | Y: itiraz | Y: itiraz | Ç: ikisi | Ç: ikisi |
| A AND Ç | Ç: Boolean karşılığı yok | Ç: ikisi | Ç: ikisi | Ç: ikisi | Ç: ikisi |
| A OR Y | Yanlış | D: destek | D: destek | Ç: ikisi | Ç: ikisi |
| A J D | Doğru | D: destek | D: destek | D: destek | D: destek |
| A J Y | Doğru | Y: itiraz | Y: itiraz | B: kanıt yok | B: kanıt yok |

## 10. Kümeler teorisi

Sabit bağlamda arşiv SET kuralları. A={h,1+h}, B={-h,1+h}; evren U=A∪B; izdüşümde ±0 aynı görünür değerdir.

| İşlem | Klasik | ONL | OMNL | OONL | ONNL+ |
|---|---|---|---|---|---|
| A ∪ B | {0, 1} | {-ε, ε, ε + 1} | {-2*ε, 2*ε, 2*ε + 1} | {-ε, 1 - ε, ε} | {-ε^2, ε^2, ε^2 + 1} |
| A ∩ B | {0, 1} | {ε + 1} | {2*ε + 1} | {1 - ε} | {ε^2 + 1} |
| A \ B | ∅ | {ε} | {2*ε} | {-ε} | {ε^2} |
| A △ B | ∅ | {-ε, ε} | {-2*ε, 2*ε} | {-ε, ε} | {-ε^2, ε^2} |
| U \ A | ∅ | {-ε} | {-2*ε} | {ε} | {-ε^2} |
| π(A) ∩ π(B) | {0, 1} | {0, 1} | {0, 1} | {0, 1} | {0, 1} |
| \|A\| | 2 | 2 | 2 | 2 | 2 |
| \|P(A)\| | 4 | 4 | 4 | 4 | 4 |
| \|A×B\| | 4 | 4 | 4 | 4 | 4 |

## 11. Türev ve integral

İlk 4 satırda h sabit kaynak parametresi; son iki satırda ε=x ile kaynak değişimine zincir kuralı katılır. Polinomlar dinamik örnekte [0,1] aralığına uzatılır; yerel işaret sıralaması bu uzatmadan türetilmez. Standart sembolik analizle aday hesap.

| İşlem | Klasik | ONL | OMNL | OONL | ONNL+ |
|---|---|---|---|---|---|
| d(S(x)^2)/dx | 2*x | 2*ε + 2*x | 4*ε + 2*x | -2*ε + 2*x | 2*ε^2 + 2*x |
| d²(S(x)^2)/dx² | 2 | 2 | 2 | 2 | 2 |
| ∫ S(x)^2 dx | x^3/3 + C | ε^2*x + ε*x^2 + x^3/3 + C | 4*ε^2*x + 2*ε*x^2 + x^3/3 + C | ε^2*x - ε*x^2 + x^3/3 + C | ε^4*x + ε^2*x^2 + x^3/3 + C |
| ∫[0,1] S(x)^2 dx | 1/3 | ε^2 + ε + 1/3 | 4*ε^2 + 2*ε + 1/3 | ε^2 - ε + 1/3 | ε^4 + ε^2 + 1/3 |
| dinamik h(x): d(S(x)^2)/dx | 2*x | 8*x | 18*x | 0 | 4*x^3 + 6*x^2 + 2*x |
| dinamik h(x): ∫[0,1] S(x)^2 dx | 1/3 | 4/3 | 3 | 0 | 31/30 |

## 12. Geometrik dönüşümler

Örnek yön vektörleri: klasik/ONL 1B, OMNL üst 2B, OONL örnek 3B, ONNL+ örnek 4B; bunlar genel boyut tanımı değildir. Dönüşler standart Öklidyen adaydır.

| İşlem | Klasik | ONL | OMNL | OONL | ONNL+ |
|---|---|---|---|---|---|
| yön v | (1) | (1) | (0, 1) | (1, 1, 1) | (1, 1, 1, 1) |
| ölçek 2v | (2) | (2) | (0, 2) | (2, 2, 2) | (2, 2, 2, 2) |
| yansıma -v | (-1) | (-1) | (0, -1) | (-1, -1, -1) | (-1, -1, -1, -1) |
| norm \|\|v\|\| | 1 | 1 | 1 | sqrt(3) | 2 |
| ilk düzlemde 90° dönüş | 1B: düzlem dönüşü tanımsız | 1B: düzlem dönüşü tanımsız | (-1, 0) | (-1, 1, 1) | (-1, 1, 1, 1) |
| yerel kaynak h v | (0) | (ε) | (0, 2*ε) | (-ε, -ε, -ε) | (ε^2, ε^2, ε^2, ε^2) |
| ilk iki bileşenin karesel payı | 1 | 1 | 1 | 2/3 | 1/2 |

## 13. Kaynaklar arası dönüşümler

R03: ε_B=λ ε_A^r; λ>0, r pozitif tamsayı. r=1 tersinir; r>1 genel ters dönüşümü rasyonel fonksiyon alanında kapalı değildir. Ortak Ω₀ korunur.

| İşlem | Klasik | ONL | OMNL | OONL | ONNL+ |
|---|---|---|---|---|---|
| h, λ=2 | 0 | 2*ε | 4*ε | -2*ε | 4*ε^2 |
| h, λ=3 r=2 | 0 | 3*ε^2 | 6*ε^2 | -3*ε^2 | 9*ε^4 |
| h, λ=2 sonra λ=1/2 | 0 | ε | 2*ε | -ε | ε^2 |
| S(1), λ=2 | 1 | 2*ε + 1 | 4*ε + 1 | 1 - 2*ε | 4*ε^2 + 1 |
| 7/h, λ=2 | tanımsız | 7/(2*ε) | 7/(4*ε) | -7/(2*ε) | 7/(4*ε^2) |
| T(7/h)T(h) | tanımsız | 7 | 7 | 7 | 7 |

## Ek: tam dört durumlu mantık tablosu

| A | B | AND | OR | J |
|---|---|---|---|---|
| B: kanıt yok | B: kanıt yok | B: kanıt yok | B: kanıt yok | D: destek |
| B: kanıt yok | D: destek | B: kanıt yok | D: destek | D: destek |
| B: kanıt yok | Y: itiraz | Y: itiraz | B: kanıt yok | Ç: ikisi |
| B: kanıt yok | Ç: ikisi | Y: itiraz | D: destek | Ç: ikisi |
| D: destek | B: kanıt yok | B: kanıt yok | D: destek | B: kanıt yok |
| D: destek | D: destek | D: destek | D: destek | D: destek |
| D: destek | Y: itiraz | Y: itiraz | D: destek | Y: itiraz |
| D: destek | Ç: ikisi | Ç: ikisi | D: destek | Ç: ikisi |
| Y: itiraz | B: kanıt yok | Y: itiraz | B: kanıt yok | D: destek |
| Y: itiraz | D: destek | Y: itiraz | D: destek | D: destek |
| Y: itiraz | Y: itiraz | Y: itiraz | Y: itiraz | D: destek |
| Y: itiraz | Ç: ikisi | Y: itiraz | Ç: ikisi | D: destek |
| Ç: ikisi | B: kanıt yok | Y: itiraz | D: destek | B: kanıt yok |
| Ç: ikisi | D: destek | Ç: ikisi | D: destek | D: destek |
| Ç: ikisi | Y: itiraz | Y: itiraz | Ç: ikisi | B: kanıt yok |
| Ç: ikisi | Ç: ikisi | Ç: ikisi | Ç: ikisi | D: destek |

Ek cebirsel/çıkarım kontrolü: 159 başarılı.

Not: Örnekler sentetiktir. Yeni bir genel ONL cebiri, genel geometri veya algoritmik üstünlük ispatı değildir. Dönüşüm, kök, logaritma, modüler kalan ve özel durum kuralları deneysel tasarım tercihleri olarak belirtilmiştir. Her işlem tablosu aynı seçilmiş bağlamda geçerlidir.