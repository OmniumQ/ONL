# ONL-UCM — Kuantumsal kaynak bölümü
ONL-LAW-001, ONL-NULL ve ONL-MT v0.2 kapsamında yeni sonlu boyutlu model. Deney 1–10 açılmadı. Kaynak nesnesi sıfır değil; sıfır olan seçili izdüşüm/beklenti değeridir.

## Yeniden çalıştırma
`python check.py` (Python 3, NumPy). Kesin kontroller Fraction, durum vektörü ve üniter genişletme NumPy ile hesaplanır. results.csv her koşulun kesin olasılıklarını, momentlerini, ters filtre başarı olasılığını; summary.json sayım ve sayısal hata sonuçlarını içerir.

## Matematik
R_tau=R[e]/(e²−tau). B=c+d e terslenebilir iff c²−tau d² !=0; B^-1=(c−d e)/(c²−tau d²). Skaler izdüşüm tau!=0 için çarpım homomorfizması değildir. 13 tau, 49 A, 49 B için 31,213 örnek; 29,498 geçerli bölüm ve 1,715 tekil payda örneği. c=0, d!=0 için 78 farklı payda/koşul çiftinin 72'si terslenebilir.

L=1..12, k=L+1. B=diag(1,−1/k,1/k,−1), A=I−k B², Q=A B^-1=diag(−L,−L,L,L). p=((1−alpha)/(k+1),k(1−alpha)/(k+1),k alpha/(k+1),alpha/(k+1)). Saf durum amplitüdleri sqrt(p). E(B)=E(A)=0, E(B^-1)=E(Q)=L(2 alpha−1). E(Q²)=L²; E((B^-1)²)=k²−k+1. Çeyrek adımlı hedef değerler −L..L için 636 durum; tüm sonuçlar kesin aritmetikle doğrulandı ve sayısal saf durumla karşılaştırıldı. Bu, seçilen koşullara göre istenen reel beklenti değerinin tasarlanabilmesi; bilinmeyen bir fiziksel girdiden keyfi bilgi çıkarılması değildir.

K=B^-1/k kontraksiyondur; R=sqrt(I−K²), U=[[K,R],[R,−K]] üniter genişletmedir. Yardımcı kübitin 0 ölçümüyle filtre uygulanabilir; başarı olasılığı (k²−k+1)/k². Bu filtre normalize edilmiş B^-1|psi> üretir, bölümün beklentisini doğrudan ölçmez. Q ve B^-1 beklentileri için ayrı gözlemlenebilir ölçümleri gerekir. Gerçek QPU testi yok.

Değişmeli olmayan örnek: |+y> üzerinde X,Z beklentileri sıfır, XZ^-1=−iY, Z X^-1=iY. Hermit olmayan bölümler tek bir gerçek gözlemlenebilir değildir. Tekil örnek B=diag(1,−1,0), Q B=I çözümsüz, Q B=B çok çözümlü. Gerçek 0 operatörü terslenemez.

## Sınırlar
Standart operatör cebiri ve Born kuralı kullanılır. ONL açısından ortak kaynak temsili ve koşullu bölüm mekanizması; yeni kuantum yasası veya aritmetik sıfıra bölme çözümü değildir. A=A ve B=A terslenebilir olduğunda AA^-1=I her durumda. Kaynak boyutu sonlu, QFT etkileşimli alan hesabı yok. Modelde k büyüdükçe koşul sayısı k artar; gerçek tersleme, hazırlama, ölçüm ve hata maliyetleri vardır. Bu çalışma 44 yöntemli tam ONL-UCM testi değildir.
