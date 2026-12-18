# UCM-P/N ve devam noktası

## P: gözlenen/hesaplanan sonuçlar (özgün kayıt)
- R01: C_alpha=E_{alpha,1}(-u^alpha), kısa/uzun süre rejimleri; alpha=.5 / 1 kesişimi C=.4638479118. Ortak latent gürültü altında 9-kübit ideal tekrar kodu hata oranı bağımsız modelden yaklaşık 21.3 kat fazla. Simetrik 128-kübit seçili entanglement fidelity toplamı 129 spektral sınıf; tam durum simülasyonu değildir.
- R02: ideal ortak faz için 2-kübit DFS, ortak üç yön için 4-kübit singlet DFS; ideal tek mantıksal kübit kapıları. Sürekli dönen sentetik gürültüde guard F_e=.82277, her adım adaptif=.81829; klasik aynı kural aynı sonucu verir.
- R03: N=4, J=1, kappa=2, t=30 zincir sink=.9934925; N=256 kayıpsız örnekte kaynakta kalan 2.412677e-6, fiziksel tahliye yok. [[5,1,3]] ideal sendrom tahliyesi: 20mK, kappa=100/ms, gamma=.02/ms, t=100ms, bağımsız Pauli gürültüsü, son ideal decode F_e=.991332. 8 ideal logical gate, 10ms F_e=.999129. Termal örnek 10mK taban, 10nW başlangıç; %90 yönlendirme ve sıfır ek kontrol yükü T_q=11.471mK (yönlendirmesiz 14.118mK).

## N: olumsuz sonuçlar ve açıklar
- R01: makalenin bazı tabloları kendi formülleriyle uyuşmuyor; %3.49 eşik doğrulanmadı; ampirik formül %3.1253. Düşük alpha yüksek koherens hedefinde daha kötü. Asimetrik spektrumda üstel sınıf sayısı geri gelir. mlfp kodu çalıştırılmadı; gerçek veri yok.
- R02: bağımsız yerel gürültüde bare F_e=.42945, guard=.20585, 4DFS=.04842. Güçlü kontrol hatalarında sabit DFS tercih edilebilir. Tam özgün UCM entegrasyonu yok.
- R03: doğrudan veri uyarımı tahliyesi mantıksal bilgiyi bozar. Güçlü sink Zeno-benzeri bastırma üretir. Çift hata eklenince F_e=.678852; termal geri geçiş ısındıkça artar. Isı yok olmaz; ek kontrol yükü toplam ısıyı artırabilir. Son ideal decode ve 15 ideal recovery kanalı varsayımı; fiziksel uygulama maliyeti ölçülmedi.

## Sonraki açık kullanıcı talimatıyla ele alınacak aday görev
R04: DFS kalkanı + seçici hata-sendromu tahliyesi + sonlu sıcaklıklı rezervuar + kesirli bellek + termal denge + kontrol aynı fiziksel modelde. Henüz çalıştırılmadı. Kod geçişlerinin, yerel/ortak/korelasyonlu hataların, çok mantıksal kübit kapılarının, geri kuplajın ve enerji/entropi bilançosunun karşılaştırılması. Aynı fiziksel kaynak bütçesi altında güçlü standart baz çizgileri; ideal ve gerçekçi kontrol ayrımı. ONL-SIM R02 koordinatı fiziksel zamanı değiştirmez. ONL-LAW-001, AR, NULL, MT, SR, QD, SIM, S, SORT, AS, RAD, GD, X1/X2, ROOT, DISC, OMNL, OONL, UCM-P/N için uygulanan/uygulanmayan ayrımı. Önceki rapor/kod/CSV birincil kayıt. Kullanıcı istemedikçe yeni hesaplama başlatma.
