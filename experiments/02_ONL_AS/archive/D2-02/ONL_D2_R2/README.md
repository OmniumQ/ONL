# Deney 2 R2 — Tek merkezli ONL
Taban R, merkez Ω0 tek konum, iki yönlü içsel lif C². UST özel sabitleri veya fiziksel kanal varsayımları yok. Boyutsuz matematiksel örnekler. R1 envanteri 500 satır olarak korunmuştur; R2_status yalnız bu revizyonu belirtir, eski testler bu turda yeniden çalıştırılmadı. 36 başlıkla temsilî ilişki, 464 açık. Bir test birden fazla başlığa ilişkilendirilebilir; GR ve QFT eşleştirmeleri tam fiziksel model çözümü değildir.

## Tekrarlama
`OPENBLAS_NUM_THREADS=1 python run.py` (numpy, scipy, pandas). 491 tolerans kontrolü: 6 homoloji, 72 spektrum, 72 yakınsaklık, 252 saçılma, 45 koherens, 32 projeksiyon, 12 arayüz eğriliği. 360 ağ özdeğeri (72 dal × 5 ağ) spektrum.csv. 491 test kaydı bağımsız teorem sayısı değildir.

## Model
İki kol [0,1], dış uç Dirichlet; içsel z=(u_-(0),u_+(0)), norm²=∑∫|u|²+mu||z||², q=∑∫|u'|²+z†Kz; K=kappa I+g[[1,-1],[-1,1]], mu>0, kappa,g≥0. Form kapalı, yoğun tanımlı ve pozitif; öz-eşlenik operatör temsili. İçsel bileşen mu^-1(Kz-u'(0)). Simetrik ve antisimetrik dallar k cot k+kappa+{0,2g}=mu k², ilk kök (0,pi). Kütle yığmalı doğrusal sonlu eleman, standart yönteme göre ikinci mertebe. Ayrı sınır izleri skaler fonksiyonun tabanda sürekli olması şartını gerektirmez.

Sonsuz iki kol için S=-(A-ikI)^-1(A+ikI), A=K-mu k² I. T=4g²k²/[(a²+k²)(b²+k²)], a=kappa-mu k², b=a+2g. g>0 için tam geçiş ab=-k², yüksek k'da T~4g²/(mu⁴ k⁶). Merkez koherensi p,theta ile E=kappa+g-2g sqrt(p(1-p))cos theta. Merkez içsel durumun seçilen K operatörü için beklentisi; tam alan enerjisi değil. Projeksiyon kusuru BB†, rank≤2; Schur rezolvent tam eşitlik. GR örnek arayüz eğriliği R sqrt|g|=-2f'', f=1+kappa sqrt(x²+eps²); [-1,1] integral -4kappa/sqrt(1+eps²). Bu GR arayüz hesabı, merkez lifini dinamik olarak geometriye kuple etmez.

## Literatür
Kostrykin–Schrader, Kirchhoff's Rule for Quantum Wires, https://arxiv.org/abs/math-ph/9806013
Self-adjoint extensions of quantum graphs with eigenparameter-dependent vertex conditions (2026), https://www.aimspress.com/article/doi/10.3934/math.2026714

Model standart kuantum graf, noktasal kütle, dinamik sınır ve blok matris yöntemleriyle ilişkili. Matematiksel yenilik, hesaplama üstünlüğü, fiziksel C/Q ve GR–QFT birleşimi kanıtlanmadı.
