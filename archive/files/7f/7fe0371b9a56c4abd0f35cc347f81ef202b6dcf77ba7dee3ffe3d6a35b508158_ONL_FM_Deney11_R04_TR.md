# ONL-FM R04 — 8 Aralık 2026 — açık
Niyazi ÖCAL. Kaynaklar: ONL-FM R03 raporu, ONL-UCM görüşme kaydı R01, R04 mevcut cebiri. Eski aritmetik korunmuştur. ONL sıfırı hipotezini aday temsil olarak uyguluyoruz.

## Kaynak ve açısal örüntü
β>0, s≥0, τ=1−4βs, w=1−2βz. w²=τ. E=[[0,τ],[1,0]], E²=τI, Z=(I−E)/(2β). Kritik τ=0 iken E≠0, E²=0, tr(E)/2=0, Frobenius normu 1. İzdüşüm çarpımsal değildir. w=ρ exp(iθ) için ρ=√|τ|, θ=0,π (τ>0) veya π/2,3π/2 (τ<0). Merkezde θ tanımsız; yönlü limitler farklıdır. Açılar karekök cebirinden türetilmiştir; genel ONL için 90° zorunluluğu değildir. τ=ρ²cos(2θ), s=(1−ρ²cos(2θ))/(4β). Kompleks τ=ρ²exp(2iθ) uzantısında tur kök işaretini değiştirir; ikinci tur geri döndürür. Reel finansal yol bu kompleks çevrimi gerçekleştirmez.

## Dinamik açı
δ=s−1/(4β)>0, y=z−1/(2β), y'=βy²+δ. ℓ=√(δ/β), y=ℓ tan θ, θ'=√(βδ). θ0=0 ise t*=π/(2√(βδ)). β=4,s=.1: θ'=.3872983346, t*=4.055778676 (boyutsuz zaman). Projektif açı sonlu kalır ama reel finansal büyüklük ıraksar. 

## Kararlılık ve gerçek kaynak
u tamamlayıcı kaynak, s_eff=s−u. İstenen kararlılık marjı m∈(0,1] için τ_eff≥m²; u_min=max(0,s−(1−m²)/(4β)). Bu alt dalda özdeğer −√τ_eff≤−m olur. β=4,s=.1,m=.2: u=.04, z=.1; R03 marjinal çözüm u=.0375, z=.125. Ek .0025 gerçek kaynak gerektirir. Kapasite şartı u_min≤Umax. Finansman yaratılmaz.

## Deney
4 β değeri, 401 normalize şok seviyesi: 1604 sentetik hesap; results.csv, summary.json ve experiment.py. İki radyal grafik. P: ortak boyutsuz örüntü, kritik içsel kaynak, açısal dinamik, koşullu kararlılık marjı. N: bilinen karekök, Riccati ve projektif geometriyle eşdeğer; reel kök yokluğunu değiştirmez; piyasa verisi ve bütün modüllerin eşzamanlı testi yok. Açı fiziksel piyasa fazı olarak doğrulanmadı. Deney 11 açık.
