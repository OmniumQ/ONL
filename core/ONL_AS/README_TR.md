# ONL-AS — Adaptif kaynak seçimi

$$P_S(t)=U(t)\left(\sum_{i\in S}P_i\right)U(t)^\dagger.$$
$$\|y-P_Sy\|^2=\sum_{i\notin S}\|y_i\|^2.$$

Ortogonal ayrışım ve tam referans yol varsayılır. Seçim $S^*=\arg\min_{S\in\mathcal A} C(S)$, sertifikalı hata $\le\epsilon$. Örnek: $x=(3,2,1)$, $\epsilon=1$, eşit maliyet; ilk iki kaynak tutulur, atılan norm 1. Zamansal geçiş maliyeti dahil ayrık bütçe DP'si kesin fakat psödo-polinomsal olabilir. Genel zorunlu kaynak seçimi NP bağlantıları içerir; ücretsiz oracle yok. 101 katalog grubu araştırma kapsamıdır.

## Özgün kaynaklar, kod ve kayıtlar

- [core/FOUNDATIONS_TR.md](../FOUNDATIONS_TR.md)
- [theorems/PROOFS_TR.md](../../theorems/PROOFS_TR.md)
- [experiments/02_ONL_AS/README.md](../../experiments/02_ONL_AS/README.md)

Kayıtlı araştırma sonuçları; yeni deney yapılmadı.
