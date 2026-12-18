# ONL-SORT — Kaynak sıralaması

$$J_t(p)=(p(t),p'(t),p''(t)/2),\quad H=J_t(p)J_t(q)+J_t(q)^2.$$

Tam anahtar $(J,H,G_E,G_L,T,v,Q,i)$: jet, kaynak çarpımı, Öklid/Lorentz norm kareleri, topoloji, kafes koordinatı, Pauli beklentileri, özgün indeks. Önceki eksiklik: yalnız görünür skaler anahtar eşit kaynakları ayırt etmez. ONL-SORT eşit ön ek gruplarını sonraki kaynak bileşeniyle rafine eder; tekil grup daha ileri anahtar gerektirmez. İndüksiyon: her aşamadan sonra gruplar eşit ön ek sınıflarıdır ve doğru sıradadır. Örnek $(0,2,0)$ ve $(0,-1,3)$, t=0: görünür değer 0; ikinci kayıt ilk gelir. 4665 küçük test, 72 performans vakası, 224256 kayıt, sıralama uyuşmazlığı 0. Anahtar çağrısı 1345536 → 857992 (%36.234 azalma); lazy comparator aynı çağrı sayısına ulaşır. Medyan oran 1.20 ve 1.55; skaler hedefte daha yavaş. Sabit boyut/anahtar ve beklenen O(1) hash varsayımı altında O(n log n), O(n) ek alan; genel alt sınır aşılmadı. R6 tersinir ağ önceden klasik rank kodlar, gerçek QPU yok.

## Özgün kaynaklar, kod ve kayıtlar

- [experiments/10_ONL_SORT/original/README.md](../../experiments/10_ONL_SORT/original/README.md)
- [experiments/10_ONL_SORT/original/onl_sort.py](../../experiments/10_ONL_SORT/original/onl_sort.py)
- [experiments/10_ONL_SORT/original/benchmark.csv](../../experiments/10_ONL_SORT/original/benchmark.csv)

Kayıtlı araştırma sonuçları; yeni deney yapılmadı.


## ONL-SORT — Kaynak tabanlı sıralama

Özgün sonlu sıralama sözleşmesi: $J_t(p)=(p(t),p'(t),p''(t)/2)$. Aynı görünür değerli iki kaynak A=(0,2,0), B=(0,−1,3), t=0 için türev anahtarı B’yi A’dan önce sıralar. Özgün kayıt kimlikleri korunur. Tam eşitlerde girdi sırası korunur. Tekil sınıf sonraki anahtarları gerektirmez.

![ONL-SORT](../../figures/operations_R04/sorting_trace_tr.png)

![ONL-SORT stages](../../figures/operations_R04/sorting_stages_tr.png)

72 özgün benchmark senaryosunda 224.256 kayıt ve 857.992 etkin anahtar hesabı. Tam anahtarlı referans 1.345.536 çağrı yapmıştır; önbellekli karşılaştırıcı da 857.992 çağrı yapmıştır. 4.665 küçük doğruluk testinde ve 72 performans vakasında uyuşmazlık yoktur. Bu, evrensel hız üstünlüğü kanıtı değildir.

[CSV — sorting stages](../../figures/operations_R04/sorting_stages.csv) · [SVG — trace](../../figures/operations_R04/sorting_trace_tr.svg) · [SVG — stages](../../figures/operations_R04/sorting_stages_tr.svg) · [Original benchmark](../../experiments/10_ONL_SORT/original/benchmark.csv) · [Original implementation](../../experiments/10_ONL_SORT/original/onl_sort.py)

