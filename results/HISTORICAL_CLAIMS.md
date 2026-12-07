# Son sohbetlerde bildirilen sayısal kayıtlar

Aşağıdaki tablo özgün hesap dosyası bulunmayan sohbet kayıtlarını kaybetmemek için korunur. Bunlar bağımsız tekrar, ham veri veya ispat sayısı olarak kullanılmamalıdır. Yeni paket yalnız çekirdek 65.536 çizelge örneğini yeniden üretti; önceki dört deney yeniden açılmadı.

| Kayıt | Önceki sohbet sonucu | Statü |
|---|---|---|
| Köşegen faz zamansal örneği | tam 512, sabit 272, anlık 128, optimum 122; 100/100 çizelge kontrolü | R, özgün betik yok |
| Değişmeli olmayan Pauli örneği | 480 dönüşüm, 210 antikomütatif ardışık çift, 28.800 saflık kontrolü; max fark 3,9968e−15; 100/100 optimum karşılaştırma | R, özgün betik yok |
| Pauli kaynak maliyeti | tam 512, sabit 512, anlık 232, optimum 202 | R, örnek dönüşüm sırası tam kayıtlı değil |
| Çekirdek çizelge | 65.536 çizelge, 2.944 geçerli, optimum 18, statik 26, tam 52; sertifika 0,4, gerçek maksimum hata 0,1 | V, `core_reproduction.json` |
| Langlands ilk örnek | 44 aritmetik karşılaştırma, dört aday, 11 asal; 19 tek ayırıcı kaynak | R, tablo korunuyor, veri kaynağından yeniden alınmadı |
| Langlands modülerlik örneği | 14 asal eşleşme; toplam fark 0 | R, tablo korunuyor |
| Deformasyon halkası oyuncak örneği | boyutlar 6 ve 4, fark 2, ideal (xy) | T, açık monom bazları |

Geçmiş kayıtlardaki sayısal başarıları değerlendirirken özgün CSV'leri olan hesaplamalar ve bu paketle yeniden üretilen hesaplar önceliklidir.
