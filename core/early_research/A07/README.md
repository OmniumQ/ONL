# ONL — 100 matematik alanı temsilî denetimi

Kapsam: kullanıcının verdiği 100 alan, aynı sıra. UST ve 0.Element dahil değildir.

- `check.py`: Python 3, NumPy, SymPy, SciPy kullanır. Çalıştırıldığı dizinde results.csv, results.json üretir. `python check.py > output.txt`.
- `results.csv`: her alan için test, standart/referans ve ONL/karşılaştırma sonucu. `results.json`: aynı kayıtlar.
- D (76): temsilî değişmezlik veya bilinen matematiksel özdeşlik denetimi. Bazı satırlar yalnızca basit örnek/etiket dönüşümü olup alanın tüm teoremlerini test etmez.
- B (8): bilgi, ölçek, yaklaşım veya sayısal temsil ayrımı. Satır 41 ve 49 gibi örnekler farklı operatör/metrikleri karşılaştırır; üstünlük ölçümü değildir. Satır 48 formal sonsuz küçük örneğidir, tam hiperreel aksiyomatik modeli değildir.
- M (16): parametre, operatör, hedef veya etkin model değiştiği için farklı sonuç. ONL ontolojisinden zorunlu bir dinamik yasa türetilmiş değildir.
- D satırları eşitlik veya sayısal yakınlık ile assert edilir. B/M satırları seçilen örneklerin hesaplarıdır; genel başarı iddiası değildir.

Önemli: ONL yerel aritmetiği bir taşıma işlemidir. Kaynak değeri standart sıfırın yerine geçmez; yerel birim elemanı ve standart aritmetik ayrıdır. Kaynak operatörü seçimi, farklı tiplerdeki nesneleri kendiliğinden ortak bir cisim yapmaz. Kriptografi örneği oyuncak RSA'dır, güvenlik analizi değildir. Finans ve aktüerya örnekleri varsayımsal matematiksel modellerdir. Tüm örnekler mevcut matematik yöntemleriyle ifade edilebilir. Yeni bağımsız teorem veya genel üstünlük gösterilmemiştir.
