# ONL tam arşiv — dosya indeksi ve kapsam

**ONL-COMPLETE-20261207-02 — 7 Aralık 2026**

- `01_GUNCEL_ARASTIRMA_KAYDI_TR.md`: Güncel kronolojik teknik derleme ve son kararlar; konuşmanın birebir dışa aktarımı değildir.
- `03_DOSYA_MANIFESTI.csv`: Her saklanan özgün dosya için yol, boyut, SHA-256.
- `04_IC_ZIP_DENETIMI.json`: Erişilebilir özgün ZIP dosyalarının CRC denetimi.
- `05_GITHUB_TEKRAR_INDEKSI.json`: Önceki GitHub ZIP içinde SHA-256 eşleşmesiyle korunan dosyalar ve varsa farklı güncel dosyalar.
- `kaynaklar/source/`: 139.751.510 baytlık özgün MASTER, Deney 3 MASTER, önceki kaynak eki ve önceki indeks.
- `kaynaklar/ONL_GitHub_Research_2026-12-07.zip`: Deney 1–4 ve kurucu araştırmanın önceki arşivi, kaynak eşlemeleri, raporlar ve kodlar. Önce bu iç ZIP açılarak `ONL_GitHub/` ağacı elde edilebilir. Aynı baytlı açılmış üyeler ikinci kez kopyalanmadı; farklı güncel üyeler varsa `kaynaklar/ONL_GitHub/` altında ayrı korunur.
- `kaynaklar/ONL_DENEY5/`, `ONL_DENEY6*`, `ONL_DENEY7*`, `ONL_DENEY8*`, `ONL_DENEY9_R3/`: Erişilebilir sonraki deney dosyaları.
- `kaynaklar/ONL_UCM_KAYNAK_EKI_20261207*`: ONL-NULL, denge, Fibonacci ve ONL-SIM ilk kaynak eki; tarihsel D9 kayıtları.
- `kaynaklar/ONL_ALGORITMA_R1*`: Klasik referans algoritmaları.
- `kaynaklar/ONL_DENEY10_R0*`, `ONL_DENEY10_FINAL*`: Deney 10'un R0–R8 kayıtları, ONL-SORT v1.0, ham benchmark, kaynak kodları, JSON ve kapanış raporu.
- `kaynaklar/ONL_LAW001_MT*`: Birinci yasa, dinamik çarpım, koşul geçişi, cebir, kontrollü kuantum işlem ve vakum momentleri.
- `kaynaklar/ONL_QUANTUM_DIVISION*`: ONL-QD, kesin ve kuantumsal hesaplama kodları/sonuçları.
- Diğer `ONL_*` paketleri: önceki birleşik hesaplar, X1/X2, D3, monografi, yayınlar, görseller, boyutsal atlas, kaynak izi ve yerel hazırlık kayıtları.

## Bilinen eksikler ve kapsam sınırı

Önceki GitHub kaynak bütünlüğü raporunda Deney 1 R4/R8/R11–R13 bağımsız arşivleri, 23 özgün proje ZIP'i ve Deney 3 R7–R9 özgün çıktı paketleri eksik bildirilmiştir. Mevcut metin aktarımları ve yeniden oluşturulan kodlar korunur; bu eksiklerin tamamlandığı iddia edilmez. Bazı daha eski sohbet sayısal iddialarının özgün ham verileri yoktur. Deney 5 ve Deney 9 için mevcut açık dizinler alınmış olup ayrıca bulunmayan bağımsız eski ZIP'ler uydurulmamıştır. Önceki arşivdeki kaynak ve kapsam sınırları aynen geçerlidir.

Bu paket erişilebilir yerel ONL araştırma dosyalarının arşividir; tüm sohbet hesabının eksiksiz, kelimesi kelimesine dışa aktarımı değildir. Güncel konuşma sonuçları teknik derleme olarak eklenmiştir. Özgün dosyalar düzenlenmedi, deneyler yeniden çalıştırılmadı; CRC ve SHA-256 yalnız dosya bütünlüğü denetimidir. Geçici Python cache dosyaları ve ONL kaynak dosyası olarak tanımlanmayan çalışma ortamı dizinleri kapsam dışıdır. Uzak GitHub veya bulut depoya yükleme yapılmadı.

**Son durum:** Deney 1–10 kapalı; ONL ana matematiksel araştırması açık, bir sonraki kurucu çalışma ONL-AR temel aritmetik.
