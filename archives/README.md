# Kaynak bütünlüğü / Source integrity

MASTER: ONL_MASTER_TUM_ARASTIRMALAR_HESAPLAMALAR_DENEYLER_SONUCLAR.md
SHA-256: `b6ef843eb27841bdc20652455aa94facf4201c529b8710633d06fff7e868fd94`.

557 benzersiz içerik 1.218 kaynak kaydıyla eşleştirildi. Orijinal dosya baytları SHA-256 ile doğrulandı. MASTER'ın 139.751.510 baytlık tek Markdown kabı burada tekrar kopyalanmadı; üst indeks ve kayıpsız kaynak içerikleri ayrı dosyalara ayrıldı. `source_manifest.jsonl` her özgün yolun `stored_at` karşılığını gösterir. Tekrarlar depoda bir kez saklanır. ZIP metadata/baytları MASTER'dan geri üretilmiş sayılmaz.

`python src/verify_archive.py` tüm eşlemeleri doğrular. `python src/verify_archive.py --restore /tmp/onl_originals` özgün kaynak/üye yollarını geri yükler. Bu işlemler bilimsel deneyleri yeniden açmaz.

Bilinen eksikler: Deney 1 R4/R8/R11–R13 bağımsız arşivleri ve 23 özgün proje ZIP'i erişilemedi. Bunların metin aktarımı varsa korunmuştur. Deney 3 R7–R9 için özgün çıktı paketleri yok, yeniden kurulmuş kodlar ayrı. MASTER'ın eski durum bildirimleri tarihsel; güncel `STATUS.md` geçerli.
