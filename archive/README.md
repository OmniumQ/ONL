# Historical archive / Tarihsel arşiv

The archive preserves unique file content once, with its original archive/member paths mapped in [manifest.csv](manifest.csv). The manifest distinguishes retained files, exact duplicates, identical ZIP aliases and excluded records; SHA-256 validates retained bytes. Nested ZIPs are individually indexed. This arrangement avoids redundant copies and keeps individual files small enough for GitHub. To run old code with original relative paths, first restore a selected archive into a separate directory.

Arşiv aynı dosya içeriğini tek kez saklar; özgün ZIP/üye yolu [manifest.csv](manifest.csv) içinde gösterilir. Saklanan dosyalar, tekrarlar, aynı ZIP takma kayıtları ve kapsam dışı kayıtlar belirtilmiştir. SHA-256 dosya bütünlüğünü denetler. İç içe ZIP'ler ayrıca indekslenmiştir. Eski kodu göreli yollarıyla çalıştırmadan önce seçili arşivi ayrı bir dizine geri yükleyin.

```sh
python tools/restore_archive.py --list
python tools/restore_archive.py "ONL_D20_LOGIC_R05_OPERATORS.zip" restored/logic_R05
```

The manifest describes the accessible scope, rather than guaranteeing coverage of every file ever created. Original historical documents are retained in their source languages. Research-related summaries, repository entry documents, and the latest tables have bilingual coverage. Correspondence sections, raw handoff prompts, private metadata and non-redistributed external material are excluded. / Manifest erişilebilen kapsamı gösterir; geçmişte oluşturulmuş her dosyanın içerildiği garantisi değildir. Tarihsel metinler özgün dillerinde korunmuştur. Yeni özetler, giriş belgeleri ve son tablolar iki dillidir. Yazışma bölümleri, ham sohbet aktarım metinleri, özel meta veriler ve yeniden dağıtılmayan üçüncü taraf materyaller kapsam dışıdır.

## Large backup containers not opened / Açılmayan büyük yedek kapsayıcılar
Individual archives and an accessible master archive were processed. These large combined/backup containers were not processed directly; any files unique to them remain outside the verified coverage. / Bireysel arşivler ve erişilebilen ana arşiv işlendi. Aşağıdaki büyük birleşik yedekler doğrudan açılmadı; yalnızca bunlarda bulunan içerik doğrulanmış kapsama girmez.

- ONL_MASTER_7_8_ARALIK_2026.zip
- ONL_GITHUB_R04_TR_EN.zip
- ONL_GITHUB_RADIAL_R03_TR_EN.zip
- ONL_GITHUB_RESEARCH_2026-12-08_COMPLETE_TR_EN.zip
- ONL_TUM_ARASTIRMA_ARSIVI_DENEY_01_10_20261207.zip
- ONL_GitHub_Research_2026-12-07.zip
- ONL_UST_YEDEK_20261215_BOLUM_05.zip

## Inventory / Envanter
184 directly processed ZIP containers, 187 distinct ZIP byte streams including nested containers, 3,552 manifest entries, 2,059 unique retained file contents, 1,370 duplicate member entries, 79 identical archive alias entries and 44 exclusions. Latest Experiment 21 R01–R04, the 13 tables, the technical packet, and direct financial reports are also available in the main tree. / 184 doğrudan işlenen ZIP, iç içe kapsayıcılar dahil 187 farklı ZIP içeriği, 3.552 manifest kaydı, 2.059 benzersiz saklanan dosya içeriği, 1.370 tekrar, 79 aynı arşiv takma kaydı, 44 kapsam dışı kayıt. Son Deney 21 R01–R04, 13 tablo, teknik paket ve finans raporları ayrıca ana dizindedir.
