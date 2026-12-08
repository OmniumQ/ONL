# Reconstruct original MASTER / Özgün MASTER dosyasını birleştirme

The original MASTER Markdown file is preserved in ordered 48 MiB parts. / Özgün MASTER Markdown dosyası sıralı 48 MiB parçalar halinde korunmuştur.

Run here / Bu klasörde çalıştırın:

```bash
python reassemble.py
```

SHA-256 and length are verified. Output goes outside the repository to `reconstructed/`. Do not commit the reconstructed large file. / SHA-256 ve boyut doğrulanır; çıktı depo dışındaki `reconstructed/` klasörüne yazılır.

The two earlier outer ZIP containers are not duplicated in this release; their original names, sizes and hashes are recorded in [original_container_index.json](original_container_index.json). The existing repository contents, experiment records and selected source archives are included in their extracted structure. / Önceki iki üst ZIP kabı tekrar eklenmemiştir; özgün ad, boyut ve hash değerleri kayıtlıdır. Depo içeriği, deney kayıtları ve ilgili kaynak arşivleri açılmış yapılarıyla korunmaktadır.
