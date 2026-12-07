# GitHub'a yükleme

1. ZIP'i yerel bilgisayarda açın. `ONL_GitHub` klasörünün içeriği depo köküdür.
2. Önce özel (Private) bir GitHub deposu oluşturun; adı öneri olarak `Omnium-Number-Line`.
3. `NOTICE.md` ve tarihsel kaynakları gözden geçirin. Açık kaynak lisansı belirlemeden lisans eklemeyin. Yayınlanacak olmayan eski kaynakları gerekiyorsa ayırın.
4. GitHub Desktop ile klasörü yerel depo olarak oluşturup yayınlayın veya terminalde aşağıdaki işlemleri uygulayın (URL'yi kendi gerçek deponuzla değiştirin):

```bash
cd ONL_GitHub
git init -b main
git add .
git commit -m "Initial ONL research archive, 2026-12-07"
git remote add origin https://github.com/YOUR-USERNAME/Omnium-Number-Line.git
git push -u origin main
```

ZIP'i tek dosya olarak GitHub'a koymak yerine açılmış depo dosyalarını yükleyin. Büyük arşiv verileri için Git/GitHub Desktop tercih edilir. Depo kökünde `README.md` otomatik görüntülenir. `CITATION.cff` atıf bilgisini sağlar. Dört deney kapalı; bağımsız ONL araştırması devam ediyor.
