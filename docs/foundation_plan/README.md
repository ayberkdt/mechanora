# Temel geliştirme planı

[plan/](plan/START_HERE.md) planın kendisidir (26 Aralık 2026, 12 paket, 84 iş); değiştirilmeden kondu. Yalnız `tasks.csv` ve `check_plan.py` alınmadı: ikisinin işini `plan/06_BACKLOG/tasks.json` ile `tests/toporlogy/test_foundation_plan.py` görüyor. Bu klasörün kalanı planın denetimini, kararlarını ve durumunu tutar.

| Belge | İçerik |
|:---|:---|
| [AUDIT.md](AUDIT.md) | 84 işin durumu: ne var, ne eksik, hangi kod, hangi test, hangi eski dilim; kapıların durumu (üretilmiş dosya, kaynağı `audit.json`) |
| [DEPENDENCY_GRAPH.md](DEPENDENCY_GRAPH.md) | işlerin sırası ve ilk dilimlerin planı |
| [adr/](adr) | mimari kararlar |
| [gates/](gates) | kapı değerlendirmeleri: planın istediği kanıt ve bulunan karşılığı, kaçan sınırlar, bilinmeyenler |
| [demos/](demos/README.md) | altı bütünleşik gösterimin raporları: hedefler, bulunanlar, kaçanlar, açık alanlar |
| [CHANGES.md](CHANGES.md) | var olan fonksiyonlarda değişen sayı, girdi ve imzalar |
| [DELIVERIES.md](DELIVERIES.md) | teslim edilen dilimler: kayıt, ilk koşudan önceki ve sonraki commit, ham kayıt, testler, kaçan sınırlar, karar |

Kıyaslar [science/benchmarks](../../science/benchmarks/README.md) altında dosya olarak duruyor ve `python -m toporlogy benchmarks` ile koşuluyor.

Her dilimin yöntemi, ilk koşudan önce yazılmış sınırları ve ölçülen sonucu `docs/foundations/prereg/FD_*.md` içindedir; `FD_C03` planın C03 işidir. Planın iş kimlikleri eski DY, GA, RB ve WP kimliklerinin yerine geçmez; eşleme denetim sayfasındadır.

Buradaki hiçbir sonuç uçuşa uygunluk, güvenlik ya da sertifikasyon iddiası değildir.
