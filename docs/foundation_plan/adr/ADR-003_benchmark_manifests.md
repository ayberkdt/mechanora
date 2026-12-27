# ADR-003: Kıyas bildirimleri `science/benchmarks` altında, sonuçları ayrı dosyada

Durum: kabul edildi, 26 Aralık 2026 (iş V02).

## Bağlam

Depoda üç kayıt var: ön kayıtlar (insan okur), `configuration/catalog.py` içindeki kıyas listesi (hangi test neyi karşılaştırıyor) ve iddialar. Hiçbiri bir kıyasın **girdisini** (geometri, malzeme, yük, ağ dizisi, referans, ölçüt, yanlışlayıcı) makine-okur biçimde tutmuyor; bir kıyas ancak testi okuyarak yeniden kurulabiliyor.

## Karar

- Her kıyas `science/benchmarks/<kimlik>.yaml`: planın 04_VALIDATION/VERIFICATION_PROTOCOL.md içindeki şablonun alanları, birimleriyle. Sayının birimi yoksa, eşiğin gerekçesi yoksa, yanlışlayıcı yoksa ya da referansın türü ile iddia edilen kanıt düzeyi uyuşmuyorsa dosya reddedilir.
- Hesabı yapan fonksiyon paketin içinde (`execution/benchmark_cases.py`), adı bildirimde. Bildirim hangi sayıları vereceğini söyler; fonksiyon referansı bilmez.
- Sonuçlar bildirimin içine yazılmaz: `science/benchmarks/results/<kimlik>.json` koşuların listesidir, yalnız eklenir. Her koşu bildirimin özetini taşır; bildirim sonradan değişirse eski koşu "başka bir bildirime ait" görünür. Başarısız koşu silinmez.
- `python -m toporlogy benchmarks` listeler, denetler, koşar.
- `configuration/catalog.py` kıyas listesi testlerin dizini olarak kalır; bildirimler oraya bir satırla bağlanır.
- Kanıt düzeyi (E1–E5) referansın türünden çıkar: kapalı biçim ve üretilmiş çözüm E2, bağımsız kod ve yayımlanmış sayısal sonuç E3, ölçüm E4. Uydurma malzeme verisiyle yapılan kıyas E2'yi geçemez.

## Neden pakette değil

Bildirimler kütüphanenin değil deponun kanıtıdır (`science/claims` gibi); kurulu pakette kıyas komutu bildirim klasörünü argüman olarak alır.
