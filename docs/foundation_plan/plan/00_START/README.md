# Mechanora — Computational Mechanics Foundation Programme
**Sürüm:** 1.0 · **Tarih:** 26 Aralık 2026 · **Baz:** ayberkdt/mechanora, main, 4a26224ee376cbd015247e2c32cbe06b39e7c207 (PR #35).

Bu paket bir geliştirme sözleşmesidir; implementasyon veya deney sonucu değildir. Hedef, mevcut toporlogy Python paketini koruyarak genel amaçlı, doğrulanabilir, türevlenebilir hesaplamalı mekanik ve tasarım platformu geliştirmektir. Özelleşmiş makale projeleri bu programın önüne geçmez.

## Başlamak için
1. `00_START/MASTER_PROMPT.md` dosyasını kodlama ajanına ver. ZIP'in tamamını çalışma bağlamına ekle.
2. `01_ARCHITECTURE/BASELINE_AND_GAPS.md` ve `ARCHITECTURE_CONTRACT.md` ile gerçek repo durumunu uyuştur.
3. `03_EXECUTION/ROADMAP_AND_GATES.md` ve `06_BACKLOG/tasks.json` üzerinden bağımlılıkları takip et.
4. Her iş paketinin `02_WORK_PACKAGES/` içindeki teknik sözleşmesini oku. Bir anda bir kabul edilebilir dilim uygula.
5. `04_VALIDATION/VERIFICATION_PROTOCOL.md` ve `BENCHMARKS.md` içindeki kabul mekanizmasını her dilime uygula.
6. `05_DEMOS/INTEGRATED_DEMONSTRATORS.md` ile modüllerin birlikte çalıştığını göster.
7. `07_REFERENCES/SOURCE_REGISTER.md` içindeki kaynaklardan yalnızca gerçekten incelenmiş olanları bilimsel iddia olarak kullan.

## Öncelik
- P0: güvenilir hesaplama, FEM, malzeme, statik ve doğrusal olmayan mekanik, doğrulama.
- P1: mukavemet, kompozit, dinamik, hız ve gerçek parça analizi.
- P2: akustik, aeroelastisite, termo-mekanik bağlaşım.
- P3: bütünleşik tasarım ve mühendislik gösterimleri.

## Kurallar
- Yeni bir yöntem için ikinci bir paralel API oluşturma. Doğrulanmış kodu yeniden yazma. Mevcut modülün kapsamını genişlet veya tek bir açık adaptör ekle.
- Test sayısını başarı metriği yapma. Bağımsız referans, hata, yakınsama, ölçüm ve çalıştırılabilir uçtan uca kullanım temel ölçütlerdir.
- Bir yöntem yanlışsa, hata durumunu raporla; toleransı sonradan genişletip geçirme. Üretim/airworthiness uygunluğu iddiası yoktur.
- Bu program deneysel veri erişimi, kaynak izinleri, bağımsız çözücü kurulumları ve hesaplama bütçesine bağlıdır. Önerilen eşikler araştırma hedefidir; güvenlik sertifikası değildir.
- Çıktıdaki görev kimlikleri yeni iş paketlerine aittir; eski DY, GA, RB, WP01–WP17 kimliklerinin yerine geçmez. Eşleme başlangıç audit'inde yapılır.
