# Mechanora Foundation Programme — Start here

12 iş paketi · 84 bağımlılık kontrollü görev · 18 analitik benchmark önerisi · 14 bağımsız/deneysel benchmark adayı · 6 bütünleşik demonstrasyon.

1. [Programı oku](00_START/README.md).
2. [Ajanına verilecek ana prompt](00_START/MASTER_PROMPT.md).
3. [Baz repo ve öncelikli boşluklar](01_ARCHITECTURE/BASELINE_AND_GAPS.md).
4. [Ortak hesaplama mimarisi](01_ARCHITECTURE/ARCHITECTURE_CONTRACT.md).
5. [Yol haritası ve kapılar](03_EXECUTION/ROADMAP_AND_GATES.md).
6. [Teknik iş paketleri ve görev sırası](06_BACKLOG/INDEX.md).
7. [Doğrulama protokolü](04_VALIDATION/VERIFICATION_PROTOCOL.md) · [Benchmark kataloğu](04_VALIDATION/BENCHMARKS.md).
8. [Bütünleşik demonstrasyonlar](05_DEMOS/INTEGRATED_DEMONSTRATORS.md).
9. [Kaynak kayıtları](07_REFERENCES/SOURCE_REGISTER.md).

## Ajan oturumuna başlangıç mesajı
"ZIP içindeki 00_START/MASTER_PROMPT.md dosyasını ana talimat olarak kullan. START_HERE.md, mimari sözleşme ve görev manifestini oku. Mevcut repoyu güncel HEAD üzerinden audit et; önce G0, ardından G1. Mevcut fonksiyonları tekrar yazma. Her iş dilimini preregistered kabul kriteri, çalışan testler, kanıt kayıtları ve açık sınırlamalarla tamamla. İlgili gate'i geçmeden yeni fizik dallarına atlama."

## Dosyalar
- tasks.json: bir program tarafından okunabilen manifest. Antevia formatı değildir.
- tasks.csv: aynı görevlerin sıralı insan-okunabilir tablosu (UTF-8 BOM).
- check_plan.py: planın dosya/bağımlılık/kapı bütünlüğünü kontrol eder. Mevcut repo testlerini çalıştırmaz.
- README/Markdown paketleri: matematiksel kapsam + uygulanabilir iş dilimleri ve kabul ölçütleri.

**Durum:** Bu arşiv plan ve kabul sözleşmelerinden oluşur. Yöntemler çalıştırılmadı; deneysel kanıt, sayısal sonuç veya yayın özgünlüğü iddiası içermez. Eşikleri iş diliminin gerçek koşullarına göre ilk testten önce kaydet. Yetenek matrisi ve kaynak okuma seviyesi gerçek repo/deney sonuçlarına göre güncellenmelidir.
