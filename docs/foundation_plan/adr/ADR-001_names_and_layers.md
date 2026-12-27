# ADR-001: Adlar ve katmanlar değişmiyor

Durum: kabul edildi, 26 Aralık 2026 (iş V01).

## Bağlam

Depo artık `mechanora` adını taşıyor. Plan iki yerde "mevcut Python paket adını koru" diyor ve kavramsal bir katman resmi çiziyor; "mevcut import sınırlarını bozan yeni klasörler kurmadan ADR ile önce karşılaştır" kuralını koyuyor.

## Karar

1. Paket, komut ve `import` adı `toporlogy` kalır. Belgelerde deponun adı mechanora, kütüphanenin adı toporlogy olarak geçer.
2. Planın katmanları depodaki katmanlara şöyle oturur; yeni klasör açılmaz.

| Planda | Depoda | Not |
|:---|:---|:---|
| configuration / execution | `configuration`, `execution` | aynı |
| optimization / optimizers | `optimization`, `optimizers`, `design` | aynı |
| physics | `fem` (genel ağ: `fem/mesh`) | akustik ve aeroelastik modüller de `fem` altına girer; ağdan bağımsız olanları (tipik kesit, Theodorsen fonksiyonu) `core` altına |
| elements / assembly & constraints | `fem/mesh`, `boundary` | aynı |
| materials | `core` (yasalar), `optimization/material_*` (kartlar, uydurma) | yasalar taşınmıyor: 45 iddianın özeti dosya adına bağlı |
| core | `core`, `geometry`, `solids` | alan ve bilinmeyen tanımı yeni: [ADR-002](ADR-002_common_structure.md) |
| solvers | `solvers` | aynı |
| science / evidence | `science`, `configuration/claims.py` | aynı |

3. `tests/toporlogy/test_architecture.py` içindeki izin tablosu değişmez. Bir dilim yeni bir bağımlılık isterse kendi ADR'si olur.

## Sonuçları

Kullanıcının betikleri ve kaydedilmiş koşuları çalışmaya devam eder. İki ad (depo ve paket) yan yana yaşar; README bunu bir cümleyle söyler.
