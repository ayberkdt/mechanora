# ADR-002: Ortak yapı sözleşmesi, `ElasticModel` örnek alınarak

Durum: kabul edildi, 26 Aralık 2026 (iş C01).

## Bağlam

Aynı parça bugün dört ayrı yoldan anlatılıyor:

| Dünya | Nesne | Bilinmeyenler | Koşullar | Yük durumu |
|:---|:---|:---|:---|:---|
| ızgara (tasarım) | `Domain` + `Elasticity` / `Modal` | düğüm × boyut | sabit serbestlikler, `boundary/constrained.py` | sütunlar |
| genel ağ (parça analizi) | `ElasticModel` | düğüm × boyut + referans noktaları + cıvata | C u = d, u = T z + u₀ | adlı |
| kabuk | `LaminatedShell` | düğüm × 6 | sabit serbestlikler, eğik eksen | sütunlar |
| dinamik | `StructuralModel` | indirgenmiş | yalnız seçim | yok |

Kiriş, eksenel simetri, akustik ve parça birleştirme (CMS) eklenince bu sayı artacak. Plan "ikinci bir paralel API oluşturma; mevcut modülün kapsamını genişlet veya tek bir açık adaptör ekle" diyor.

## Seçenekler

1. `StructuralModel`'i büyütmek: dinamik zaten kullanıyor, ama yalnız indirgenmiş K'yi taşıyor; tepki ve denge hesabı için bütün K, bağ için T, yük için sütun adları gerekirdi. Bir çözücü girdisi bir modele dönüşürdü.
2. Yeni bir model sınıfı yazıp her şeyi ona taşımak: büyük yeniden yazım; plan bunu açıkça dışarıda bırakıyor.
3. `ElasticModel`'in zaten verdiği dört cevabı (`stiffness`, `mass`, `loads`, koşullar) bir **protokol** yapmak; ötekilere ince bir uyarlayıcı.

## Karar

Üçüncüsü. `fem/structure.py`:

- `Unknowns`: bir tür bilinmeyen (yer değiştirme, dönme, kısalma, basınç, sıcaklık), bileşenleri, yerleri, ilk numarası ve boyutu (`"length"`, `"force/length^2"`; `configuration/units.py` ile aynı dil). Sıra düğüm öncelikli kalır.
- `LinearStructure` (Protocol): `unknowns()`, `stiffness()`, `mass()`, `loads()`, `reduce(cases)` → `Reduction` (u = T z + u₀), `kind` (matrisin sınıfı), `fingerprint()`.
- `ElasticModel` protokolü doğrudan sağlar; ızgara için `GridStructure`, katmanlı kabuk için `ShellStructure` uyarlayıcıdır. Yeni aileler (kiriş) protokolü doğrudan yazar.
- `structural_model(...)` protokolü sağlayan her nesneyi dinamiğe çevirir; dinamiğin desteklemediği koşul (seçim olmayan T) açık hatayla reddedilir, D01 işine kadar.
- `check_structure(...)`: malzeme yasalarının `check_law` denetiminin eşi. Simetri, rijit hareketlerde sıfır kuvvet, her yönde aynı kütle, koşulların sağlanması, sanal iş, özetin duyarlığı.
- Özet (`core/fingerprint.py`): sayı dizilerinin, adların ve sayıların platformdan bağımsız SHA-256'sı. Aynı model aynı özeti verir; bir yük, bir düğüm ya da bir malzeme değişince özet değişir.

Çekme pozitiftir, küçük şekil değiştirme ε = sym ∇u, Voigt sırası `core/tensor.py`'dedir; hiçbiri değişmiyor.

## Yapılmayanlar

- `ElasticModel`, `Domain`, `Elasticity`, `LaminatedShell` imzaları değişmez.
- Doğrusal olmayan denge için var olan `Linearization` / `NewtonProblem` (`solvers/newton.py`) sözleşmesi ve malzeme durumu için `StateStore` kalır: planın `Operator` (R, teğet) ve `State` satırları zaten bunlardır.
- Planın YAML taslağındaki analiz grafiği (DAG) kurulmuyor; mevcut dosya biçimi T02 işinde genişler, kendi ADR'siyle.

## Geri dönüş

Protokolü kullanan yeni kod yalnız `fem/structure.py` üzerinden bağlanır; dosya silinirse var olan yollar etkilenmez.
