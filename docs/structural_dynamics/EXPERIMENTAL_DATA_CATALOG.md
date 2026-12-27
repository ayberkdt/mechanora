# Deneysel veri kataloğu

Bütün ölçüm verilerinin güncel ve denetlenen listesi: [DATASETS.md](../foundation_plan/DATASETS.md) (`science/datasets.yaml`). Bu sayfa titreşim programının ilk araştırmasını ve ED1 için kör tahmini saklar.

Erişim durumu 25 Aralık 2026. "Kapalı": bu oturumun ağ ayarı siteye izin vermiyor; veri açık olabilir.

| No | Veri | Ölçülen | Lisans | Kaynak | Durum |
|:---|:---|:---|:---|:---|:---|
| ED1 | Al 6082-T6 plaka, 260 × 246 × 1,5 mm, serbest kenar, 5 × 5 noktada çekiç darbesi, köşede ivmeölçer (Castro, TU Delft, v4) | 25 nokta için kuvvet ve ivme geçmişi, 3,84 s | CC BY 4.0 | [10.5281/zenodo.7758683](https://doi.org/10.5281/zenodo.7758683); kayıt sayfası okundu | **kapalı** (zenodo.org, 403). Kör tahmin DY8 içinde kaydedilir |
| ED2 | Dört cıvatalı Al plaka, cıvata torku değişirken bütün yüzeyde FRF | yer değiştirme/kuvvet FRF'leri | sayfada görülmedi | [10.5281/zenodo.20038951](https://zenodo.org/records/20038951), [arXiv 2609.05378](https://arxiv.org/pdf/2609.05378); yalnız özet tablosu görüldü | kapalı |
| ED3 | 10 düz ve 20 basamaklı konsol plaka (PLA, alüminyum) | modal test, üç boyutlu ölçüler, çekme deneyi | sayfada görülmedi | [10.17632/8jxw5533py.2](https://data.mendeley.com/datasets/8jxw5533py/2); yalnız arama özeti | bakılmadı |
| ED4 | Hawk T1A uçağı, tam ölçek modal test | ivme, kuvvet, FRF | sayfada görülmedi | [arXiv 2310.04478](https://arxiv.org/html/2310.04478v1); yalnız özet | bakılmadı |
| ED5 | Esnek kanat yer titreşim testi (Cranfield) | FRF | sayfada görülmedi | [10.17862/cranfield.rd.19077023](https://doi.org/10.17862/cranfield.rd.19077023); yalnız arama özeti | bakılmadı |
| ED6 | Depodaki ölçümler: IM7/8552 katman ve açık delik, IN625 | durağan | kayıtlarında | `examples/foundations/measured/` | kullanılıyor; dinamik değil |

**ED1 neden öncelikli:** geometri, malzeme, ölçüm düzeni ve ham veri açık; yapı basit; sınır koşulu (serbest) mesnet belirsizliği taşımıyor. Bilinmeyenler: ivmeölçerin kütlesi (sayfada yok), gerçek elastisite modülü (70 GPa anma değeri), iplerin etkisi.

**ED1 için kör tahmin (25 Aralık 2026, DY8, `docs/olcumler/ed1_kor_tahmin.py`).** Kayıttaki anma değerleriyle (70 GPa, 0,33, 2700 kg/m³), ivmeölçerin kütlesi olmadan, 64 × 64 facet; ayrıklaştırma hatası ilk on iki modda en çok %0,4. Karşılaştırma: **NOT VERIFIED**. Veriye ulaşan kişi bu tabloyu değiştirmeden karşılaştırmalı; tahmin edilen büyüklükler tek bir E ile ölçeklenir (f ∝ √E), bu yüzden asıl sınama frekansların **oranlarıdır**.

| Mod | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 | 11 | 12 |
|:---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| f (Hz) | 76,6 | 110,5 | 143,6 | 195,1 | 203,2 | 335,4 | 364,9 | 373,9 | 392,0 | 452,3 | 596,8 | 614,2 |
| f / f₁ | 1 | 1,443 | 1,875 | 2,547 | 2,653 | 4,379 | 4,764 | 4,881 | 5,117 | 5,905 | 7,791 | 8,018 |

**Eksik:** sönüm için sıcaklık ve frekans taramalı ölçüm, çok eksenli titreşim masası verisi, kusuru ölçülmüş silindir. Bunlar için açık veri aranmadı.
