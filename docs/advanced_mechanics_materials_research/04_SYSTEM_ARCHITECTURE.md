# 04 — Sistem mimarisi

Mevcut katman düzeni korunur. Eklenen şey altı küçük sözleşme ve bunların arkasındaki modüllerdir; hiçbir paket yeniden yazılmaz.

**Kanıt etiketleri.** [K] kaynak okundu, hangi bölümü olduğu yazılı · [R] depoda uygulanmış ve test edilmiş · [T] bu paketin prototipinde ölçüldü ya da burada türetildi · [G] genel bilgi; uygulamadan önce kaynağından doğrulanacak · [A] yalnız özet ya da arama sonucu görüldü. P01–P21 prototipleri `prototypes/`, iş kimlikleri `schemas/research_tasks.json` içindedir.

## 1. Genel görünüm

Yeşil: var. Sarı: eklenecek ya da genişleyecek. Mavi: dış ve isteğe bağlı. Kaynak: [`diagrams/architecture.mmd`](diagrams/architecture.mmd).

```mermaid
flowchart TB
  classDef var fill:#dfeee3,stroke:#3b7a57,color:#1b1b1b
  classDef yeni fill:#fff3d6,stroke:#b7791f,color:#1b1b1b
  classDef dis fill:#e8eaf6,stroke:#4a5699,color:#1b1b1b
  subgraph girdi["Girdi"]
    YAML["YAML: model, tasarım, kısıt"]:::var
    KART["Malzeme kartı 1 → 2<br/>22 künye alanı, 5 veri türü"]:::yeni
    HAM["Ham deney dosyası<br/>TestRecord + SHA-256"]:::yeni
  end
  subgraph core["core — malzeme noktası (NumPy, FE bilmez)"]
    TENS["Tensör ve spektral işlemler"]:::var
    SOZ["Malzeme sözleşmesi<br/>evaluate, state, enerji"]:::var
    VJP["Türev sözleşmesi: vjp"]:::yeni
    LOG["LogStrain köprüsü"]:::yeni
    YASA["28 model + yeni yasalar<br/>katman hasarı, viskoplastik Chaboche, tek kristal"]:::yeni
  end
  subgraph fem["fem — ayrıklaştırma"]
    IZG["Düzenli ızgara: elastik, burkulma, modal, büyük yer değiştirme"]:::var
    AG["Genel ağ: ElasticProblem, HistoryProblem"]:::var
    OPR["PhysicsOperator protokolü"]:::yeni
    KAB["Katmanlı kabuk"]:::yeni
    ARA["Arayüz, temas → mortar"]:::yeni
    RVE["RVEModel (FE²)"]:::yeni
    FAZ["Faz alanı"]:::var
  end
  subgraph solvers["solvers"]
    NEWT["Newton: öngörücü, çizgi arama, yol izleme"]:::var
    DIR["Süper düğümlü Cholesky + koordinat tabanlı eleme sırası"]:::yeni
    MG["Çok ızgara: ızgara → genel ağ"]:::yeni
  end
  subgraph opt["design + optimization + optimizers"]
    STUDY["Study, yanıtlar, kısıtlar"]:::var
    HADJ["Genel geçmiş adjointi"]:::yeni
    OLAY["Olay etiketi: düzgün, kırık, sıçrama"]:::yeni
    OPTM["OC, MMA, GCMMA, SiMPL, artırılmış Lagrange"]:::var
  end
  subgraph kanit["Kanıt"]
    KAT["Katalog, ön kayıt, hata kütüğü"]:::var
    KRS["Deneyle karşılaştırma: E ve u_val"]:::yeni
    SAC["Saçılım: işlemci yolları, bozucular"]:::yeni
  end
  subgraph dis["Dış, isteğe bağlı"]
    UNC["Uncertis: kalibrasyon, UQ, güvenilirlik"]:::dis
    YKN["YKN: iddia zinciri"]:::dis
    ORA["NEML, scikit-fem, CalculiX, DAMASK"]:::dis
  end
  YAML --> STUDY
  HAM --> KART --> YASA
  TENS --> LOG --> SOZ
  YASA --> SOZ --> AG
  YASA --> VJP --> HADJ
  SOZ --> RVE --> AG
  IZG --> OPR
  AG --> OPR
  KAB --> OPR
  ARA --> AG
  AG --> NEWT --> DIR
  IZG --> MG
  OPR --> STUDY
  HADJ --> STUDY
  OLAY --> STUDY
  STUDY --> OPTM --> SAC
  FAZ --> KRS
  STUDY --> KRS
  KART --> UNC
  UNC --> KRS
  ORA --> KAT
  KAT --> YKN
  KRS --> YKN
```

## 2. Değişmeyen kurallar

| Kural | Bugün nerede korunuyor |
|---|---|
| `core` FE bilmez; `fem` optimizasyon bilmez | `tests/toporlogy/test_architecture.py` |
| Malzeme güncellemesi saftır: committed durum değişmez | `docs/foundations/MATERIAL_CONTRACT.md` |
| Fizik birimleri SI; birim modüllü eski yol ayrı | `material_contract` |
| Uyumsuz birleşim çalışmaz, nedeni söylenir | `configuration/catalog.py` |
| Yeni ve doğrulanmamış seçenek varsayılan olmaz | kural, her iş paketinde |
| Kayıtlı bit düzeyi sonuç, referans ortamında aynı kalır | `test_baseline.py` |

## 3. Altı sözleşme

### 3.1 Malzeme sözleşmesi (var, üç isteğe bağlı öznitelik eklenir)

```python
class ConstitutiveModel(Protocol):
    kinematics: Literal["small", "finite"]
    def initial_state(self, n: int) -> dict[str, np.ndarray]: ...
    def evaluate(self, kin, params, committed, request) -> MaterialResponse: ...
    # isteğe bağlı
    thermo: Literal["gsm", "nonassociated", "dissipation_only"]      # WP02-T5; simetrik teğet beyanı da buradan
    validity: Mapping[str, tuple[float, float]]                       # WP02-T1
    def vjp(self, kin, params, committed, *, stress_bar, state_bar) -> VJPResult: ...    # WP15-T2
```

Bütün modeller tek kalıba zorlanmaz. `thermo` alanı, genelleştirilmiş standart malzemeye uymayanı açıkça ayırır.

### 3.2 Fizik operatörü (yeni protokol, WP11-T2)

Yanıtların ızgaraya değil şu yüzeye bağlanması: `solve`, `stress_matrix`, `geometric_stiffness`, `mass`, `filter_weights`. Izgara sınıfları bugünkü hızlı kodlarıyla uygular; hiçbir yanıt "ızgara mı ağ mı" diye sormaz. Kabul ölçütü ızgara süresinin ±%2 içinde kalması.

### 3.3 Olay etiketi (yeni, WP15-T4)

Her yanıt değeriyle birlikte `Smoothness(label, events)`. Sıçramada türev istemek hatadır, uyarı değil.

### 3.4 Deney kaydı (yeni, WP14-T1/T2)

`TestRecord`: koşullar, birim, kaynak, SHA-256, rol (kalibrasyon ya da doğrulama). Rol bir kez yazılır; aynı kayıt iki rol taşıyamaz.

### 3.5 Kanıt düğümü (yeni, WP16-T1)

Katalog ve testlerden **üretilen** YKN notu. Elle ikinci bir katalog tutulmaz. Durum (`grounded`, `incomplete`, `stale`) hesaplanır, yazılmaz.

### 3.6 Sonuç türü etiketi (yeni, WP06)

`resolved`, `reduced`, `surrogate`. Mikro ölçekten gelen her sayı bu etiketle rapora kadar gider.

## 4. Yeni ve genişleyen modüller

| Modül | Durum | İş | Satır sınıfı |
|---|---|---|:---:|
| `core/log_strain.py` | yeni | WP01-T1 | S |
| `core/viscoplastic_chaboche.py` | yeni | WP02-T3 | M |
| `core/ply_damage.py` | yeni | WP03-T3 | L |
| `core/strength_surface.py` | yeni | WP04-T2 | S |
| `core/crystal_plasticity.py`, `core/polycrystal.py` | yeni | WP05-T1 | L |
| `core/multiaxial_fatigue.py` | yeni | WP08-T1 | M |
| `core/shock.py` | yeni | WP12-T1 | S |
| `core/test_data.py` | yeni | WP14-T2 | S |
| `fem/laminated_shell.py`, `fem/shell_buckling.py` | yeni | WP03-T1, WP09-T4 | L, M |
| `fem/operator.py` | yeni | WP11-T2 | M |
| `fem/mesh/rve.py` | yeni (P07'den) | WP06-T1 | M |
| `fem/mesh/mortar.py`, `fem/mesh/pretension.py` | yeni | WP10-T1, T3 | L, S |
| `fem/mesh/crack_growth.py` | yeni | WP04-T6 | M |
| `fem/mesh/build_up.py` | yeni | WP13-T1 | M |
| `optimization/history_adjoint.py`, `optimization/events.py` | yeni | WP15-T1, T4 | L, S |
| `optimization/stability.py`, `optimization/fatigue.py`, `optimization/laminate_design.py` | yeni | WP09-T2, WP08-T5, WP03-T6 | M |
| `optimization/uncertis_bridge.py`, `configuration/evidence.py` | yeni, ince | WP14-T3, WP16-T1 | S |
| `fem/mesh/history.py`, `fem/mesh/kernels.py`, `fem/mesh/linear.py`, `solvers/ordering.py` | değişiklik | WP09-T1, WP11-T1, T3, WP17-T5 | S |
| `core/phase_field.py`, `core/cohesive.py`, `core/johnson_cook.py`, `design/interp.py`, `optimization/rom.py`, `optimization/material_cards.py` | genişletme | WP04-T1, WP03-T4, WP02-T2, WP07-T1, WP06-T2, WP14-T1 | S–M |

Yeni üst düzey paket açılmıyor.

## 5. Veri akışı: ölçümden tasarıma

```text
ham dosya → TestRecord(kalibrasyon) → kalibrasyon + profil → kart 2 {θ, kovaryans, geçerlik}
                    └ TestRecord(doğrulama) ───────────────→ karşılaştırma {E, u_val, kapsam}
kart 2 → model → HistoryProblem / kabuk / RVE → Study yanıtı {değer, türev, olay etiketi}
Study → tasarım → bağımsız ağ → son denetim → rapor {pay, model, doğrulama düzeyi, saçılım}
```

## 6. Kart, tane ve yapı arasındaki köprü

```text
kart {alaşım, doku, kristal parametreleri}
   ├─ CrystalPlasticity ─ TaylorPolycrystal ─ HistoryProblem          (çözülmüş, pahalı)
   ├─ Hill48 / Yld2004 katsayısı ─ HistoryProblem                      (hızlı, doku evrimi yok)
   └─ RVEModel ─ HyperReducedRVE ─ HistoryProblem ya da Study          (mikro geometri)
```

Üç yol aynı makro yükte karşılaştırılır; fark rapora yazılır.

## 7. Bağımlılıklar

| Tür | Paket | Neden |
|---|---|---|
| Zorunlu, değişmiyor | NumPy, SciPy, PyTorch, PyYAML ve mevcutlar | — |
| İsteğe bağlı, çalışma zamanı | Uncertis (BSD-3), pycalphad (MIT), PyAMG (MIT) | istatistik, özellik, önkoşul |
| Yalnız geliştirme ve CI | YKN (BSD-3), NEML (MIT), scikit-fem (BSD-3) | kanıt ve bağımsız kod |
| Ayrı süreçte çalıştırılır, içe aktarılmaz | CalculiX (GPL-2), DAMASK (AGPL-3), topoptlab (GPL-3) | lisans uyumu |

Toporlogy'nin kendi lisansı bugün "all rights reserved". Dış katkı, JOSS başvurusu ve GPL araçlarla karşılaştırma yayını için bu bir engel; karar kullanıcınındır (`15` numaralı belge, Bölüm 5).

## 8. Güncellenmesi gereken mevcut kararlar

1. `docs/mimari_plan.md` Bölüm 5: "yapısız ağda optimizasyon" satırı. `optimize_mesh` var ve WP11-T2 bunu genişletiyor; karar ya geri alınmalı ya gerekçesi yazılmalı.
2. Aynı bölümde MPI: karar geçerli kalıyor (WP17).
3. `DirectSolver("auto")`: PARDISO yoksa `cholesky`'ye geçmek 103 155 serbestlikte 4 kat hız getiriyor [T], ama bit düzeyi kayıtları değiştiriyor.

## 9. Geriye uyum

- Kart sürüm 1 okunmaya devam eder; eksik alanlar `NOT RECORDED` görünür.
- `HistoryProblem.step` imzası genişler; eski çağrılar aynı sonucu verir ya da seçenek kapalı başlar.
- Eski YAML dosyaları aynı tasarımı verir. Kafeste yeni varsayılan (yönlü rijitlik) yalnız sürüm notuyla ve eski seçenek korunarak gelir.
