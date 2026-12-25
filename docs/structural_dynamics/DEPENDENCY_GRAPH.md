# Bağımlılık grafiği

## Dilimler

```mermaid
graph LR
  DY1[DY1 kütle dağılımı] --> DY2[DY2 dönme]
  DY1 --> DY3[DY3 esnek cismin rijit hareketi]
  DY4[DY4 sayılmış özdeğerler] --> DY6[DY6 pertürbasyon]
  DY4 --> DY7[DY7 çözücü karşılaştırması]
  DY3 --> DY8[DY8 modal analiz]
  DY4 --> DY8
  DY6 --> DY9[DY9 mod kimliği]
  DY8 --> DY9
  DY5[DY5 karesel özdeğer] --> DY10[DY10 sönüm]
  DY5 --> DY12[DY12 rezonans]
  DY8 --> DY11[DY11 frekans yanıtı]
  DY10 --> DY11
  DY11 --> DY12
  DY11 --> DY13[DY13 uyarlamalı tarama]
  DY9 --> DY14[DY14 rezonansa dayanıklı tasarım]
  DY12 --> DY14
  DY2 --> DY15[DY15 zaman integrasyonu]
  DY11 --> DY16[DY16 çok eksenli rastgele]
  DY3 --> DY17[DY17+ rotor]
  DY5 --> DY17
  DY16 --> DY18[DY18+ yorulma]
```

## Modüller ve katmanlar

Katman kuralı `test_architecture.py` içinde: `core` yalnız `core`'u, `solvers` `core`'u, `fem` ikisini çağırır; tasarım yanıtları `optimization` içindedir.

| Katman | Yeni modül | Dayandığı |
|:---|:---|:---|
| `core` | `mass_properties` (genişler), `rigid_motion`, `damping`, `cross_spectrum` | `tensor`, `viscoelastic`, `random_vibration` |
| `solvers` | `eigen_count`, `polynomial_eigen`, `eigen_derivatives`, `eigen_methods`, `transfer_function`, `time_integration` | `eigen`, `supernodal`, `ordering` |
| `fem` | `body_motion`, `modal_analysis` | `modal`, `mesh.problem`, `laminated_shell`, `base_motion` |
| `optimization` | `mass_responses` ve `mode_tracking` (genişler), `resonance` | `dynamics`, `responses` |

Matris düzeyindeki modüller (K, M, C) sonlu eleman bilmez; bu yüzden ızgara, genel ağ ve kabuk aynı kodu kullanır.
