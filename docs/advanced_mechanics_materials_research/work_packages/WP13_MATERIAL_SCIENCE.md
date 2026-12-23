# WP13 — Klasik bünye modellerinin ötesinde malzeme bilimi

**Kanıt etiketleri.** [K] kaynak okundu, hangi bölümü olduğu yazılı · [R] depoda uygulanmış ve test edilmiş · [T] bu paketin prototipinde ölçüldü ya da burada türetildi · [G] genel bilgi; uygulamadan önce kaynağından doğrulanacak · [A] yalnız özet ya da arama sonucu görüldü. P01–P21 prototipleri `prototypes/`, iş kimlikleri `schemas/research_tasks.json` içindedir.

**Karar.** Listedeki 28 konudan yalnız biri şimdi alınıyor: eklemeli imalat artık gerilmesi. Talebi var (braket ve kafes demonstratörleri), açık deney verisi var (AM-Bench) ve kodun yarısı depoda (`cure_slab`, `nonlinear_heat`). pycalphad veri kaynağı olarak bağlanabilir. Şekil hafızası talep doğana kadar bekler. Geri kalanı alınmıyor; gerekçesi aşağıda konu konu yazılı.

## 1. Problemin tanımı

Bu alanlar etkileyici oldukları için kolayca plana girer. Süzgeç üç sorudur: (1) Toporlogy'nin tasarladığı bir parçanın kararını değiştirir mi? (2) Açık, lisansı uygun ölçüm var mı? (3) Var olan bir araç bunu zaten yapıyor mu? Üçüne de olumlu cevap yoksa konu alınmaz.

**Ölçek ayrımı:**

| Ölçek | Ne hesaplar | Toporlogy'nin işi |
|---|---|---|
| DFT (atom, 10⁻¹⁰–10⁻⁹ m) | elastik sabit, faz enerjisi | yok; sonuç tablo olarak karta girer |
| Moleküler dinamik (10⁻⁹–10⁻⁷ m, ns) | dislokasyon hareketliliği, arayüz | yok; LAMMPS yeniden yazılmaz |
| Termodinamik (CALPHAD) | faz oranı, çözünürlük, c_p | pycalphad ile **girdi**. OpenCalphad aynı hesabı yapar; Python'dan doğrudan çağrıldığı için pycalphad seçildi |
| Mikro yapı (10⁻⁷–10⁻⁴ m) | tane büyümesi, çökelti | yok; yalnız çıktı (tane boyu, doku) alınır |
| Sürekli ortam (> 10⁻⁵ m) | gerilme, akma, kırılma, sürünme | **bütün program** |

## 2. Depodaki karşılığı

| Kimlik | Yetenek | Sınıf | Kod, test, belge | Not |
|---|---|:---:|---|---|
| C140 | Kür, kristallenme ve plakada artık gerilme | 4, 6 | `core/cure.py:KamalSourour`<br>`fem/mesh/cure_slab.py:CureSlab`<br>+1<br>`test_cure.py`<br>+2<br>`foundations/CURE_AND_CRYSTALLISATION.md`<br>+1 | — |
| C141 | Kararlı ve zamana bağlı ısı, akış, birleşik ısı geçişi tasarımı | 5 | `fem/steady_heat.py:SteadyHeat`<br>`fem/transient_heat.py:TransientHeat`<br>+1<br>`test_steady_heat.py`<br>+2<br>`foundations/THERMAL_MATERIALS_DESIGN_STATUS.md` | Bu programın kapsamı dışında, bağımlılık olarak kullanılır. |
| C142 | Faz dönüşümü, şekil hafızası, gradyan plastisitesi, gözenekli ortam, AM artık gerilmesi | 7 | — | Yalnız sonuncusu için hem talep hem veri var. |
| C143 | Isıl-elastik ve termomekanik tasarım | 5 | `fem/thermoelastic.py:ThermoElasticPhysics`<br>`fem/thermomechanical.py:ThermoMechanicalPhysics`<br>`test_thermoelastic_study.py`<br>+1<br>`prereg/TMD_T4_thermomechanical.md` | Doğrusal elastik; ızgara. |
| C144 | Sıcaklığa bağlı özellikler, adyabatik ısınma, doğrusal olmayan ısı | 4, 3, 6 | `core/properties.py:PropertyFunction`<br>`core/thermomechanics.py:AdiabaticPerzyna`<br>+1<br>`test_properties.py`<br>+2<br>`foundations/TEMPERATURE_PROPERTIES.md`<br>+2 | Adyabatik ısınma malzeme noktasında. |

Sınıflar: 1 uygulanmış ve doğrulanmış; 2 uygulanmış, doğrulaması eksik; 3 yalnız malzeme noktası ya da bölge hesabı; 4 sonlu eleman analizi var, optimizasyon bağı yok; 5 optimizasyonda var, kapsamı sınırlı; 6 deneysel ya da endüstriyel doğrulama yok; 7 yok. Bütün referanslar `02_CURRENT_CAPABILITY_MATRIX.md` içinde.

## 3. Eksik olan yetenek

1. Katman katman eklenen malzemede artık gerilme ve çarpılma.
2. Bu gerilmenin son tasarımda başlangıç durumu olarak kullanılması (yorulma ve burkulma denetimi).
3. Bileşime bağlı özelliklerin izlenebilir aktarımı.

**Konu konu değerlendirme:**

| Konu | Karar değiştirir mi | Açık veri | Var olan araç | Sonuç |
|---|---|---|---|---|
| Eklemeli imalat artık gerilmesi, süreç çarpılması | evet | AM-Bench | kısmi (depo) | **al** (T1) |
| Kaynak artık gerilmesi | bazen | seçilmedi | aynı yöntem | T1'in kullanımı; ayrı iş yok |
| Faz dönüşümü, TRIP | hayır | — | MOOSE, DAMASK | alma |
| Şekil hafızası, martensit | yalnız eyleyicide | sınırlı | FEBio'da yok, literatür modeli var | talep doğunca (T3) |
| Allen–Cahn, Cahn–Hilliard, mikro yapı faz alanı | hayır | — | MOOSE | alma |
| Tane büyümesi, yeniden kristallenme | dolaylı | — | dış kod | alma |
| Çökelti kinetiği | dolaylı | — | pycalphad çevresi | yalnız veri (T2) |
| Kristal kusuru, dislokasyon yoğunluğu pekleşmesi | hayır | — | DAMASK, NEML | alma |
| Gradyan ve boyuta bağlı plastisite | yalnız < 50 µm duvarda | az | — | alma; WP04-T5 yeterli |
| Mikropolar (Cosserat) | kafeste ince parça | az | — | alma; önce WP07-T3 farkı ölçsün |
| Gerinim gradyanı, yerel olmayan elastisite | aynı | az | — | alma |
| Mikromorfik ortam | düzenlileştirme için | — | — | WP04-T5'te bir skaler alan olarak |
| Gözenekli ortam, Biot konsolidasyonu, hidromekanik | hayır | var | FEBio, MOOSE | alma |
| Isıl–kimyasal–mekanik | kompozit kürde | sınırlı | depoda var | geliştirme yok |
| Difüzyonla şişme | hayır | — | FEBio | alma |
| Hidrojen gevrekleşmesi | basınçlı kapta güvenlik sorusu | sınırlı | — | alma; kapsam dışı uyarısı |
| Oksidasyon | sıcak parçada ömrü keser | az | — | alma; WP08'de sınır olarak yazılır |

## 4. Matematiksel temel

**Doğal gerinim yöntemi.** Katman $k$ eklendiğinde yeni elemanlar gerilmesiz etkinleşir ve kendilerine bir öz gerinim $\varepsilon^*$ verilir:

$$\sigma=\mathbb C(\theta):\big(\varepsilon-\varepsilon_k^{act}-\varepsilon^p-\varepsilon^*\big),\qquad \varepsilon^*=\operatorname{diag}(\varepsilon^*_{\parallel},\varepsilon^*_{\perp},\varepsilon^*_z)$$

$\varepsilon_k^{act}$, elemanın etkinleştiği andaki yer değiştirmeden gelen gerinimdir; unutulursa yeni katman gerilmeli doğar. Tabladan kesme, bağın kaldırılması ve elastik (gerekirse plastik) geri dönüştür.

Üç sayı, tarama yönüne ve makine ayarına bağlıdır. Fiziksel sabit değil, **kalibre edilmiş süreç parametresidir**. Kalibrasyon ve doğrulama numuneleri ayrı olmak zorundadır.

**Şekil hafızası** (yalnız T3 açılırsa) [G]: dönüşüm gerinimi $\varepsilon^{tr}$, $\lVert\varepsilon^{tr}\rVert\le\varepsilon_L$; sürükleyici kuvvet $\sigma-\partial\psi/\partial\varepsilon^{tr}$. GSM sınıfına girer; sözleşme yeterlidir.

## 5. Literatür araştırması

| Kaynak | Başlık | Erişim | Bu pakete katkısı | Bağlantı |
|---|---|---|---|---|
| Lorentz ve Andrieux 1999 | A variational formulation for nonlocal damage models | yalnız künye | Yumuşama düzenlileştirmesi (WP04-T5). | [10.1016/S0749-6419(98)00057-6](https://doi.org/10.1016/S0749-6419(98)00057-6) |
| Wulfinghoff ve Böhlke 2015 | Gradient crystal plasticity including dislocation-based work-hardening and dislocation transport | yalnız künye | Gradyan genişletmesi (P3). | [10.1016/j.ijplas.2014.12.003](https://doi.org/10.1016/j.ijplas.2014.12.003) |
| NIST AM Bench 2022 | AM Bench 2022 Residual Elastic Strain, Residual Stress, and Part Deflection Measurements for IN718 3D Builds | arama özeti | WP13-T1'in doğrulama verisi. | [10.18434/mds2-2711](https://doi.org/10.18434/mds2-2711) |
| NASA | Guidance On Strength, Fatigue, and Fracture Control Requirements for Additively Manufactured Spaceflight Hardware | arama özeti | Eklemeli imalat parçasında dayanım, yorulma ve kırılma denetimi gerekleri; açılmadı. | [adres](https://standards.nasa.gov/structures-mechanical-systems) |
| Forest 2009 | Micromorphic approach for gradient elasticity, viscoplasticity, and damage | yalnız künye | Yumuşamanın düzenlileştirilmesi (WP04-T5). | — |
| Schwen ve diğerleri 2021 | A sublattice phase-field model for direct CALPHAD database coupling | yalnız künye | CALPHAD bağının MOOSE'da var olduğu; toporlogy'de tekrar edilmez. | [10.1016/j.commatsci.2021.110466](https://doi.org/10.1016/j.commatsci.2021.110466) |
| Ashrafi ve diğerleri 2016 | Theoretical and numerical modeling of dense and porous shape memory alloys accounting for coupling effects of plasticity and transformation | yalnız künye | Şekil hafızası modeli adayı (WP13-T3). | [10.1016/j.ijsolstr.2016.03.003](https://doi.org/10.1016/j.ijsolstr.2016.03.003) |

Erişim: yalnız künye — 5; arama özeti — 2. Hiçbir kaynağın tam metni baştan sona okunmadı; denklemler etiketleriyle verilmiştir.

## 6. Alternatif yöntemlerin karşılaştırması

| Yöntem | Girdi | Maliyet | Ne kaçırır | Karar |
|---|---|---|---|---|
| Doğal gerinim | üç sayı (kalibre) | katman grubu başına bir elastoplastik çözüm | geometriye bağlı ısı birikimi | **seçildi** |
| Isıl–mekanik, katman ölçeği | κ(θ), c_p(θ), σ_y(θ), güç | × 10–100 (beklenti) | erime havuzu | ikinci adım, yalnız doğal gerinim yetmezse |
| Erime havuzu ölçeği | lazer, buharlaşma | bir parça için olanaksız | — | alınmaz |
| Yalnız ölçülmüş artık gerilme alanı | XRD/nötron | yok | başka geometriye taşınmaz | girdi olarak desteklenir |

## 7. Önerilen algoritma

1. Ağ, yapım yönünde katman gruplarına bölünür (eleman yüksekliği ≥ 1 katman).
2. Her grup için: etkinleştir → $\varepsilon^*$ uygula → `HistoryProblem` adımı.
3. Tabladan kesme: taban bağları kaldırılır, tepkiler sıfıra indirilir.
4. Çıktı: çarpılma ve artık gerilme; son tasarım denetimlerine başlangıç gerilmesi olarak verilir.
5. Kalibrasyon: konsol/tarak numunesinin sehiminden en küçük kareler; belirsizlik Uncertis ile.

## 8. Pseudocode

```text
inherent_strain_build(mesh, groups, eps_star(layer), material):
    active ← ∅;  u ← 0;  state ← fresh
    for k, cells in enumerate(groups):
        active ∪= cells;  eps_act[cells] ← strain(u)[cells]              # born stress free
        solve equilibrium on active cells with ε − eps_act − ε*(k)       # Newton from WP09-T1
        commit state
    cut: release base constraints in N steps;  report springback
    return distortion, residual stress, plastic strain, eps_star with its calibration record
```

## 9. Modül ve API taslağı

```python
# fem/mesh/build_up.py (yeni)
class LayerActivation: ...                    # katman grubu, etkin küme, ε_act
def inherent_strain_build(problem, layers, eps_star, cut=None) -> BuildResult: ...
# core/properties.py (genişletme)
def from_pycalphad(db_path, components, phases, composition, temperatures) -> dict[str, PropertyFunction]: ...
```

pycalphad isteğe bağlı; yoksa işlev açık bir hata verir. Üretilen kart, veri tabanının adını, sürümünü ve bileşimi taşır; tür etiketi "literatür (hesaplanmış)".

## 10. Veri tipleri

Etkinlik maskesi (ne,) bool, ε_act (ne, ng, 3, 3), ε* (3,) ya da katman başına; sonuç: çarpılma (nn, 3), gerilme (ne, ng, 6).

## 11. Differentiability

Etkinleştirme sırası sabitse çözüm yola bağlı ama düzgündür; WP15-T1 adjointi uygulanabilir. Yapım yönü tasarım değişkeni olursa etkinleştirme sırası sıçrar: türev yoktur, yönler taranır. İlk sürümde tasarım bağı kurulmaz; yalnız son denetim.

## 12. Sayısal riskler

- Pasif elemanların küçük rijitliği (sessiz eleman yöntemi) çarpılmayı bozar; etkin olmayan serbestlikler sistemden çıkarılır.
- Katman gruplama: grup kalınlığı değişince ε* yeniden kalibre edilmelidir; kayıt grup kalınlığını taşır.
- Büyük çarpılmada küçük gerinim yetmez; köprü (WP01-T1) ile koşulur.

## 13. Parametre ve birim gereksinimleri

ε* (—), katman grup kalınlığı (m), ön ısıtma (K), σ_y(θ) ve pekleşme (Pa). IN718 için sıcaklığa bağlı akma eğrisi ayrı bir kaynaktan gelmek zorunda; bugün depoda yok.

## 14. Doğrulama problemleri

- Tek katman şeridi, sabit taban: gerilme $-E\varepsilon^*/(1-\nu)$ (iki eksenli kısıt).
- İki katmanlı kiriş kesilince eğrilik: Timoshenko bimetal formülü.
- AM-Bench 2022 IN718 kirişi: çarpılma ve gerinim alanı (10.18434/mds2-2711). Dosyalar henüz indirilmedi; hangi ölçümün kalibrasyona, hangisinin doğrulamaya ayrılacağı ön kayıtta yazılır.

| Kimlik | Problem | Karşılaştırılan | Referans | Eşiğin dayanağı | Durum |
|---|---|---|---|---|---|
| B30 | IN718 baskı kirişi | sehim, gerinim alanı | AM Bench 2022, 10.18434/mds2-2711 | ölçüm belirsizliği | planlı |

## 15. Beklenen yakınsama davranışı

Kapalı biçimlerde h². Katman grubu kalınlığı azaldıkça çarpılma birinci mertebeyle sabitlenir; ε* sabit tutulursa sabitlenmeyebilir ve bu, yöntemin bilinen sınırı olarak raporlanır.

## 16. Performans beklentisi ve ölçümü

20–50 grup × elastoplastik adım. WP11-T1 ve WP09-T1 olmadan 10⁴–10⁵ serbestlikte saatler sürer; bu yüzden onlardan sonra gelir. Ölçüm: grup başına süre ve toplam.

## 17. Bağımlılıklar

Başka paketlerden beklenen: WP01-T1 (Logaritmik gerinim köprüsü), WP02-T5 (Termodinamik künye), WP09-T1 (HistoryProblem'de teğet öngörücü, çizgi arama ve adım denetimi), WP14-T1 (Malzeme kartı 2), WP14-T2 (İlk ölçülmüş veri setleri). Bu paketin açtığı işler: WP18-T4.

## 18. Aşamalı uygulama planı

| İş | İçerik | Boyut (benzer iş: kod/test/test sayısı) | Önce | Grup | Puan | Kilometre taşı |
|---|---|---|---|:---:|---:|:---:|
| WP13-T1 | Eklemeli imalat artık gerilmesi: doğal gerinim yöntemi | M (cure_slab.py (383 satır)) | WP14-T2, WP09-T1 | P1 | 3.29 | M6 |
| WP13-T2 | pycalphad ile özellik aktarımı | S (properties.py (684 satır) kullanımı) | WP14-T1 | P2 | 2.98 | M7 |
| WP13-T3 | Şekil hafızalı alaşım modeli | M (C1–C2 Chaboche (388/599/24)) | WP01-T1, WP02-T5 | P2 | 2.73 | M7 |

Boyut, depoda bitmiş benzer bir dilimin satır sayısıyla verilir; takvim süresi verilmez.

## 19. Kabul ölçütleri

- **WP13-T1** — AM-Bench 2022 IN718 kiriş sehimi (10.18434/mds2-2711) ile karşılaştırma; kalibrasyon ve doğrulama verisi ayrı.
- **WP13-T2** — açık bir veri tabanıyla denge kesri; zorunlu bağımlılık olmaz.
- **WP13-T3** — kapalı biçim süperelastik çevrim; talep doğmadan başlanmaz.

## 20. Mimariye uyum

`build_up` bir sürücüdür; malzeme ve çözücü değişmez. `cure_slab` ile ortak nokta (öz gerinim, geri dönüş) `_newton.py`'de zaten paylaşılıyor.

## 21. Açık bilimsel sorular

- Doğal gerinim, geometriden geometriye ne kadar taşınır? AM-Bench'in iki geometrisi arasında sınanabilir.
- Topoloji optimizasyonunun ince çubukları ısı birikimini artırır; doğal gerinim yöntemi tam da bu geometrilerde mi başarısız oluyor?

## 22. Kapsam dışı

Tabloda "alma" yazan her konu. Özellikle: DFT, moleküler dinamik, mikro yapı faz alanı, hidrojen gevrekleşmesi ve gözenekli ortam. Basınçlı kap demonstratörü hidrojenle dolduruluyorsa kod bu etkiyi hesaplamaz ve bunu sonuç dosyasında yazar.
