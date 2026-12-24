# WP14 — Bünye modeli tanımlama ve deneysel veri

**Kanıt etiketleri.** [K] kaynak okundu, hangi bölümü olduğu yazılı · [R] depoda uygulanmış ve test edilmiş · [T] bu paketin prototipinde ölçüldü ya da burada türetildi · [G] genel bilgi; uygulamadan önce kaynağından doğrulanacak · [A] yalnız özet ya da arama sonucu görüldü. P01–P21 prototipleri `prototypes/`, iş kimlikleri `schemas/research_tasks.json` içindedir.

**Karar.** Deponun en zayıf halkası burası: sekiz malzeme kartının tamamı sentetik, hiçbir inelastik model ölçülmüş eğriyle karşılaştırılmamış. Üç iş var: kart şemasının ikinci sürümü, ilk iki ölçülmüş veri seti ve istatistik için Uncertis'e ince bir köprü. Yeni istatistik kodu yazılmaz; gereken her şey Uncertis'te var.

## 1. Problemin tanımı

Bir çözücü makine hassasiyetinde doğru olabilir ve yine de parçayı yanlış tahmin edebilir. Aradaki farkı yalnız ölçüm gösterir. Bugün toporlogy'de V (deneyle doğrulama) sütunu her satırda boş. Boşluğu doldurmak, yeni bir modelden daha fazla değer katar.

## 2. Depodaki karşılığı

| Kimlik | Yetenek | Sınıf | Kod, test, belge | Not |
|---|---|:---:|---|---|
| C150 | Malzeme kartları: sekiz model, birim denetimi, geçerlik kutusu | 6 | `optimization/material_cards.py:load_material_card`<br>`optimization/material_identification.py:ValidityBox`<br>`test_material_cards.py`<br>`foundations/MATERIAL_CARDS.md` | Kartların tümü sentetik; künyede kalite, test yöntemi, parti ve belirsizlik alanı yok. |
| C151 | Mühendislik malzemeleri: NIST yasaları, MIL-HDBK-5J değerleri | 6 | `core/material_data.py:EngineeringMaterial`<br>`core/material_data.py:DataSource`<br>+1<br>`test_material_data.py`<br>`prereg/TMD_T2_material_data.md` | Elastik ve dayanım değerleri; pekleşme, yorulma ve kompozit yok. |
| C152 | Parametre tanımlama ve tanımlanabilirlik | 6 | `optimization/identification.py:identify`<br>`optimization/material_identification.py:identifiability_report`<br>+1<br>`test_identification.py`<br>+1<br>`foundations/MATERIAL_IDENTIFICATION.md` | Yalnız sentetik veriyle sınandı. |
| C153 | Belirsizlik yayılımı, Sobol, vekil model, tasarım uzayı arama | 1 | `optimization/uq.py:sobol_indices`<br>`optimization/uq.py:propagate`<br>+3<br>`test_uq.py`<br>+3<br>`docs/vv_katalog.json` | Uncertis ile örtüşüyor; yeni istatistik burada büyütülmemeli. |
| C154 | Ölçülmüş inelastik ya da kırılma verisi | 7 | — | P13 ilk veri setiyle karşılaştırmayı gösterdi. |

Sınıflar: 1 uygulanmış ve doğrulanmış; 2 uygulanmış, doğrulaması eksik; 3 yalnız malzeme noktası ya da bölge hesabı; 4 sonlu eleman analizi var, optimizasyon bağı yok; 5 optimizasyonda var, kapsamı sınırlı; 6 deneysel ya da endüstriyel doğrulama yok; 7 yok. Bütün referanslar `02_CURRENT_CAPABILITY_MATRIX.md` içinde.

Kart şemasının bugünkü künyesi: kaynak, sentetik işareti, tarih, lisans; geçerlik kutusu sıcaklık, süre, gerinim hızı ve gerilme. Kendi belgesi "kalite, test yöntemi, sürüm, belirsizlik, parti uygulanmadı" diyor. `EngineeringMaterial` tarafında her değerin kaynağı var, ama yalnız elastik ve dayanım değerleri.

## 3. Eksik olan yetenek

1. Tam künye ve veri türü ayrımı.
2. Ham deney dosyası: birim, lisans, özet değeri (hash) ve kalibrasyon/doğrulama ayrımı.
3. Kalibrasyonun belirsizliği ve parametre bağıntısı.
4. Geçerlik alanı dışında kullanımın reddi ya da işaretlenmesi.

**Künye alanları.** Eksik alan boş geçilemez; `NOT RECORDED` yazılır ve raporda görünür.

| # | Alan | # | Alan |
|---:|---|---:|---|
| 1 | malzeme adı (UNS/EN) | 12 | tam tablo ya da şekil numarası |
| 2 | alaşım, kalite | 13 | DOI ya da kalıcı adres |
| 3 | ısıl işlem | 14 | veri lisansı |
| 4 | üretim yöntemi | 15 | belirsizlik (türü ve kapsamı) |
| 5 | yön (hadde, yapım, katman) | 16 | örnek sayısı |
| 6 | sıcaklık aralığı | 17 | veri alma yöntemi (ham, sayısallaştırılmış) |
| 7 | gerinim hızı aralığı | 18 | geçerlik alanı |
| 8 | numune geometrisi | 19 | dış değerleme politikası (yasak, uyar) |
| 9 | yükleme biçimi | 20 | parametre bağıntısı |
| 10 | deney türü ve standardı | 21 | kalibrasyon durumu |
| 11 | kaynak | 22 | doğrulama durumu |

**Beş veri türü** ve karışmama kuralı:

| Tür | Tanım | Kullanım |
|---|---|---|
| `measured` | ham ya da sayısallaştırılmış ölçüm | kalibrasyon **ya da** doğrulama, ikisi birden değil |
| `literature` | yayımlanmış parametre | kaynağın modeli ve birimiyle |
| `fitted` | bu depoda uydurulmuş | kalibrasyon kaydına bağ zorunlu |
| `assumed` | gerekçeli varsayım | duyarlılık taraması zorunlu |
| `synthetic` | sınama için üretilmiş | tasarımda kullanılırsa sonuç `demonstration` etiketi alır |

## 4. Matematiksel temel

En çok olabilirlik ve bilgi matrisi:

$$\hat\theta=\arg\min_\theta\sum_i\Big(\frac{y_i-m(x_i;\theta)}{s_i}\Big)^2,\qquad F=J^{\mathsf T}\Sigma^{-1}J,\qquad \operatorname{cov}(\hat\theta)\approx F^{-1}$$

Doğrusal olmayan modelde bu yaklaşım yanıltabilir; profil olabilirliği yerel eğriliğe dayanmaz:

$$\text{PL}(\theta_j)=\min_{\theta_{-j}}\chi^2(\theta),\qquad \{\theta_j:\text{PL}(\theta_j)-\chi^2_{min}\le\chi^2_{1,0{,}95}\}$$

Profil bir yönde düz kalıyorsa parametre o veriyle **tanımlanamaz**; sayı verilmez. Model eksikliği ayrı terimdir: $y=m(x;\theta)+\delta(x)+\epsilon$. δ yok sayılırsa θ'nın güven aralığı sahte biçimde daralır.

Doğrulama ölçütü (karşılaştırma hatası ve belirsizliği) WP16-T4'te.

## 5. Literatür araştırması

| Kaynak | Başlık | Erişim | Bu pakete katkısı | Bağlantı |
|---|---|---|---|---|
| Kay 2003 | Failure modeling of titanium 6Al-4V and aluminum 2024-T3 with the Johnson-Cook material model | depo kaydı (burada açılmadı) | Johnson–Cook sabitleri depoda (TMD-T9'da okunmuş). | — |
| Camanho ve diğerleri 2007 | Prediction of size effects in notched laminates using continuum damage mechanics | kısmen, otomatik okuyucuyla | İlk deneysel doğrulama seti: beş delik çapı, bütün girdiler aynı yazıda (P13). | [adres](https://ntrs.nasa.gov/citations/20070035071) |
| Wisnom ve diğerleri 2010 | Scaling effects in notched composites | arama özeti | Ölçekli çekme ve basma deney programı; açık kopyası var. | [adres](https://core.ac.uk/download/29025863.pdf) |
| Clarkson 2019 | Hexcel 8552 IM7 Unidirectional Prepreg 190 gsm & 35%RC Qualification Statistical Analysis Report | arama özeti | Katman ve laminat dayanımlarının istatistiği; dağıtım beyanı A (kamuya açık). | [adres](https://wichita.edu/industry_and_defense/NIAR/Documents/NCP-RP-2009-028-Rev-B-HEXCEL-8552-IM7-Uni-SAR-4-16-2019.pdf) |
| Marlett 2011 | Hexcel 8552 IM7 Unidirectional Prepreg 190 gsm & 35%RC Qualification Material Property Data Report | arama özeti | Ham deney verisi (238 sayfa). | [adres](https://www.wichita.edu/industry_and_defense/NIAR/Research/hexcel-8552/IM7-Unitape-2.pdf) |
| NCAMP 2019 | NIAR Impact Testing Investigation Report For Hexcel 8552 IM7 Unidirectional | arama özeti | 2008 programındaki darbe düzeneği hatası: CAI değerleri bu nota bakılmadan kullanılamaz. | [adres](https://wichita.edu/industry_and_defense/NIAR/Documents/CAM-RP-2013-020-Rev-NC-Hexcel-8552-IM7-CAI-Report-04.16.19.pdf) |
| Dolbow ve diğerleri 2025 | Data from: Nine circles of elastic brittle fracture | arama özeti | gmsh ağları ve eğri verisi; lisans sayfası indirmeden önce okunacak. | [adres](https://research.repository.duke.edu/record/401) |
| Yazarı görülmedi, 2026 | JAX-FEM-ANISO: Differentiable GPU-Accelerated Finite Element Framework for Inverse Identification of Finite-Strain Anisotropic Plasticity | arama özeti | Türevlenebilir anizotropik plastisite ve JAX-CPFEM'in varlığı: özgünlük riski. | [adres](https://arxiv.org/abs/2606.17390) |
| Yazarı görülmedi, 2026 | Direct Sensitivity Analysis on the Parameterization of Crystal Plasticity Models | arama özeti | Kristal plastisitesinde doğrudan duyarlılık. | [adres](https://www.osti.gov/pages/servlets/purl/3013297) |
| NIST 2022 | AM Bench 2022 ASTM E8 Macroscale Tension at Different Strain Rates on As-built IN625 | arama özeti | Hıza bağlı plastisite için ilk açık çekme eğrileri. | [10.18434/mds2-2760](https://doi.org/10.18434/mds2-2760) |
| NIST AM Bench 2022 | AM Bench 2022 challenge Macroscale Tensile Tests at Different Orientations (CHAL-AMB2022-04-MaTTO) | arama özeti | Baskı yönüne bağlı anizotropi. | [10.18434/mds2-2588](https://doi.org/10.18434/mds2-2588) |
| NIST AM Bench 2024 | AM Bench 2022 Macroscale Tensile Challenge at Different Orientations (CHAL-AMB2022-04-MaTTO) and Summary of Predictions | arama özeti | Başka grupların kör tahminleriyle karşılaştırma ölçeği. | [10.1007/s40192-023-00333-3](https://doi.org/10.1007/s40192-023-00333-3) |
| NIST AM Bench 2022 | AM Bench 2022 Residual Elastic Strain, Residual Stress, and Part Deflection Measurements for IN718 3D Builds | arama özeti | WP13-T1'in doğrulama verisi. | [10.18434/mds2-2711](https://doi.org/10.18434/mds2-2711) |
| Ricciardi ve others 2024 | Advancements in Constitutive Model Calibration: Leveraging the Power of Full-Field DIC Measurements and In-Situ Load Path Selection for Reliable Parameter Inference | arama özeti | Deney ve kalibrasyonun iç içe yürütülmesi. | [adres](https://arxiv.org/abs/2411.07310) |
| Yazarı görülmedi, 2026 | Specimen design for material parameter identification using topology optimization | arama özeti | TO ile deney numunesi tasarımı; model seçimini uzantı olarak anıyor. | [adres](https://arxiv.org/abs/2607.16865) |
| Yazarı görülmedi, 2026 | Optimal experimental design for reliable learning of history-dependent constitutive laws | arama özeti | Geçmişe bağlı yasalarda deney seçimi. | [adres](https://www.sciencedirect.com/science/article/abs/pii/S0045782526002951) |

Erişim: arama özeti — 14; depo kaydı (burada açılmadı) — 1; kısmen, otomatik okuyucuyla — 1. Hiçbir kaynağın tam metni baştan sona okunmadı; denklemler etiketleriyle verilmiştir.

## 6. Alternatif yöntemlerin karşılaştırması

| Yöntem | Verdiği | Nerede var | Karar |
|---|---|---|---|
| Doğrusal olmayan en küçük kareler | nokta tahmini | toporlogy | var |
| Çoklu deney | ortak artık vektörü, ağırlık 1/s | toporlogy (`identify`) | var; ilk gerçek kullanım T2 |
| Gürbüz kestirim | aykırı noktanın etkisi | yok | alınmaz: atılan nokta gerekçesiyle kayda geçer |
| Sonsal tahmin, örnek dışı doğrulama | ayrılmış veride tahmin aralığı | Uncertis; ayrım kuralı Bölüm 7 | köprü |
| Fisher bilgisi, kovaryans | yerel belirsizlik | toporlogy (`identifiability_report`) | var |
| Profil olabilirliği | doğrusal olmayan aralık, tanımlanamazlık | Uncertis `inverse/identification/profile.py` | köprü |
| Bayesçi kalibrasyon, MCMC | tam dağılım | Uncertis `inverse/nonlinear/calibration.py` | köprü |
| Model eksikliği (δ) | yanlılık | Uncertis `uq/validation/discrepancy.py` | köprü |
| Sobol, Morris | hangi parametre önemli | Uncertis `uq/sensitivity`; toporlogy'de ikinci kopya | köprü; kopya dondurulur |
| D-optimal deney seçimi | hangi deney daha bilgilendirici | Uncertis `measurement/design/optimal` | köprü |
| Alan ölçümü (DIC) ile tanımlama | tek deneyde çok gerilme durumu | yok | WP14-T5 |
| Numune tasarımı ile BOED | — | arXiv 2607.16865 [A] | izlenir; tekrar edilmez |

## 7. Önerilen algoritma

1. Ham dosya `data/<malzeme>/raw/` altında, değiştirilmeden; yanında `source.yaml` (künye) ve SHA-256.
2. Okuyucu SI'ya çevirir; çevrim ve atılan satır kayda geçer.
3. Set, dosyada kalibrasyon ve doğrulama olarak ayrılır; ayrım ön kayıtla yapılır, sonuç görüldükten sonra değişmez.
4. Kalibrasyon: en küçük kareler → profil → gerekirse MCMC.
5. Doğrulama: ayrılmış veride tahmin aralığı ile ölçüm; WP16-T4 ölçütü.
6. Kart yazılır: parametre, kovaryans, geçerlik alanı, iki durum alanı.

## 8. Pseudocode

```text
calibrate(model, dataset, theta0):
    cal, val ← split(dataset, rule written in the preregistration)
    θ̂ ← least_squares(residual(cal), θ0, multi-start)
    for j: profile ← uncertis.profile_likelihood(...)
           if flat: status[j] ← "not identifiable";  exclude from the card's confident values
    δ ← residual structure test (runs, autocorrelation);  if present: report model discrepancy
    pred ← predict(val, θ samples);  metric ← validation_measure(pred, val)
    card ← {θ̂, cov, identifiability, calibration record id, validity box = convex range of cal}
    card.validation ← {metric, coverage, conditions of val}
```

## 9. Modül ve API taslağı

```python
# optimization/material_cards.py (genişletme): schema: 2
def load_material_card(card) -> MaterialCard: ...          # sürüm 1 okunur, eksikler NOT RECORDED
# core/test_data.py (yeni)
class TestRecord: kind, conditions, x, y, units, source, sha256, role ("calibration" | "validation")
def read_ambench_tension(path) -> list[TestRecord]: ...
# optimization/uncertis_bridge.py (yeni, ince; Uncertis yoksa açık hata)
def profile(model, records, theta, names) -> ProfileReport: ...
def sobol(model, space, n) -> SobolIndices: ...
```

## 10. Veri tipleri

`TestRecord` donmuş veri sınıfı; diziler float64 SI. Kart YAML'ı; kovaryans parametre adlarıyla sözlük. Dosya boyutu sınırı: 5 MB'tan büyük ham veri depoya konmaz, indirme betiği ve özet değeri konur.

## 11. Differentiability

Tanımlama, modelin θ'ya göre türevini ister. Bugün merkezi fark; WP15-T2 ile kapalı biçim. Akma başlangıcında türev kırık olduğundan (P09) veri noktası tam akma üstündeyse en küçük kareler yavaşlar; viskoplastik düzenlileştirme ya da türevsiz adımla devam edilir.

## 12. Sayısal riskler

- Ölçülmüş mühendislik eğrisini gerçek gerilme sanmak; okuyucu türü zorunlu alan olarak ister ve boyun verme sonrasını ayırır.
- Sayısallaştırılmış şekilden gelen veride hata, okuma belirsizliği olarak eklenir.
- Aynı üreticinin tekrar numuneleri bağımsız değildir; parti etkisi (rastgele etki) göz ardı edilirse belirsizlik küçük çıkar.

## 13. Parametre ve birim gereksinimleri

Kart içinde yalnız SI. Girişte `units:` zorunlu; ksi, kJ/m², MPa√m gibi birimler çevrim tablosundan, tablo dışı birim reddedilir.

## 14. Doğrulama problemleri

- Sentetik veri: %95 aralığın kapsaması, 200 tekrarla binom hatası içinde.
- Tanımlanamayan durum bilerek kurulur: tek gerinim hızıyla Perzyna n; profil düz çıkmalı (negatif kontrol).
- IN625 çekme [ölçülmüş]: iki hız var (0,01 ve 0,001 1/s). İkisi bir hız duyarlılığını belirler, doğrulamaya üçüncü bir hız gerekir. *Düzeltme, 24 Aralık 2026: ilk metin dört hız diyordu; tablolar okununca iki olduğu görüldü.*
- IM7/8552 [ölçülmüş]: deliksiz numune kalibrasyon, beş delik çapı doğrulama. P13 bunun ilk, ön kayıtsız hâli.

| Kimlik | Problem | Karşılaştırılan | Referans | Eşiğin dayanağı | Durum |
|---|---|---|---|---|---|
| B27 | Açık delikli IM7/8552 laminat | beş çapta dayanım | Camanho, Maimí ve Dávila 2007 (NTRS 20070035071) | deney saçılımı %2,8–5,8 | prototip |
| B29 | IN625 çekme, iki gerinim hızı | gerilme–gerinim eğrisi | AM Bench 2022, 10.18434/mds2-2760 | tekrar deneylerin saçılımı | planlı |

**Öncelikli malzemelerin veri durumu** ayrıntısıyla `10_EXPERIMENTAL_DATA_CATALOG.md` içinde. IM7/8552 ve IN625 için açık ve ulaşılabilir set var. Al 6061-T6 ve Ti-6Al-4V için depoda el kitabı değerleri, Al 2024-T3 ve Ti-6Al-4V için Johnson–Cook sabitleri var. IN718 için yalnız ısıl özellikler var; akma eğrisi yok. Al 7075, IM7/977-3 ve bal peteği için bu turda arama yapılmadı.

**Lisans.** MMPDS ve CMH-17 ticari yayındır: tablo kopyalanmaz, sayı girilmez; yalnız kullanıcının kendi lisanslı kopyasından elle girişine izin veren kart alanı vardır ve lisans alanı zorunludur. MIL-HDBK-5J kamuya açık son sürümdür ve depoda kaynağıyla kullanılıyor [R]. NIST verisi açık lisanslı, NCAMP raporları "Dağıtım Beyanı A" [A].

## 15. Beklenen yakınsama davranışı

Aralık genişliği 1/√N ile daralır; model eksikliği varsa daralmaz ve bu ayırt edicidir. Profil aralığı büyük N'de Fisher aralığına yaklaşır.

## 16. Performans beklentisi ve ölçümü

Tek eksenli kalibrasyon malzeme noktasında koşar: 10³ değerlendirme saniyeler sürer (ölçülecek). FE tabanlı tanımlama (T5) değerlendirme başına bir doğrusal olmayan çözüm ister ve WP11-T1 ile WP15-T1'den sonra gelir.

## 17. Bağımlılıklar

Uncertis (BSD-3-Clause, 0.27.0) isteğe bağlı bağımlılık. Başka paketlerden beklenen: WP15-T1 (Genel geçmiş adjointi), WP15-T2 (Türev sözleşmesi). Bu paketin açtığı işler: WP03-T5, WP07-T4, WP08-T3, WP13-T1, WP13-T2, WP16-T4.

## 18. Aşamalı uygulama planı

| İş | İçerik | Boyut (benzer iş: kod/test/test sayısı) | Önce | Grup | Puan | Kilometre taşı |
|---|---|---|---|:---:|---:|:---:|
| WP14-T1 | Malzeme kartı 2: tam künye ve beş veri türü | M (material_cards (625 satır) genişletmesi) | — | P0 | 4.27 | M1 |
| WP14-T2 | İlk ölçülmüş veri setleri: IN625 çekme, IM7/8552 delikli ve deliksiz | S (T2 malzeme verisi) | WP14-T1 | P0 | 4.52 | M1 |
| WP14-T3 | Uncertis köprüsü: kalibrasyon, belirsizlik ve güvenilirlik | S (uq.py (yaklaşık 500 satır) yerine ince köprü) | WP14-T1 | P0 | 3.83 | M1 |
| WP14-T4 | Tanımlanabilirlik: profil olabilirliği ve deney seçimi | S (material_identification (534 satır) dilimi) | WP14-T2, WP14-T3, WP15-T2 | P1 | 3.65 | M2 |
| WP14-T5 | Alan ölçümüyle (DIC) tanımlama | L (identification.py + HistoryProblem) | WP14-T4, WP15-T1 | P2 | 2.94 | M7 |

Boyut, depoda bitmiş benzer bir dilimin satır sayısıyla verilir; takvim süresi verilmez.

## 19. Kabul ölçütleri

- **WP14-T1** — 22 künye alanı; eksik alan NOT RECORDED olarak görünür; ölçülmüş, literatür, uydurma (fit), varsayım ve sentetik birbirine karışamaz; sürüm 1 kartları okunmaya devam eder.
- **WP14-T2** — ham dosya, lisans ve özet kontrol toplamı (hash) ile saklanır; kalibrasyon ve doğrulama ayrımı dosyada yazılı.
- **WP14-T3** — aynı örnekte iki kütüphane aynı Sobol ve FORM sonucunu verir; yeni istatistik kodu eklenmez.
- **WP14-T4** — sentetik veride gerçek değer güven aralığında (nominal kapsama ± örnekleme hatası); tanımlanamayan parametre adıyla raporlanır.
- **WP14-T5** — sentetik alanla geri kazanım; gürültü ve çözünürlük taraması.

## 20. Mimariye uyum

`core/material_data.py` ve kartlar ayrı kalır: biri kaynaklı skaler değerler, öteki model kartı. Kart yükleyici sürüme göre dallanır; YAML kullanıcıları değişiklik görmez. Study raporu malzemenin veri türünü ilk satırda yazar.

## 21. Açık bilimsel sorular

- Model seçimi (Voce mi, Chaboche mi?) hangi en küçük deney kümesiyle ayırt edilir? Bayes çarpanı ve D-optimal deney birlikte bu soruyu yanıtlayabilir.
- Parametre bağıntısı tasarım sonucuna ne kadar yansır? Bağıntı yok sayılırsa güvenilirlik tahmini hangi yöne kayar?

## 22. Kapsam dışı

Genel malzeme veri tabanı işletmek (Materials Project, NOMAD vb. zaten var; elastik sabitleri yalnız kaynak olarak kullanılabilir); lisanslı el kitabı tablolarını sayısallaştırmak; allowable (A/B-basis) üretmek; yeni MCMC, Sobol ya da deney tasarımı kodu yazmak.
