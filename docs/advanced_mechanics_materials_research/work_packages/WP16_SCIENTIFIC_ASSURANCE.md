# WP16 — Bilimsel doğrulama, geçerlilik ve güvence

**Kanıt etiketleri.** [K] kaynak okundu, hangi bölümü olduğu yazılı · [R] depoda uygulanmış ve test edilmiş · [T] bu paketin prototipinde ölçüldü ya da burada türetildi · [G] genel bilgi; uygulamadan önce kaynağından doğrulanacak · [A] yalnız özet ya da arama sonucu görüldü. P01–P21 prototipleri `prototypes/`, iş kimlikleri `schemas/research_tasks.json` içindedir.

**Karar.** Mevcut altyapı (ön kayıt, silinmeyen hata kütüğü, katman matrisi, kesin beklenen başarısızlık) korunuyor; çoğu açık kaynak çözücüde bunun karşılığı yok. Eklenen beş şey var: bağımsız **doğrusal olmayan** kod, deneyle karşılaştırma ölçütü, YKN zinciri, tolerans kuralı ve işlemciler arası tekrar. Bu paketin öncelikleri bütün fizik işlerinden önce gelir.

**Sözcükler.** *Verification*: denklemi doğru çözüyor muyuz? *Validation*: doğru denklemi mi çözüyoruz? *Certification*: yetkili bir kuruluşun kararı. Toporlogy üçüncüsünü hiçbir koşulda ilan etmez. Türkçede ilk ikisi de "doğrulama" diye çevrildiği için bu pakette ikincisine **deneyle doğrulama** denir.

## 1. Problemin tanımı

Depoda 5 000'den fazla test var ve hiçbiri ölçümle karşılaştırma değil. Doğrusal fizik bağımsız kodla sınanmış, doğrusal olmayan fizik yalnız kendi kapalı biçimleriyle. Bir iddianın kaynağından ölçülen sonucuna giden yol, insan okumasıyla izlenebiliyor ama makineyle değil: YKN taraması 97 `@cite` kaydının yalnız 3'ünü gördü (P14) [T].

## 2. Depodaki karşılığı

| Kimlik | Yetenek | Sınıf | Kod, test, belge | Not |
|---|---|:---:|---|---|
| C170 | Ön kayıt, hata kütüğü, katalog, katman matrisi | 1 | `configuration/catalog.py:check_build`<br>`configuration/catalog.py:Rule`<br>`test_catalog.py`<br>+2<br>`docs/vv_katalog.json`<br>+2 | 100 kayıt, 152 kesin beklenen başarısızlık. |
| C171 | Bağımsız çözücüyle karşılaştırma (doğrusal) | 1 | `references/__init__.py:cite`<br>`test_skfem_crosscheck.py`<br>+2<br>`docs/vv_katalog.json` | Doğrusal olmayan fizik için bağımsız kod yok. |
| C173 | Adil karşılaştırma: eşiklenmiş tasarım, çözüm sayımı, gerilme tepesinin yakınsaması | 1 | `optimization/benchmark.py:compare_runs`<br>`optimization/stress_singularity.py:assess_peak`<br>`test_benchmark.py`<br>+1<br>`docs/vv_katalog.json` | — |
| C172 | Doğrusal olmayan bağımsız kod, deneyle doğrulama, YKN zinciri | 7 | — | Prototipler P10, P13 ve P14. |

Sınıflar: 1 uygulanmış ve doğrulanmış; 2 uygulanmış, doğrulaması eksik; 3 yalnız malzeme noktası ya da bölge hesabı; 4 sonlu eleman analizi var, optimizasyon bağı yok; 5 optimizasyonda var, kapsamı sınırlı; 6 deneysel ya da endüstriyel doğrulama yok; 7 yok. Bütün referanslar `02_CURRENT_CAPABILITY_MATRIX.md` içinde.

**On dokuz doğrulama düzeyi ile mevcut on katmanın eşleşmesi:**

| # | Düzey | Depodaki katman | Durum |
|---:|---|---|---|
| 1 | Matematiksel değişmezler | U | var |
| 2 | Malzeme noktası | MP | var; ortak takım yok → WP01-T2 |
| 3 | Tek eleman | EL | var |
| 4 | Yama testi | EL | var |
| 5 | Analitik çözüm | AN | var |
| 6 | Üretilmiş çözüm (MMS) | AN | doğrusal ve ısıda var; geçmişlide yok |
| 7 | Ağ yakınsaması | AN | var |
| 8 | Zaman adımı yakınsaması | AN | sürünme ve viskoelastikte var |
| 9 | Bağımsız çözücü | IS | doğrusalda var; doğrusal olmayanda yok → T2 |
| 10 | Deneyle doğrulama | — | **yok** → T4, WP14-T2 |
| 11 | Tutarlı teğet | MP | var |
| 12 | Gradyan | OG | var |
| 13 | Taylor artığı | OG | var |
| 14 | Korunum | AS, AN | var; geçmişlide enerji dengesi P01 ile |
| 15 | Negatif kontrol | dağınık | var ama işaretlenmiyor → alan olur |
| 16 | Gerileme (regression) | IC | var |
| 17 | Platformlar arası tekrar | IC (P1 dilimi) | testlerde var; tasarımda yok → WP15-T6 |
| 18 | Başarım ve ölçek | PF | az → WP17-T1 |
| 19 | Uçtan uca tasarım | E2E | var |

## 3. Eksik olan yetenek

1. Düzey 9 ve 10; 17'nin tasarım tarafı.
2. Karşılaştırma sonucunun belirsizlikle birlikte ifadesi.
3. Makinece izlenen zincir ve kendiliğinden türeyen `NOT VERIFIED`.
4. Yeni test eşiği için yazılı gerekçe.

## 4. Matematiksel temel

**Karşılaştırma hatası ve belirsizliği** (ASME V&V 20 kalıbı [G]; standart açılmadı):

$$E=S-D,\qquad u_{val}=\sqrt{u_{num}^2+u_{input}^2+u_D^2},\qquad \delta_{model}\in[E-k\,u_{val},\,E+k\,u_{val}]$$

$|E|$ küçükse ve $u_{val}$ büyükse sonuç "model doğru" değil, "bu veri ayırt edemiyor"dur.

P13'e uygulanışı, d = 6 mm: $E=431{,}7-438{,}7=-7{,}0$ MPa, $u_D=25{,}3/\sqrt5=11{,}3$ MPa, $u_{num}\approx0{,}1$ MPa. $u_{input}$ hesaplanamıyor: makale tokluğun belirsizliğini vermiyor. Durum bu yüzden "karşılaştırıldı", "doğrulandı" değil.

**Tolerans kuralı.** Bir testin eşiği üç kaynağın en büyüğünden türer:

$$\tau=C\,\max\big(\underbrace{\kappa(A)\,\epsilon_{mak}}_{\text{yuvarlama}},\ \underbrace{\hat e_h}_{\text{ayrıklaştırma}},\ \underbrace{\tau_{iter}}_{\text{iterasyon}}\big),\qquad C\in[3,10]$$

Örnekler: özdeşlik testinde κε ~ 1e-13; J integralinde $\hat e_h$ ~ %1; sonlu farkla teğet testinde $\epsilon^{1/2}$–$\epsilon^{2/3}$. Aynı 1e-12'yi üçüne de yazmak ya boş geçen ya haksız kalan test üretir.

## 5. Literatür araştırması

| Kaynak | Başlık | Erişim | Bu pakete katkısı | Bağlantı |
|---|---|---|---|---|
| Camanho ve diğerleri 2007 | Prediction of size effects in notched laminates using continuum damage mechanics | kısmen, otomatik okuyucuyla | İlk deneysel doğrulama seti: beş delik çapı, bütün girdiler aynı yazıda (P13). | [adres](https://ntrs.nasa.gov/citations/20070035071) |
| Kamarei ve diğerleri 2026 | Nine circles of elastic brittle fracture: A series of challenge problems to assess fracture models | kısmen, otomatik okuyucuyla | WP04-T1 ve T2'nin sınama dizisi. | [10.1016/j.cma.2025.118449](https://doi.org/10.1016/j.cma.2025.118449) |
| MacNeal ve Harder 1985 | A proposed standard set of problems to test finite element accuracy | depo kaydı (burada açılmadı) | Kabuk ve plaka problem dizisi. | [10.1016/0168-874X(85)90003-4](https://doi.org/10.1016/0168-874X(85)90003-4) |
| NIST AM Bench 2024 | AM Bench 2022 Macroscale Tensile Challenge at Different Orientations (CHAL-AMB2022-04-MaTTO) and Summary of Predictions | arama özeti | Başka grupların kör tahminleriyle karşılaştırma ölçeği. | [10.1007/s40192-023-00333-3](https://doi.org/10.1007/s40192-023-00333-3) |
| Celik ve diğerleri 2008 | Procedure for estimation and reporting of uncertainty due to discretization in CFD applications | depo kaydı (burada açılmadı) | GCI (depoda kullanılıyor). | [10.1115/1.2960953](https://doi.org/10.1115/1.2960953) |
| Sigmund 2022 | On benchmarking and good scientific practise in topology optimization | arama özeti | Karşılaştırma kuralları (WP15-T5). | — |
| NAFEMS 1990 | The Standard NAFEMS Benchmarks (TNSB), Rev. 3 | depo kaydı (burada açılmadı) | Telifli: hedef değerler kopyalanmadan kaynak gösterilir. | — |
| Roache 1998 | Verification and Validation in Computational Science and Engineering | depo kaydı (burada açılmadı) | Yakınsama mertebesi ve hata sınırı dili. | — |

Erişim: depo kaydı (burada açılmadı) — 4; kısmen, otomatik okuyucuyla — 2; arama özeti — 2. Hiçbir kaynağın tam metni baştan sona okunmadı; denklemler etiketleriyle verilmiştir.

## 6. Alternatif yöntemlerin karşılaştırması

| Seçenek | Kazanç | Sakınca | Karar |
|---|---|---|---|
| Yalnız kapalı biçim | ucuz | aynı kişinin aynı yanlışı | yeterli değil |
| İkinci bir kendi uygulaması | ortak kod yoksa güçlü | ortak yanlış varsayım | var, sürer |
| Açık kaynak kod | gerçekten bağımsız | sürüm ve lisans bakımı | **T2**, isteğe bağlı CI işi |
| Ticari kod | yaygın kabul | lisans; CI'da koşamaz | yalnız kullanıcı çalıştırırsa sonuç girilir |
| Deney | tek gerçek denetim | veri az | **T4** |
| Elle künye | esnek | eskir | YKN ile türetilen durum (T1) |

**İzlenebilirlik listesinin karşılığı**

| İstenen | Karşılığı |
|---|---|
| Denklemden koda, kaynaktan teste iz | YKN notları (T1) |
| Varsayım izleme | YKN `axiom`, `basis: assumption` |
| Birim ve tensör kuralı | `MATHEMATICAL_CONVENTIONS.md` ve SI zorunluluğu [R]; dış kod sürücüsünde dönüşüm ayrı sınanır (P10'daki norm tuzağı) |
| Bağımlılık ve kanıt grafiği | YKN `footprint`, `dependents` (P14) |
| Korunum ve termodinamik kabul edilebilirlik | uygunluk takımı (WP01-T2) |
| Geçerlilik sözleşmesi, uygulanabilirlik alanı | model `validity` (WP02-T5) ve kart kutusu (WP14-T1) |
| Kendiliğinden risk sınıfı | T1'in son adımı; beş girdi (Bölüm 7) |
| Açık `NOT VERIFIED` | YKN durumundan türer; bugün elle yazılıyor |
| Tekrarlanabilir sayısal deney | betik, sonuç JSON'u, commit ve sürümler birlikte; bu paketin `prototypes/` düzeni |

Dış kodların sürümü, lisansı ve hangi modelin karşılaştırılacağı `11_EXTERNAL_SOLVER_COMPARISON.md` içinde.

## 7. Önerilen algoritma

1. **T1:** `@cite`, katalog ve test adlarından YKN notları üreten uyarlayıcı. Not türleri: aksiyom (varsayım), tanım (denklem), sonuç (test, ölçüm). `uses` bağları sürüm sabitli.
2. **T2:** Her dış kod için bir sürücü: girdi, birim ve norm dönüşümü, sürüm, sonuç. Kod kurulu değilse durum `NOT VERIFIED`.
3. **T4:** `compare_with_experiment(prediction, record)`; Uncertis'in `asme_validation_comparison` ve `area_metric` işlevleri çağrılır.
4. **T5:** Yeni testte `tolerance_basis` alanı zorunlu; mevcut eşiklere dokunulmaz.
5. **Risk sınıfı:** her sonuç için kendiliğinden: (düzey sayısı, deney var mı, geçerlik alanı içinde mi, olay etiketi) → düşük / orta / yüksek.

## 8. Pseudocode

```text
status(claim):
    chain ← ykn.standing(claim)                    # grounded | incomplete | stale
    levels ← {levels of the tests the chain reaches that ran and passed}
    if chain ≠ grounded: return NOT VERIFIED(reason = missing or stale link)
    if required(claim.physics) ⊄ levels: return PARTLY VERIFIED(missing levels)
    if 10 ∈ levels and inside the validity domain: return VERIFIED + COMPARED WITH EXPERIMENT(E, u_val)
    return VERIFIED (no experiment)

compare_with_experiment(S, u_num, u_input, record):
    if any input uncertainty is NOT RECORDED: verdict ← "compared", never "validated"
    E ← S − mean(record);  u_D ← sd/√n;  u_val ← …
    return {E, u_val, |E|/u_val, scatter band share, conditions, verdict}
```

## 9. Modül ve API taslağı

```python
# configuration/evidence.py (yeni)      def export_ykn(out: Path) -> int: ...
# tests/external/ (yeni, ayrı CI işi)   def neml_point(model, path) / skfem_solve(...) / calculix_run(inp) -> ...
# optimization/uncertis_bridge.py       def compare_with_experiment(...) -> ValidationComparison: ...
# tests/toporlogy/_anchors.py           def tolerance(basis: Literal["rounding", "discretisation", "iteration"], value, why: str) -> float: ...
```

## 10. Veri tipleri

Kanıt düğümü: `id@rev`, tür, ifade, `uses`, kaynak, kod sembolü, test kimliği, sonuç dosyası, commit SHA. Karşılaştırma: S, D, birim, üç belirsizlik, örnek sayısı, koşullar, rol (kalibrasyon / doğrulama).

## 11. Differentiability

Türev de bir iddiadır ve kendi zinciri vardır. İleri çözümün 10. düzeyde olması türevi doğrulamaz: 12 ve 13 ayrı istenir. Olay etiketi (WP15-T4) kanıt düğümüne yazılır.

## 12. Sayısal riskler

- **Uyum tuzağı:** bağımsız kodla fark çıkınca kendi kodu ona benzetmek. P10'da %4,7'lik fark hata değil, norm tanımıydı; fark önce dönüşümle açıklanır, sonra kod değişir.
- **Zincirin eskimesi:** bir varsayım yeni sürüm alınca ona bağlı her sonuç `stale` olur; bu istenen davranıştır ama ilk aktarımda yüzlerce `incomplete` üretir. Önce 10 ana iddia.
- **Aynı kaynağa bağımlılık:** iki "bağımsız" kod aynı makaledeki yanlışı taşıyabilir.

## 13. Parametre ve birim gereksinimleri

Karşılaştırmada her sayının birimi ve tensör kuralı (Voigt sırası, kayma katsayısı, gerilme ölçüsü) kayıt alanıdır. Dönüşüm sürücüde yapılır, testte değil.

## 14. Doğrulama problemleri

- P10 [T]: NEML 1.5.4 ile dört yasa, ≤ 2,7e-13.
- P14 [T]: 14 notluk pilot; `ykn check` 0 kusur; bir yasanın yeni sürümü bağlı üç notu `stale` yaptı.
- P13 [T]: ilk deneysel karşılaştırma.
- P15 [T]: dört klasik problem.

| Kimlik | Problem | Karşılaştırılan | Referans | Eşiğin dayanağı | Durum |
|---|---|---|---|---|---|
| B01 | Cook membranı | yüklenen kenarın orta noktasının sehimi | P15: Q9 dizisinin limiti 23,97; sık anılan 23,96 (genel bilgi; kaynağı açılmadan kabul ölçütü olmaz) | son iki ağın farkı | prototip |
| B07 | Kirsch deliği | delik kenarında çevresel gerilme | 3 (tam) | h² · sabit | prototip |
| B13 | Oransal olmayan iki eksenli plastisite | gerilme yolu | NEML 1.5.4 (P10), dört yasa | yerel çözücü toleransı | prototip |
| B27 | Açık delikli IM7/8552 laminat | beş çapta dayanım | Camanho, Maimí ve Dávila 2007 (NTRS 20070035071) | deney saçılımı %2,8–5,8 | prototip |
| B36 | Aynı girdi, başka işlemci yolu | değişen katı oranı, amaç saçılımı | P12: 22 örnekte 16'sı 1e-6 içinde | sınıf (tek, birkaç, kararsız) | prototip |

## 15. Beklenen yakınsama davranışı

Bir doğrulama düzeyi, beklenen mertebe önceden yazılmadan geçmiş sayılmaz. Ölçülen mertebe beklenenden **yüksekse** de incelenir (ağın simetrisi ya da rastlantı).

## 16. Performans beklentisi ve ölçümü

Dış kod işi ayrı ve günlük değil haftalık; ana CI süresini etkilemez. YKN aktarımının süresi ve not sayısı ölçülür: bugün 243 modülde 1 972 açık fonksiyon var, 1 574'üne test ulaşıyor (P14).

## 17. Bağımlılıklar

YKN (BSD-3), Uncertis (BSD-3), NEML (MIT, yalnız Python 3.11 tekerleği), scikit-fem (BSD-3). Hepsi geliştirme bağımlılığı; kütüphane onlarsız çalışır. Başka paketlerden beklenen: WP09-T1 (HistoryProblem'de teğet öngörücü, çizgi arama ve adım denetimi), WP14-T2 (İlk ölçülmüş veri setleri), WP14-T3 (Uncertis köprüsü). Bu paketin açtığı işler: WP02-T3, WP05-T1.

## 18. Aşamalı uygulama planı

| İş | İçerik | Boyut (benzer iş: kod/test/test sayısı) | Önce | Grup | Puan | Kilometre taşı |
|---|---|---|---|:---:|---:|:---:|
| WP16-T2 | Bağımsız kod düzeneği: NEML, scikit-fem, CalculiX, MFEM | M (test_skfem_crosscheck) | — | P0 | 4.25 | M1 |
| WP16-T5 | Tolerans kuralı: koşul sayısı ve ayrıklaştırma hatasından eşik | S (_anchors.py rounding()) | — | P0 | 4.10 | M0 |
| WP16-T1 | YKN bağı: kaynak, denklem, kod, test ve ölçüm zinciri | M (katalog (configuration/catalog.py) bağı) | — | P0 | 4.02 | M1 |
| WP16-T4 | Deneyle doğrulama ölçütü: fark, belirsizlik ve kapsam | S (verdict.py (44 satır)) | WP14-T2, WP14-T3 | P0 | 4.27 | M1 |
| WP16-T3 | Eksik mekanik benchmarklar | M (TMD dilimleri) | WP09-T1 | P0 | 4.19 | M1 |

Boyut, depoda bitmiş benzer bir dilimin satır sayısıyla verilir; takvim süresi verilmez.

## 19. Kabul ölçütleri

- **WP16-T1** — @cite kayıtları YKN'ye aktarılır (bugün 97'nin 3'ü görülüyor); 10 ana iddia için eksiksiz zincir; NOT VERIFIED durumu otomatik türetilir.
- **WP16-T2** — ayrı ve isteğe bağlı CI işi; dış kod yoksa sonuç NOT VERIFIED, geçti sayılmaz; uyum için gereken dönüşümler (birim, norm) kayıtlı.
- **WP16-T3** — 09 numaralı katalogdaki 25 problemin her biri: koştu, bekliyor ya da kapsam dışı; telifli değer kopyalanmaz, kaynağı gösterilir.
- **WP16-T4** — karşılaştırma hatası ve doğrulama belirsizliği birlikte; kapsam dışı kullanım reddedilir.
- **WP16-T5** — yeni test eşiğinin gerekçesi alan olarak zorunlu; mevcut eşikler değiştirilmez.

**Kanıt kuralları** (değişmez):

- Başarısız test silinmez; kesin beklenen başarısızlık olarak kütükte kalır.
- Eşik sonuca göre değiştirilmez. Yanlış eşik yeni bir kimlikle ve gerekçesiyle eklenir, eskisi durur.
- Önceden kayıtlı ve sonradan yapılmış sonuçlar ayrı sütundadır. Bu pakette P08, P13 ve P17 sonradan yapılmıştır.
- Telifli tablo kopyalanmaz; kaynağı ve satırı gösterilir.

## 20. Mimariye uyum

`docs/vv_katalog.json` tek kaynak olarak kalır; YKN notları ondan **üretilir**, elle ikinci bir katalog tutulmaz. Test düzeyi alanı `_vv_layers.py`'ye 10, 15 ve 17 eklenerek genişler.

## 21. Açık bilimsel sorular

- Topoloji optimizasyonunun **sonucu** nasıl deneyle doğrulanır? Tek tasarımın dayanımı ölçülebilir; "en iyi" olduğu ölçülemez.
- Girdi belirsizliği bilinmeyen yayımlanmış veriyle hangi sınırlı iddia savunulabilir?

## 22. Kapsam dışı

Sertifikasyon; flight-qualified ya da certification-ready beyanı; biçimsel (Lean) ispatın FE koduna uygulanması; ticari kodların otomatik çalıştırılması; NAFEMS kitaplarındaki tabloların kopyalanması.
