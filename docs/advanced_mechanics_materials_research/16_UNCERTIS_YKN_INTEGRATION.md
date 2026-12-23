# 16 — Uncertis ve YKN ile entegrasyon

Üç depo, üç görev: **toporlogy** fiziği çözer, **Uncertis** belirsizliği ve istatistiği hesaplar, **YKN** neyin neye dayandığını tutar. Aynı kod iki yerde yazılmaz.

**Kanıt etiketleri.** [K] kaynak okundu, hangi bölümü olduğu yazılı · [R] depoda uygulanmış ve test edilmiş · [T] bu paketin prototipinde ölçüldü ya da burada türetildi · [G] genel bilgi; uygulamadan önce kaynağından doğrulanacak · [A] yalnız özet ya da arama sonucu görüldü. P01–P21 prototipleri `prototypes/`, iş kimlikleri `schemas/research_tasks.json` içindedir.

Denetlenen durumlar: Uncertis 0.27.0 (BSD-3-Clause), YKN pre-alpha (BSD-3-Clause), ikisi de 23 Aralık 2026'da klonlandı.

## 1. Uncertis: kim neyi yapar?

| Konu | toporlogy'de | Uncertis'te | Karar |
|---|---|---|---|
| Örnekleme, yayılım | `optimization/uq.py:propagate` | `uq/propagation`, `uq/monte_carlo` | toporlogy'deki dondurulur; yeni kullanım köprüden |
| Sobol, Morris | `optimization/uq.py:sobol_indices` | `uq/sensitivity/model_based.py:sobol_analysis` | aynı |
| Vekil model | `optimization/surrogate.py:GaussianProcess` | `uq/surrogates` | toporlogy'deki tasarım arama için kalır; istatistik için Uncertis |
| Tasarım uzayı arama, geçmiş eşleme | `optimization/exploration.py`, `history_matching.py` | — | toporlogy'de kalır |
| En küçük kareler, Fisher | `optimization/identification.py` | `inverse/nonlinear` | toporlogy'de kalır (ince, modele bağlı) |
| Profil olabilirliği | yok | `inverse/identification/profile.py:profile_likelihood` | köprü |
| Bayesçi kalibrasyon | yok | `inverse/nonlinear/calibration.py:CalibrationProblem` | köprü |
| Model eksikliği | yok | `uq/validation/prediction.py:estimate_discrepancy` | köprü |
| Deneyle karşılaştırma | yok | `uq/validation/metrics.py:asme_validation_comparison`, `area_metric` | köprü |
| Geçerlilik kaydı | yok | `uq/validation/credibility.py:CredibilityRecord`, `records.py:ValidationDomain` | köprü |
| FORM, alt küme benzetimi, AK-MCS, RBDO | yok | `engineering/reliability` | köprü |
| Deney tasarımı | yok | `measurement/design/optimal` | köprü |
| Silindir burkulma azaltması | yok | `engineering/aerospace/shell_buckling.py`: SP-8007 REV 2, Koiter | **içe aktarılır**, yeniden yazılmaz |
| Sürekli yol izleme | `solvers/continuation.py` (FE) | `dynamics/continuation.py` (ODE) | ayrı işler; birleştirilmez |

**Kural:** toporlogy'ye yeni istatistik fonksiyonu eklenmez. `optimization/uq.py` silinmez, çünkü örnekler onu kullanıyor; belgesine "yeni kod için Uncertis" satırı eklenir ve iki kitaplığın aynı örnekte aynı Sobol ve FORM sonucunu verdiği test edilir (WP14-T3).

## 2. Köprü

```python
# optimization/uncertis_bridge.py — yaklaşık 200 satır, isteğe bağlı bağımlılık
def as_uncertis_model(fn, space: ParameterSpace) -> "ProbabilisticModel": ...
def profile(model, records, theta, names) -> ProfileReport: ...
def compare_with_experiment(prediction, u_num, u_input, record: TestRecord) -> ValidationComparison: ...
def reliability(limit_state, space, method="form") -> ReliabilityReport: ...
```

- Uncertis yoksa açık hata: hangi paket, hangi işlev için gerekli.
- Dizi dönüşümü köprüde: Uncertis Python dizileri (`Sequence[float]`) kullanıyor, toporlogy NumPy. 10⁵ üstü örnekte bu dönüşümün süresi ölçülür.
- Köprü hiçbir fiziği bilmez; yalnız "parametre → skaler" fonksiyonu alır.

## 3. Kullanım noktaları

| İş | Uncertis'ten ne |
|---|---|
| WP14-T4 kalibrasyon | profil, model eksikliği |
| WP16-T4 karşılaştırma | E, u_val, alan ölçütü, güvenilirlik kaydı |
| WP03-T5 açık delik | tahmin bandı |
| WP08-T3 kopma ömrü | sonsal, dış değerleme bandı |
| WP09-T3, T4 kabuk | SP-8007 ve Koiter azaltması |
| WP18 demonstratörler | Sobol, FORM |

## 4. YKN: iddia zinciri

Hedef zincir: *kaynak → denklem → varsayım → kod → test → ölçülen sonuç → kapsam*.

| Zincir halkası | toporlogy'de bugün | YKN notu |
|---|---|---|
| Literatür kaynağı | `references` (246 kayıt), `@cite` | `axiom`, `basis: source`, `sources` alanında künye ve erişim düzeyi |
| Varsayım | ön kayıt dosyaları | `axiom`, `basis: assumption` |
| Denklem | docstring'ler | `definition` |
| Kod | sembol | `method`; `method_id` alanında `dosya:sembol` ve commit |
| Test, ölçülen sonuç | `test_*.py`, ön kaydın sonuç bölümü | `observation`; ifadede sayı ve dosya |
| Başarısız deneme | hata kütüğü | `attempt`, `outcome: fail` |
| İddia | durum belgeleri | `result`; `uses` ile yukarıdakilere sürüm sabitli bağ |
| Karar | `mimari_plan.md`, bu paket | `decision` |
| Kapsam ve eksik | ön kaydın "kapsam dışı"sı | ifadenin içinde; bilinen boşluk `gaps` alanında |

YKN'nin ayrı bir `scope` alanı yok; geçerlik alanı ifadenin parçası olarak yazılır.

Durum yazılmaz, **türetilir**: zincir eksikse `incomplete`, dayandığı not yeni sürüm aldıysa `stale`. Rapordaki `NOT VERIFIED` buradan gelir.

## 5. Pilotun sonucu (P14)

- 14 not; dördünün durumu izlendi (Chaboche güncelleme yöntemi, onun doğruluğu, ratcheting payı, öngörücü kararı). `ykn check`: 0 kusur.
- Üç iddia `grounded`; ratcheting iddiası `incomplete`, çünkü çevrimsel ölçüm yok. Doğru davranış.
- Geri gerilme yasasına yeni sürüm verilince ona bağlı üç iddia kendiliğinden `stale` oldu; bağlı olmayan karar etkilenmedi.
- `ykn scan` depoda 243 modülde 1 972 açık fonksiyon gördü, 1 574'üne en az bir test ulaşıyor; ama 97 `@cite` kaydının yalnız **3'ünü** tanıdı. Nedeni kaynak anahtarının dekoratörle verilmesi. Uyarlayıcı bu yüzden ilk iş.

YKN'nin kendi sınırı da kayda geçmeli: yapıyı denetler, doğruluğu değil. `grounded` "kanıtlandı" demek değildir.

## 6. Basamaklar

| Basamak | İçerik | Kabul |
|---|---|---|
| U1 | `uq.py` belgesine yönlendirme; ortak örnek testi | iki kitaplıkta aynı Sobol ve FORM (örnekleme hatası içinde) |
| U2 | `compare_with_experiment` | P13 raporu bu işlevle üretilir |
| U3 | `profile`, `reliability` | sentetik geri kazanım |
| Y1 | `@cite` → YKN uyarlayıcısı | 97 kaydın tamamı görülür |
| Y2 | katalog ve test etiketlerinden not üretimi | 10 ana iddia eksiksiz |
| Y3 | CI'da `ykn check`; raporda türetilen durum | `NOT VERIFIED` elle yazılmaz |

## 7. Riskler

- **İki pre-alpha bağımlılık.** Uncertis ve YKN'nin arayüzü değişebilir: sürüm sabitlenir, köprü tek dosyada kalır.
- **Dairesel güven.** Üç depo aynı kişinin: Uncertis, toporlogy için bağımsız doğrulama sayılmaz. SciPy ya da SALib ile çapraz kontrol WP14-T3'ün parçasıdır.
- **Not enflasyonu.** Yüzlerce not kimse tarafından okunmaz. Önce 10 iddia; ötekiler yalnız üretilir.
