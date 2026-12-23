# WP09 — Doğrusal olmayan yapısal mekanik ve kararlılık

**Kanıt etiketleri.** [K] kaynak okundu, hangi bölümü olduğu yazılı · [R] depoda uygulanmış ve test edilmiş · [T] bu paketin prototipinde ölçüldü ya da burada türetildi · [G] genel bilgi; uygulamadan önce kaynağından doğrulanacak · [A] yalnız özet ya da arama sonucu görüldü. P01–P21 prototipleri `prototypes/`, iş kimlikleri `schemas/research_tasks.json` içindedir.

**Karar.** İlk iş yeni yöntem değil, mevcut Newton döngüsünün onarımı: genel ağdaki geçmişe bağlı çözücü, sıradan bir J2 çubuğunda ağ inceltilince ikinci adımı reddediyor (P04). Yirmi satırlık bir öngörücü bunu düzeltiyor. Sonra var olan yol izleme, limit noktası ve kusur araçları Study yanıtına bağlanacak. Limit yükün tasarım türevi tek bir iç çarpımdır; ek çözüm istemez.

**Uyarı, bu paketteki her örnek için:** özdeğer burkulma yükü göçme yükü değildir. Kusursuz, doğrusal ön burkulmalı bir yapının çatallanma tahminidir; gerçek göçme yükü kusur, akma ve mod etkileşimiyle bunun altında, bazı plakalarda burkulma sonrası dayanımla üstünde olabilir. Sonuç alanları ayrı adlar taşır: `eigenvalue_load_factor`, `limit_load_factor`, `ultimate_load`.

## 1. Problemin tanımı

İnce cidarlı ve hafif yapılarda tasarımı çoğu zaman gerilme değil kararlılık belirler. Topoloji optimizasyonu, elemanları birbirine yakın burkulma yüklerine iterek kusur duyarlılığını artırabilir. Yalnız özdeğerle tasarlanan yapı, tahmin edilen yükü taşımayabilir.

## 2. Depodaki karşılığı

| Kimlik | Yetenek | Sınıf | Kod, test, belge | Not |
|---|---|:---:|---|---|
| C100 | Newton, yük adımı, yay uzunluğu, yer değiştirme denetimi (ızgara) | 5 | `solvers/newton.py:newton`<br>`solvers/continuation.py:arc_length`<br>+1<br>`test_nonlinear_solvers.py`<br>+1<br>`docs/olcumler/nonlineer_cozucu.md` | Study içinde yalnız yük denetimi. |
| C101 | Limit ve çatallanma noktası, dal değiştirme | 4 | `solvers/continuation.py:locate_critical`<br>`solvers/continuation.py:switch_branch`<br>+1<br>`test_bifurcation.py`<br>+2<br>`prereg/R07_bordered.md`<br>+1 | Kafes ve ızgara modellerinde. |
| C102 | Kusur duyarlılığı | 4 | `solvers/imperfection.py:imperfection_study`<br>`solvers/imperfection.py:southwell`<br>`test_imperfection.py`<br>`docs/olcumler/burkulma_kusur_onkayit.md` | Analiz; tasarım yanıtı değil. |
| C103 | Doğrusal burkulma kısıtlı topoloji optimizasyonu | 5 | `fem/buckling.py:LinearBuckling`<br>`optimization/buckling.py:BucklingLoadFactor`<br>+1<br>`test_buckling.py`<br>+3<br>`docs/vv_katalog.json` | Özdeğer yükü göçme yükü değildir. |
| C104 | Takipçi basınç | 5 | `fem/follower.py:FollowerPressure`<br>`test_follower.py`<br>`docs/vv_katalog.json` | Tek yük durumu. |
| C105 | Genel ağda geçmişe bağlı çözücü (küçük ve sonlu gerinim) | 4 | `fem/mesh/history.py:HistoryProblem`<br>`test_history_fem.py`<br>+2<br>`prereg/H_history.md`<br>+1 | Verilen yer değiştirmede öngörücü yok: J2 çubuğu 24×6×6 ağda ikinci adımda reddediliyor (P04). |
| C106 | Başlangıç burkulma sonrası (Koiter), kabuk ve kompozit burkulması | 7 | — | — |

Sınıflar: 1 uygulanmış ve doğrulanmış; 2 uygulanmış, doğrulaması eksik; 3 yalnız malzeme noktası ya da bölge hesabı; 4 sonlu eleman analizi var, optimizasyon bağı yok; 5 optimizasyonda var, kapsamı sınırlı; 6 deneysel ya da endüstriyel doğrulama yok; 7 yok. Bütün referanslar `02_CURRENT_CAPABILITY_MATRIX.md` içinde.

İstenen denge ve kararlılık listesinin durumu:

| İstenen | Durum |
|---|---|
| Toplam Lagrange, büyük dönme, geometrik rijitlik, malzeme teğeti | var [R] |
| Güncel Lagrange | alınmaz: aynı fiziği verir, ikinci bir kod yolu açar |
| Eşdönel (corotational) | yalnız kabuk için aday (T4 sonrası) |
| Takipçi yük teğeti | var, tek yük durumu [R] |
| Yay uzunluğu, yer değiştirme denetimi, otomatik adım | ızgara yolunda var [R]; genel ağda yok |
| Çizgi arama | `solvers/newton.py`'de var, `HistoryProblem` kullanmıyor |
| Limit ve çatallanma noktası, dal değiştirme | var [R] |
| Geri dönüş (snap-back) | ızgarada yay uzunluğuyla [R]; genel ağda dissipasyon denetimi gerekince |
| Yinelenen özdeğer, mod değişimi | KS toplamı kümeyi birlikte alıyor; küme ortadan kesilirse hata veriyor [R] |
| Sahte ve yerel modlar | düşük yoğunluktaki enerji payıyla işaretleniyor; yerel mod yalnız raporlanıyor [R] |
| Çok fazlı ve kompozit malzemede burkulma kısıtı | çok fazda sınanmadı; kompozit T4 |
| Koiter, mod etkileşimi, plastik burkulma, kabuk/kompozit burkulması | yok |

## 3. Eksik olan yetenek

1. Verilen yer değiştirmede tutarlı öngörücü, çizgi arama ve adım yarılama (genel ağ).
2. Limit yük ve son yükün Study yanıtı olması.
3. Kusura dayanıklı tasarım.
4. Katmanlı kabukta geometrik rijitlik.

## 4. Matematiksel temel

**Öngörücü.** Bugün adım, sınır değerini yazıp içeriyi eski yerinde bırakıyor; ilk artık, sınırdaki eleman katmanına yığılmış dev gerinimden geliyor. Tutarlı başlangıç:

$$K_{ff}\,\Delta u_f=-\big(r_f+K_{fp}\,\Delta\bar u_p\big),\qquad \Delta u_p=\Delta\bar u_p$$

**Kritik nokta.** $R(u,\lambda)=f_{int}(u)-\lambda f=0$, $K\phi=0$. $\phi^{\mathsf T}f\neq0$ ise limit, $\phi^{\mathsf T}f=0$ ise çatallanma.

**Limit yükün türevi** [T: denge denkleminin türevinden]. $\phi^{\mathsf T}$ ile çarpınca $du/dp$ terimi düşer:

$$\frac{d\lambda_c}{dp}=\frac{\phi^{\mathsf T}\,\partial_pf_{int}(u_c)}{\phi^{\mathsf T}f}$$

Yer değiştirme denetiminde geri dönüş noktası için aynı yol $\frac{d\delta_c}{dp}=-\frac{\phi^{\mathsf T}\partial_pf_{int}}{\phi^{\mathsf T}\partial_\delta f_{int}}$ verir. Bu, WP04'teki kayıp sıçrama teriminin aradığı büyüklüktür. İkisi de yalnız tek katlı kritik noktada geçerlidir; katlı noktada türev yönlüdür.

**Burkulma sonrası** (Koiter) [G]: $\lambda/\lambda_c=1+a\xi+b\xi^2+\dots$. Simetrik ve kararsızda (a = 0, b < 0) kusurlu yük:

$$\Big(1-\frac{\lambda_s}{\lambda_c}\Big)^{3/2}=\frac{3\sqrt3}{2}\sqrt{-b}\;|\bar\xi|\,\frac{\lambda_s}{\lambda_c}$$

Yani küçük bir kusur bile yükü $|\bar\xi|^{2/3}$ ile düşürür. Asimetrik dallanmada düşüş daha da hızlıdır ($|\bar\xi|^{1/2}$); eksenel basılan silindir bu sınıftadır. b'yi tasarımda sınırlamak, özdeğeri büyütmekten daha değerli olabilir.

## 5. Literatür araştırması

| Kaynak | Başlık | Erişim | Bu pakete katkısı | Bağlantı |
|---|---|---|---|---|
| NASA 1968 | Buckling of Thin-Walled Circular Cylinders | depo kaydı (burada açılmadı) | Silindir burkulmasında azaltma katsayısı; tasarım standardı, doğrulama değil. | [adres](https://ntrs.nasa.gov/citations/19690013955) |
| Koiter 1945 | Over de stabiliteit van het elastisch evenwicht | depo kaydı (burada açılmadı) | Kusur duyarlılığının asimptotik kuramı. | — |
| Ferrari ve Sigmund 2025 | Optimization of the Initial Post-Buckling Response of Trusses and Frames by an Asymptotic Approach | arama özeti | Kafes ve çerçevede ilk iki asimptotik katsayı; WP09-T3'ün baz çizgisi. | [10.1002/nme.70082](https://doi.org/10.1002/nme.70082) |
| Yazarı görülmedi, 2026 | Topology optimization for initial post-buckling structural response: an application of Koiter asymptotic theory | arama özeti | Sürekli ortam TO'sunda Koiter katsayıları yayımlandı: özgünlük riski yüksek. | [10.1007/s00158-026-04347-1](https://doi.org/10.1007/s00158-026-04347-1) |
| Ferrari ve Sigmund 2019 | Revisiting topology optimization with buckling constraints | depo kaydı (burada açılmadı) | Mevcut burkulma yanıtının kaynağı. | [10.1007/s00158-019-02253-3](https://doi.org/10.1007/s00158-019-02253-3) |
| Riks 1979 | An incremental approach to the solution of snapping and buckling problems | depo kaydı (burada açılmadı) | Yay uzunluğu. | — |

Erişim: depo kaydı (burada açılmadı) — 4; arama özeti — 2. Hiçbir kaynağın tam metni baştan sona okunmadı; denklemler etiketleriyle verilmiştir.

## 6. Alternatif yöntemlerin karşılaştırması

**Yol izleme**

| Yöntem | Limit noktası | Geri dönüş | Yola bağlı malzeme | Karar |
|---|---|---|---|---|
| Yük denetimi + çizgi arama | geçemez | geçemez | uygun | varsayılan |
| Yer değiştirme denetimi | geçer | geçemez | uygun | var |
| Yay uzunluğu (Riks, Crisfield) | geçer | geçer | boşalma dalına dönebilir | var; kök seçimi dissipasyonla |
| Dissipasyon denetimli | geçer | geçer | hasar ve kohezif için doğal | WP03/WP04 ihtiyaç duyunca |
| Güven bölgesi | — | — | GTN gibi sert yerel problemde | P2 |
| Dinamik gevşetme | atlar | atlar | uygun | alınmaz |

**Kararlılığa duyarlı tasarım**

| Formülasyon | Ne ölçer | Maliyet | Karar |
|---|---|---|---|
| Doğrusal burkulma kısıtı, KS | kusursuz çatallanma | 1 özdeğer + adjoint | var |
| Limit yük (geometrik doğrusal olmayan) | kusursuz limit | tam yol | **P1** (T2) |
| Belirli kusurla limit yük | bir kusur biçimi | tam yol × kusur | P1'in ikinci adımı |
| En kötü kusur | modların alt uzayı | min–max | P2 |
| b katsayısı kısıtı | kusur duyarlılığı | iki ek çözüm | P2 (T3); yayımlandı (Ferrari ve Sigmund 2025 [A]) |

## 7. Önerilen algoritma

1. **T1:** `HistoryProblem.step` içinde öngörücü; ardından `solvers/newton.py`'nin çizgi araması; reddedilen adımda durum geri alınır, adım yarılanır.
2. **T2:** Yol izleme → `locate_critical` → $\lambda_c$ ve $\phi$ → yukarıdaki türev. Tasarım iterasyonunda önceki kritik noktadan sıcak başlama.
3. Kritik nokta katlıysa (iki özdeğer %1 içinde) yanıt reddedilir ve KS toplamına geçilir.
4. **T4:** Kabukta $K_\sigma$ katman bileşkelerinden; ortotropik plaka kapalı biçimiyle sınama.
5. **T3:** b katsayısı ikinci mertebe alandan; yol izlemedeki eğrilikle karşılaştırma.

## 8. Pseudocode

```text
limit_load_response(design, load):
    path ← arc_length(problem(design), start = last accepted state scaled)
    i ← find_critical(path);   if none before λ_max: return λ_max with status "no limit found" (no gradient)
    c ← locate_critical(path, i);   if c.multiplicity > 1: raise RepeatedCritical → use KS branch
    φ ← c.null_vector
    if |φᵀ f| < tol·‖φ‖‖f‖: status "bifurcation"; do not report as limit load
    dλ/dE_e ← φᵀ (∂f_int/∂E_e)(u_c) / φᵀ f
    return λ_c, dλ, {eigenvalue_load_factor of the unloaded state, status}
```

## 9. Modül ve API taslağı

```python
# fem/mesh/history.py (değişiklik)
def step(self, step, f_ext=None, prescribed=None, *, predictor: bool = True, search: bool = True) -> StepResult: ...
# optimization/stability.py (yeni)
class LimitLoad(Response):        # name = "limit_load_factor"
    def __init__(self, problem_builder, settings: ArcLengthSettings, imperfection=None): ...
class ImperfectionSensitivity(Response): ...      # T3
# fem/shell_buckling.py (yeni)
class ShellBuckling: ...          # LinearBuckling ile aynı arayüz
```

Öngörücü varsayılan olduğunda kayıtlı sonuçların değişmediği test edilir; değişirse seçenek kapalı başlar.

## 10. Veri tipleri

Yol noktaları mevcut `ContinuationPath`; kritik nokta `CriticalPoint` (λ, u, φ, katlılık). Study sonucu yeni alanlar: `limit_load_factor`, `critical_status` ("limit", "bifurcation", "none"), `imperfection`.

## 11. Differentiability

- Limit yük: tek katlı noktada düzgün; formül tek iç çarpım.
- Limit noktasında **yer değiştirme** türevi yoktur (sonsuza gider); sabit yükte son yer değiştirme sıçrar (P09).
- Mod yer değiştirince en küçük yük kırıktır; KS ile C¹.
- Çatallanmada kusursuz yapının türevi, kusurlu yapınınkine sürekli bağlanmaz. Tasarımda bu yüzden küçük, sabit bir kusur önerilir.

## 12. Sayısal riskler

P04 [T], J2 çubuğu, %0,2 ve %0,4 gerinime iki adım, adım başına Newton iterasyonu:

| Ağ (H8) | Kütüphane | Öngörücüyle |
|---|---|---|
| 8×2×2 | 4, 5 | 4, 6 |
| 16×4×4 | 6, 7 | 4, 7 |
| 24×6×6 | 7, **reddedildi** | 5, 7 |
| 32×8×8 | 6, **reddedildi** | 5, 8 |

Öteki riskler: boşluk elemanlarında sahte burkulma modu (depoda enerji ara değerlemesi ve ceza ayrımı var [R]); yay uzunluğunun hasarlı malzemede elastik dala dönmesi; `spd_factor_solve`'un belirsiz matrisi kabul etmesi (R13 kaydı) kritik nokta sonrasında yanlış sonuç verir, `IndefiniteDirectSolver` kullanılmalı.

## 13. Parametre ve birim gereksinimleri

Kusur biçimi ve genliği (m) ya ölçümden ya da üretim toleransından; kaynak yazılır. Silindirde azaltma katsayısı yeniden yazılmaz: Uncertis'in `engineering/aerospace/shell_buckling.py` modülü NASA/SP-8007-2020/REV 2'nin 9 ve 10 numaralı denklemlerini, Koiter'in eksenel simetrik kusur yasasını ve olasılıksal azaltmayı zaten taşıyor. Toporlogy'deki kayıt 1968 sürümünü gösteriyor; REV 2'ye güncellenir. Bu katsayı tasarım kuralıdır, doğrulama verisi değildir.

## 14. Doğrulama problemleri

- von Mises kafesi: limit yük kapalı biçimde; türev merkezi farkla ≤ 1e-6.
- Yay–çubuk modeli: çatallanma ve ikincil dal [R].
- Ortotropik basit mesnetli plaka: $N_{cr}=\frac{\pi^2}{b^2}\big[D_{11}(\tfrac{m b}{a})^2+2(D_{12}+2D_{66})+D_{22}(\tfrac{a}{m b})^2\big]$ [G].
- Kusurlu kiriş: Southwell çizgisi [R].

| Kimlik | Problem | Karşılaştırılan | Referans | Eşiğin dayanağı | Durum |
|---|---|---|---|---|---|
| B14 | Doğrusal olmayan burkulma | kritik yük, ikincil dal | depodaki yay–çubuk modeli | 1e-8 göreli | depoda |
| B15 | Ani geçiş (snap-through) | limit yük, yol | von Mises kafesi | 1e-9 | depoda |

## 15. Beklenen yakınsama davranışı

Newton karesel (öngörücüyle ilk iterasyondan sonra). Kritik yük ağla h² (H8 uyumsuz modla) ve üstten. b katsayısı bir mertebe yavaş, çünkü ikinci mertebe alan ister.

## 16. Performans beklentisi ve ölçümü

Bugün 8 019 serbestlikte iki adım 36,6 s, 38 475'te 402,6 s (P11). WP11-T1 ve WP17-T5 prototipte uygulanınca aynı iki koşu 1,83 s ve 19,7 s sürdü (P20). Limit yük yanıtı iterasyon başına bir tam yol ister: 15–40 doğrusal çözüm (tahmin); sıcak başlamayla azalması ölçülür.

## 17. Bağımlılıklar

Başka paketlerden beklenen: WP01-T2 (Uygunluk takımı), WP03-T1 (Katmanlı MITC4 kabuk), WP15-T4 (Olay kuralı). Bu paketin açtığı işler: WP03-T3, WP04-T5, WP06-T1, WP11-T3, WP12-T4, WP13-T1, WP15-T1, WP16-T3, WP18-T1, WP18-T5.

## 18. Aşamalı uygulama planı

| İş | İçerik | Boyut (benzer iş: kod/test/test sayısı) | Önce | Grup | Puan | Kilometre taşı |
|---|---|---|---|:---:|---:|:---:|
| WP09-T1 | HistoryProblem'de teğet öngörücü, çizgi arama ve adım denetimi | S (newton.py (229 satır) kullanımı) | WP01-T2 | P0 | 4.27 | M0 |
| WP09-T4 | Katmanlı kabukta geometrik rijitlik ve burkulma yanıtı | M (burkulma (375 satır) + kabuk) | WP03-T1 | P1 | 3.75 | M3 |
| WP09-T2 | Doğrusal olmayan kararlılık Study yanıtı: limit yük ve son yük | M (continuation.py + nonlinear.py bağı) | WP15-T4 | P1 | 3.54 | M5 |
| WP09-T3 | Başlangıç burkulma sonrası katsayıları ve kusura dayanıklı tasarım | L (imperfection.py (204) + buckling (375)) | WP09-T2 | P1 | 3.19 | M5 |

Boyut, depoda bitmiş benzer bir dilimin satır sayısıyla verilir; takvim süresi verilmez.

## 19. Kabul ölçütleri

- **WP09-T1** — J2 çubuğu 32×8×8'de iki adımda yakınsar (bugün 24×6×6'dan sonra reddediliyor); GTN çubuğunda kabul edilen tek adım en az 20 kat büyür; mevcut kayıtlı sonuçlar değişmez.
- **WP09-T2** — von Mises kafesinde limit yük türevi ≤ 1e-6; özdeğer burkulması ile göçme yükü ayrı alanlarda.
- **WP09-T3** — b katsayısı yol izleme ile ≤ %2; Ferrari ve Sigmund 2025 kafes örnekleri.
- **WP09-T4** — ortotropik plakada kapalı biçim ≤ %1; silindirde NASA SP-8007 azaltma katsayısı ayrı yazılır.

## 20. Mimariye uyum

`HistoryProblem` kendi Newton döngüsünü bırakıp `solvers/newton.py`'yi kullanır; iki döngü bire iner. `LimitLoad`, `requires` alanıyla yalnız `NonlinearElasticity` fiziğinde açılır; başka fizikle kurulmaya çalışılırsa kurallar tablosu reddeder.

## 21. Açık bilimsel sorular

- Topoloji optimizasyonu tasarımları kusura gerçekten daha mı duyarlı? Aynı kütlede özdeğer kısıtlı ve limit yük kısıtlı iki tasarım, aynı kusur ailesiyle karşılaştırılabilir.
- Kritik noktanın türü tasarım sırasında limit ↔ çatallanma arasında değişince hangi yanıt tanımı sürekli kalır?

## 22. Kapsam dışı

Güncel Lagrange ikinci kod yolu; dinamik burkulma; sürünme burkulması; çok sayıda etkileşen modun tam Koiter kuramı (en çok üç mod); silindir kabuk göçmesinin sertifikasyon düzeyinde tahmini.
