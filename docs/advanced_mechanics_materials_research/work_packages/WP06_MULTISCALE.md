# WP06 — Çok ölçekli mekanik ve hesaplamalı homojenleştirme

**Kanıt etiketleri.** [K] kaynak okundu, hangi bölümü olduğu yazılı · [R] depoda uygulanmış ve test edilmiş · [T] bu paketin prototipinde ölçüldü ya da burada türetildi · [G] genel bilgi; uygulamadan önce kaynağından doğrulanacak · [A] yalnız özet ya da arama sonucu görüldü. P01–P21 prototipleri `prototypes/`, iş kimlikleri `schemas/research_tasks.json` içindedir.

**Karar.** Doğrusal homojenleştirme güçlü; dokunulmayacak. FE², malzeme sözleşmesinin arkasına çekirdekte tek satır değişmeden oturuyor (P07). Ama maliyeti onu **referans** yapar, günlük araç değil. Sıra: FE² referansı → RVE protokolü → indirgenmiş model. Isıl-elastik homojenleştirme küçük ve hemen yapılabilir. Eşzamanlı makro–mikro tasarım P3'te bekler.

## 1. Problemin tanımı

Kafes, kompozit ve gözenekli malzemede yapı hesabı mikro geometriyi çözemez. Doğrusal elastikte tek bir etkin tensör yeter. Akma, hasar ya da viskoelastisite başlayınca etkin yanıt yola bağlıdır ve tek tensör yoktur.

Üç sonuç türü her raporda ayrı yazılır:

| Etiket | Ne demek | Hatası |
|---|---|---|
| **çözülmüş** (FE²) | her makro noktada mikro denge çözüldü | iki ayrıklaştırma + ölçek ayrımı |
| **indirgenmiş** (ROM) | mikro denge küçük bir tabanda çözüldü | + izdüşüm ve kübatür; kestirimi var |
| **vekil** | veriden öğrenilmiş yasa | eğitim dışına ait güvence yok |

## 2. Depodaki karşılığı

| Kimlik | Yetenek | Sınıf | Kod, test, belge | Not |
|---|---|:---:|---|---|
| C070 | Periyodik homojenleştirme ve duyarlılığı (ızgara, genel ağ), üç sınır koşulu | 5 | `fem/homogenization.py:homogenize_elasticity`<br>`fem/mesh/homogenization.py:homogenize_mesh_elasticity`<br>+1<br>`test_homogenization.py`<br>+2<br>`prereg/MH_mesh_homogenization.md`<br>+1 | Doğrusal elastik ve iletim. |
| C071 | FFT önkoşullu homojenleştirme | 4 | `fem/homogenization_fft.py:homogenize_fft`<br>`test_lattice.py`<br>`prereg/TMD_T10_lattice.md` | Doğrusal elastik. |
| C072 | Ortalama alan kuramları ve sınırlar | 3 | `core/micromechanics.py:mori_tanaka_sphere`<br>`core/micromechanics.py:hs_bounds`<br>+1<br>`test_micromechanics.py`<br>`foundations/MICROMECHANICS.md` | İzotropik fazlar, küresel katkı. |
| C073 | Ters homojenleştirme (hücre tasarımı) | 5 | `optimization/cell_topology.py:optimize_cell`<br>`optimization/homogenization_responses.py:EffectiveStiffness`<br>`test_cell_topology.py`<br>+2<br>`prereg/IH_inverse_homogenization.md`<br>+1 | Doğrusal elastik hedefler; dayanım yok. |
| C074 | FE² ve doğrusal olmayan homojenleştirme | 7 | — | Prototip P07: sözleşmeye uyan RVE modeli, Hill–Mandel 2,5e-13. |
| C075 | İndirgenmiş model: POD–Galerkin, hata sınırıyla | 4 | `optimization/rom.py:PODModel`<br>`test_rom.py`<br>`docs/vv_katalog.json` | Doğrusal elastik, parametrik; hiper indirgeme yok. |
| C076 | Etkin ısıl genleşme | 7 | — | İletkenlik var (C070). |

Sınıflar: 1 uygulanmış ve doğrulanmış; 2 uygulanmış, doğrulaması eksik; 3 yalnız malzeme noktası ya da bölge hesabı; 4 sonlu eleman analizi var, optimizasyon bağı yok; 5 optimizasyonda var, kapsamı sınırlı; 6 deneysel ya da endüstriyel doğrulama yok; 7 yok. Bütün referanslar `02_CURRENT_CAPABILITY_MATRIX.md` içinde.

## 3. Eksik olan yetenek

1. Doğrusal olmayan homojenleştirme (FE²).
2. RVE boyutu ve örnek sayısı için yazılı protokol.
3. Hiper indirgeme. Mevcut POD doğrusal ve parametrik.
4. Etkin ısıl genleşme; iletkenlikle aynı kayıtta.
5. Hedef olarak dayanım: ters homojenleştirme bugün yalnız rijitlik hedefi alıyor.

## 4. Matematiksel temel

Birinci mertebe homojenleştirme ve Hill–Mandel koşulu:

$$u=Ex+v,\quad v\ \text{periyodik},\qquad \Sigma=\frac{1}{|Y|}\int_Y\sigma\,dV,\qquad \Sigma:\dot E=\frac1{|Y|}\int_Y\sigma:\dot\varepsilon\,dV$$

Tutarlı makro teğet, mikro dengenin statik yoğunlaştırmasıdır. $X$ birim makro gerinimin düğüm alanı, $T$ periyodik bağ matrisi:

$$\mathbb C^{M}=\frac1{|Y|}\Big[X^{\mathsf T}KX-X^{\mathsf T}KT\,(T^{\mathsf T}KT)^{-1}T^{\mathsf T}KX\Big]$$

Sınır koşulu sıralaması, doğrusal elastikte ve potansiyelli doğrusal olmayan yanıtta: düzgün çekme (SUBC) ≤ periyodik (PBC) ≤ düzgün yer değiştirme (KUBC). Depo bunu doğrusalda ölçüyor [R].

**Etkin genleşme.** İki izotropik fazda, ikisinde de aynı gerilmeyi veren düzgün gerinim seçilip üst üste bindirilirse Levin bağıntısı çıkar [T: türetildi]:

$$\alpha^*=\alpha_1+(\alpha_2-\alpha_1)\,\frac{1/K^*-1/K_1}{1/K_2-1/K_1}$$

Yani iki fazda α* için yeni bir mikro çözüm gerekmez; K* yeterlidir. Üç fazda ve anizotropide gerekir.

**İndirgeme.** $v\approx\Phi a$, $\Phi\in\mathbb R^{n\times r}$ ve ampirik kübatür: $\int_Y f\,dV\approx\sum_{g\in\mathcal G}w_gf_g,\ w_g\ge0,\ |\mathcal G|\ll n_g$. Negatif olmayan ağırlık, indirgenmiş teğetin pozitif tanımlı kalmasını sağlar.

## 5. Literatür araştırması

| Kaynak | Başlık | Erişim | Bu pakete katkısı | Bağlantı |
|---|---|---|---|---|
| Yazarı görülmedi, 2025 | Empirical Hyper Element Integration Method (EHEIM) with unified integration criteria for efficient hyper-reduced FE2 simulations | arama özeti | FE² hiper indirgeme (WP06-T2). | [adres](https://www.sciencedirect.com/science/article/pii/S0167663625002066) |
| Yazarı görülmedi, 2026 | Dimensional hyperreduction of nonlinear finite element models via empirical cubature with manifold-adaptive weights | arama özeti | Geçmişe bağlı hasarda ampirik kübatür. | [adres](https://arxiv.org/abs/2609.03068) |
| Yazarı görülmedi, 2025 | Hyper-Reduction Techniques for Efficient Simulation of Large-Scale Engineering Systems | arama özeti | Hiper indirgeme olmadan hız kazancının doğrusal olmayan problemde düştüğünü gösteren örnek. | [10.1007/s11831-025-10299-4](https://doi.org/10.1007/s11831-025-10299-4) |
| Ladecky ve diğerleri 2023 | An optimal preconditioned FFT-accelerated finite element solver for homogenization | depo kaydı (burada açılmadı) | homogenization_fft'nin kaynağı; doğrusal olmayan genişletme. | — |
| Schapery 1968 | Thermal expansion coefficients of composite materials based on energy principles | depo kaydı (burada açılmadı) | Etkin genleşme sınırları (WP06-T4). | [10.1177/002199836800200308](https://doi.org/10.1177/002199836800200308) |
| Amouzou-Adoun ve diğerleri | A robust and versatile parallel FFT-based mechanical solver for general non-periodic and periodic boundary conditions | yalnız künye | FFT çözücüsünün periyodik olmayan sınırlara genişlemesi. | [10.2139/ssrn.7075197](https://doi.org/10.2139/ssrn.7075197) |

Erişim: arama özeti — 3; depo kaydı (burada açılmadı) — 2; yalnız künye — 1. Hiçbir kaynağın tam metni baştan sona okunmadı; denklemler etiketleriyle verilmiştir.

## 6. Alternatif yöntemlerin karşılaştırması

| Yöntem | Ne zaman | Maliyet | Karar |
|---|---|---|---|
| Mori–Tanaka, Hashin–Shtrikman | ön tasarım, sınır denetimi | ~0 | var; doğrusal olmayanda yalnız sınır |
| Asimptotik homojenleştirme | doğrusal | 6 mikro çözüm | var |
| FFT | düzenli ızgara, yüksek kontrast | ızgarayla neredeyse doğrusal | var; doğrusal olmayanı WP05-T3 ile |
| FE² | referans, doğrulama | aşağıdaki tablo | **P1** |
| POD + ampirik kübatür | aynı hücre, çok makro nokta | çevrimdışı eğitim + hızlı çevrimiçi | P2 |
| Sinir ağı vekili | çok sorgu, dar yol ailesi | eğitim verisi FE²'den | yalnız indirgenmişin yetmediği gösterilirse |
| İkinci mertebe homojenleştirme | ölçek ayrımı zayıf, gradyan etkisi | makroda C¹ ya da karma eleman | alınmaz; ölçek ayrımı ölçütü (WP07-T3) yeterli |

**FE² maliyeti** (P07, bir iş parçacığı) [T]. Son sütun, 10⁴ makro nokta × 20 adım × 4 makro iterasyon için basit çarpımdır, ölçüm değildir:

| Mikro serbestlik | Makro nokta başına | J2 malzeme noktasına oran | 8·10⁵ değerlendirme |
|---:|---:|---:|---:|
| 156 | 19 ms | 2,7·10⁴ | 4,2 saat |
| 620 | 66 ms | 1,0·10⁵ | 14,7 saat |
| 2 396 | 457 ms | 4,4·10⁵ | 4,2 gün |
| 9 380 | 2 243 ms | 3,2·10⁶ | 20,8 gün |

Bu tablo iki boyutludur; üç boyut daha pahalıdır. Bu maliyetle FE² yalnız küçük makro problemde referans üretir; 50 kat ve üstü indirgeme olmadan yapı hesabına girmez.

**FE²'nin alt konuları**

| Konu | Karar |
|---|---|
| Geçmişin taşınması | mikro durum, makro noktanın iç durumudur; sözleşmenin saflık kuralı yeterli |
| Mikro yapının yeniden başlatılması | reddedilen adımda son kabul edilen durum; çözüm sırasında hücre değiştirilmez |
| İç içe Newton | mikro tolerans makro artığa bağlanır: önce gevşek, sonda sıkı |
| Paralel mikro çözümler | bağımsız işler; WP17-T3 |
| Uyarlamalı RVE | elastik kalan noktada etkin tensör, yalnız akan noktada mikro çözüm; geçiş eşiği rapora yazılır |
| Çevrimdışı ve çevrimiçi ayrım | T2: eğitim yolları kayıtlı, çevrimiçi yalnız kübatür noktaları |
| Plastisite, viskoelastisite, hasar | ilk ikisi P07 düzeneğiyle; hasar yalnız yerelleşmeden önce (Bölüm 12) |

**Malzeme tasarımı**

| Konu | Depoda | Karar |
|---|---|---|
| Ters homojenleştirme, hedef tensör, negatif Poisson (auxetic) | var [R] | sonlu numune sınaması eklenir (Bölüm 14) |
| Uç rijitlik/kütle | Hashin–Shtrikman sınırı var [R] | sonuç sınıra uzaklığıyla verilir |
| Negatif ısıl genleşme | yok | iki malzeme ve boşluk gerekir [G]; T4'ün α*'ı olmadan başlanmaz |
| Yönlü ısıl iletkenlik | etkin iletkenlik var [R] | T4'te hedef olur |
| Dereceli malzeme | kademeli jiroid örneği var [R] | WP07-T1 ile yönlü hâle gelir |
| Çok malzemeli hücre | ızgara tasarımında çok faz var; hücre tasarımında yok | negatif genleşme istenirse |
| Eşzamanlı ve hiyerarşik tasarım | yok | P3 (T5): komşu hücrelerin uyumu ve üretilebilirliği çözülmeden sonuç yalnız sayısaldır |

## 7. Önerilen algoritma

1. `RVEModel`: durumda mikro yer değiştirme ve mikro iç değişkenler; `evaluate` mikro Newton'u çalıştırır.
2. Makro çözücü değişmez, ama WP09-T1'deki öngörücü şart: öngörücüsüz HistoryProblem ilk makro adımı reddediyor [T].
3. Mikro yakınsamazsa makro adım reddedilir; adım yarılanır, son kabul edilen mikro durumdan başlanır.
4. Mikro çözümler bağımsızdır; süreç havuzunda koşar, sonuç toplama sırası sabit (bit düzeyinde aynı).
5. ROM: FE² yollarından anlık görüntü → POD → ampirik kübatür → hata göstergesi (tam ağda artık).

## 8. Pseudocode

```text
RVEModel.evaluate(E, committed{u_micro, z_micro}, request):
    for each macro point p (independent):
        u ← u_micro[p] + predictor(E[p] − E_n[p])                 # X·ΔE + fluctuation from the last tangent
        repeat micro Newton on Tᵀ f_int(u, z) = 0
        if not converged: raise ReturnMappingFailure(point = p, reason)
        Σ ← mean stress;  ℂ ← static condensation of the last K
        W ← mean micro energy;  D ← mean micro dissipation
        check |Σ:ΔE − (ΔW + D)| ≤ order(step)                     # reported, not enforced
    return MaterialResponse(Σ, ℂ, W, trial{u, z}, D, diagnostics{micro_iterations})
```

## 9. Modül ve API taslağı

```python
# fem/mesh/rve.py (yeni; P07'deki sınıfın temizlenmiş hâli)
class RVEModel:                       # malzeme sözleşmesi; kinematics "small", sonra "finite"
    def __init__(self, mesh, phases: Mapping[int, ConstitutiveModel], lattice, *, bc="periodic", workers=1): ...
def rve_study(builder, sizes, samples, bcs=("SUBC", "PBC", "KUBC")) -> RVEReport: ...
# optimization/rom.py (genişletme)
class HyperReducedRVE:                # aynı sözleşme, etiketi "reduced"
    @classmethod
    def train(cls, rve: RVEModel, paths, rank, tol) -> "HyperReducedRVE": ...
# core/micromechanics.py (genişletme)
def levin_expansion(alpha1, alpha2, K1, K2, K_eff) -> float: ...
```

Her üç nesne `label ∈ {"resolved", "reduced", "surrogate"}` taşır ve bu etiket sonuç dosyasına kadar gider.

## 10. Veri tipleri

Durum: `u` (n, ndof_mikro) float64, mikro iç değişkenler (n, ng, …). 10⁴ makro nokta × 2 396 serbestlik × 8 B = 0,19 GB; 9 380 serbestlikte 0,75 GB, iç değişkenler bunun üstüne. Bellek, süreden sonra ikinci sınırdır.

## 11. Differentiability

Mikro denge kapalı fonksiyondur; makro duyarlılık yoğunlaştırılmış teğetle ve WP15-T2'deki çarpımlarla çıkar. Mikro yapıda bir olay (akma, temas) makroda ortalamayla yumuşar ama yok olmaz. ROM'un türevi FE²'ninkine yakınsamak zorunda değildir: taban türevi temsil edecek biçimde eğitilmemişse sapar. Bu yüzden ROM ile tasarımda türev hatası ayrıca ölçülür.

## 12. Sayısal riskler

- **Yumuşama:** RVE'de yerelleşme başlayınca hücre boyutuna bağlı sonuç çıkar; homojenleştirme anlamını yitirir. Mikro teğetin eliptikliği izlenir, kaybolunca durulur.
- **Mikro başlangıç:** makro adım reddedilince mikro durumun geri alınması; sözleşmenin saflık kuralı bunu sağlıyor.
- **Tekil bağ:** periyodik düğüm eşleşmesi toleransla yapılırsa sessiz hata; mevcut kod eşleşmeyeni reddediyor [R].
- **Ampirik kübatür** eğitim yolunun dışında enerji dengesini bozabilir; gösterge zorunlu.

## 13. Parametre ve birim gereksinimleri

Yeni malzeme parametresi yok; her faz kendi kartını taşır. RVE boyutu hücre sayısı (—), hedef belirsizlik göreli (—). α 1/K, k W/(m·K).

## 14. Doğrulama problemleri

P07 [T]: elastik sınırda mevcut homojenleştirme ile 2,5e-12; tek fazlı hücrede malzeme noktası ile 1,2e-15; Hill–Mandel 2,5e-13; teğet 5,4e-9; makro iterasyon 1, 1, 3, 3, 4, 4.

| Kimlik | Problem | Karşılaştırılan | Referans | Eşiğin dayanağı | Durum |
|---|---|---|---|---|---|
| B23 | Mikro yapı homojenleştirmesi | etkin C, sınır sırası | depo kaydı MH, MB; Hashin–Shtrikman | 1e-14 (iki uygulama) | depoda |
| B33 | FE² tutarlılığı | Hill–Mandel, teğet, tek fazlı sınır | P07: 2,5e-13; 5,4e-9; 1,2e-15 | sonlu fark hatası | prototip |

**Sıra dışı özelliklerin gerçekliği.** Negatif Poisson, negatif genleşme ve uç rijitlik/kütle tasarımları sonsuz periyodik ortamın özelliğidir. Rapor üç ek satır taşır: (i) 2, 4, 8 hücrelik sonlu numunede aynı özellik, (ii) en küçük duvar kalınlığı üretim sınırıyla, (iii) kullanılan fazların gerçekten var olan bir malzeme çifti olup olmadığı. Depodaki negatif Poisson hücresi (i) sınamasını henüz görmedi.

## 15. Beklenen yakınsama davranışı

Mikro ağda h² (elastik), plastik bölgede daha yavaş. Hücre sayısı N ile sınır koşulu farkı yaklaşık 1/N. Rastgele mikro yapıda örnek ortalamasının standart hatası 1/√M; M hedef güven aralığından seçilir.

## 16. Performans beklentisi ve ölçümü

WP11-T1 (eleman çarpımı) mikro çözümü de hızlandırır; kazancı yeniden ölçülmeden yazılmaz. ROM'un kabul sınırı makro nokta başına en az 50 kat. Ölçüm: aynı makro yolda FE² ve ROM süresi, ve çevrimdışı eğitim süresi ayrı satırda.

## 17. Bağımlılıklar

Başka paketlerden beklenen: WP07-T2 (Kafes dayanım zarfı), WP09-T1 (HistoryProblem'de teğet öngörücü, çizgi arama ve adım denetimi), WP11-T1 (Eleman çarpımlarının iki adımda kurulması (yedi yer)). Bu paketin açtığı işler: WP07-T2, WP17-T3.

## 18. Aşamalı uygulama planı

| İş | İçerik | Boyut (benzer iş: kod/test/test sayısı) | Önce | Grup | Puan | Kilometre taşı |
|---|---|---|---|:---:|---:|:---:|
| WP06-T4 | Isıl-elastik homojenleştirme: etkin genleşme ve iletkenlik aynı kayıtta | S (T10 kafes (520/241/15) dilimi) | — | P1 | 3.90 | M6 |
| WP06-T1 | FE² referansı: RVE'nin malzeme sözleşmesi üstünden çağrılması | M (H7 geçmiş FE dilimi) | WP09-T1, WP11-T1 | P1 | 3.42 | M6 |
| WP06-T3 | RVE protokolü: üç sınır koşulu, boyut ve örnek yakınsaması | S (MB dilimi (mesh bounds)) | WP06-T1 | P1 | 3.46 | M6 |
| WP06-T2 | İndirgenmiş homojenleştirme: POD ve ampirik kübatür | M (rom.py (188 satır) + yeni) | WP06-T1 | P1 | 3.33 | M6 |
| WP06-T5 | Eşzamanlı makro ve mikro tasarım | L (hücre tasarımı (cell_topology.py) + Study) | WP06-T4, WP07-T2 | P3 | 2.65 | M7 |

Boyut, depoda bitmiş benzer bir dilimin satır sayısıyla verilir; takvim süresi verilmez.

## 19. Kabul ölçütleri

- **WP06-T1** — Hill–Mandel ≤ 1e-11; tutarlı teğet ≤ 1e-7; makro Newton karesel yakınsar.
- **WP06-T2** — eğitim dışı yolda hata ≤ %2 ve hata kestirimi; makro nokta başına maliyet en az 50 kat düşer; kesin, indirgenmiş ve vekil sonuçlar ayrı etiketlenir.
- **WP06-T3** — doğrusal olmayan yanıtta SUBC ≤ PBC ≤ KUBC; örnek sayısı güven aralığından seçilir.
- **WP06-T4** — iki fazlı izotropikte Levin bağıntısı ≤ 1e-10; Rosen–Hashin sınırları.
- **WP06-T5** — tek ölçekli çözümle aynı kütlede karşılaştırma; doğrudan çözülen yapıda doğrulama.

## 20. Mimariye uyum

`RVEModel` `fem/mesh` içinde durur, çünkü bir FE problemi çözer; `core` onu bilmez. Makro tarafta `HistoryProblem` için sıradan bir modeldir. Study'ye giriş yalnız indirgenmiş modelle ve etiketiyle.

## 21. Açık bilimsel sorular

- Hiper indirgenmiş bir RVE'nin **tasarım türevi** için hata sınırı kurulabilir mi?
- Kademeli kafeste (hücre özellikleri komşular arasında değişir) periyodiklik varsayımının hatası, yoğunluk gradyanından kestirilebilir mi? (WP07-T3 veri üretir.)

## 22. Kapsam dışı

İkinci mertebe homojenleştirme; elastik dalga ve bant aralığı tasarımı; yerelleşen mikro yapının makro çatlağa bağlanması; atomistik ölçek; genel amaçlı sinir ağı malzeme yasası.
