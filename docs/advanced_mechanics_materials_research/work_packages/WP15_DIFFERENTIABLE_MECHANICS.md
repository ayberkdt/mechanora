# WP15 — Türevlenebilir mekanik ve ileri tasarım optimizasyonu

**Kanıt etiketleri.** [K] kaynak okundu, hangi bölümü olduğu yazılı · [R] depoda uygulanmış ve test edilmiş · [T] bu paketin prototipinde ölçüldü ya da burada türetildi · [G] genel bilgi; uygulamadan önce kaynağından doğrulanacak · [A] yalnız özet ya da arama sonucu görüldü. P01–P21 prototipleri `prototypes/`, iş kimlikleri `schemas/research_tasks.json` içindedir.

**Karar.** Depoda geçmişe bağlı üç ayrı adjoint var ve üçü de kendi yapı sınıfına gömülü. Bunların yerine tek bir genel adjoint kurulacak; her malzeme yalnız kendi yerel çarpımını (VJP) sağlayacak. Bununla birlikte bir **olay kuralı** geliyor: türevin olmadığı yerde sayı döndürülmez. Yeni optimize edici eklenmiyor; var olanlar ortak ölçütle ve saçılımla karşılaştırılacak.

## 1. Problemin tanımı

İleri çözümün doğru olması türevin doğru olduğunu göstermez. Üç ayrı hata türü var:

1. **Eksik zincir:** geçmiş değişkeninin katkısı unutulur.
2. **Olay:** akma, temas, hasar, mod değişimi; türev sol ve sağda farklıdır ya da yoktur.
3. **Kararsız yol:** türev doğru ama tasarım yuvarlama hatasına duyarlı; aynı girdi başka işlemcide başka tasarım verir.

Üçüncüsü deponun kendi ölçümü: 22 örneğin 16'sı işlemci yollarında aynı amacı 1e-6 içinde veriyor; ikisinde katı elemanların %1'inden fazlası değişiyor (P12) [T].

## 2. Depodaki karşılığı

| Kimlik | Yetenek | Sınıf | Kod, test, belge | Not |
|---|---|:---:|---|---|
| C160 | Tasarım zinciri ve doğrusal çözücü adjointi | 1 | `design/chain.py:Chain`<br>`fem/elastic.py:Elasticity`<br>+1<br>`test_gradients.py`<br>+1<br>`docs/mimari_plan.md` | — |
| C161 | Kapalı türev aracı | 1 | `optimization/implicit.py:ImplicitState`<br>`test_implicit.py`<br>`docs/vv_katalog.json` | Genel geçmiş adjointinin çekirdeği olabilir. |
| C162 | Geçmiş adjointi: viskoelastik, sürünme, J2 | 5 | `optimization/viscoelastic_topology.py:ViscoelasticStructure`<br>`optimization/creep_topology.py:norton_update_torch`<br>`test_checkpoint_adjoint.py`<br>+2<br>`prereg/D3_checkpoint.md` | Üç ayrı uygulama; HistoryProblem türevsiz. |
| C163 | Sözleşme modellerinin parametre ve durum türevi | 7 | — | — |
| C164 | Optimize ediciler: OC, MMA, GCMMA, SiMPL | 1 | `optimizers/oc.py:OC`<br>`optimizers/mma.py:MMA`<br>+2<br>`test_mma.py`<br>+2<br>`docs/deriving_methods.md` | Küresel yakınsama iddiası yok; doğru. MMA ve GCMMA amacı ilk değerine bölüyor: ilk değer sıfıra yakınsa kısıt aşılıyor ve sonuç uygun değil diye işaretleniyor (P21). |
| C165 | Yerel kısıtlar, artırılmış Lagrange, dayanıklı ve güvenli formülasyonlar | 5 | `optimization/local.py:AugmentedLagrangian`<br>`optimization/robust.py:RobustCompliance`<br>+1<br>`test_stress_regions.py`<br>+2<br>`docs/deriving_methods.md` | — |
| C167 | Gerilme ve kırılma indeksi kısıtları, bölgesel toplama | 5 | `optimization/stress.py:VonMises`<br>`optimization/stress.py:FailureIndex`<br>+2<br>`test_stress.py`<br>+3<br>`docs/vv_katalog.json`<br>+1 | Izgara; genel ağda yok. Yakınsamamış koşular işlemci yoluna duyarlı (P12). |
| C168 | Üretim, uzunluk ölçeği ve bağlantılılık | 5 | `design/manufacturing.py:AMFilter`<br>`optimization/lengthscale.py:LocalVolume`<br>+1<br>`test_manufacturing.py`<br>+2<br>`docs/vv_katalog.json` | Izgara. |
| C169 | Kafes sistem yerleşimi (doğrusal program) | 1 | `optimization/truss_layout.py:truss_layout`<br>`optimization/truss_layout.py:michell_number`<br>`test_truss_layout.py`<br>`prereg/TMD_T11_truss_layout.md` | Verilen düğüm kümesinde küresel en iyi; topoloji sonuçlarına bağımsız alt sınır. |
| C166 | Olay noktalarında türev kuralı, işlemci yolu saçılımı | 7 | — | Prototipler P09 ve P12. |

Sınıflar: 1 uygulanmış ve doğrulanmış; 2 uygulanmış, doğrulaması eksik; 3 yalnız malzeme noktası ya da bölge hesabı; 4 sonlu eleman analizi var, optimizasyon bağı yok; 5 optimizasyonda var, kapsamı sınırlı; 6 deneysel ya da endüstriyel doğrulama yok; 7 yok. Bütün referanslar `02_CURRENT_CAPABILITY_MATRIX.md` içinde.

## 3. Eksik olan yetenek

1. `HistoryProblem` için tasarım ve parametre türevi.
2. Sözleşme modellerinin yerel VJP'si.
3. Olayların tanınması ve etiketlenmesi.
4. Bütün geçmiş adjointlerinde checkpoint.
5. Optimize edici karşılaştırmasının ortak protokolü.

## 4. Matematiksel temel

Adım $n$: $\sigma_n=S(\varepsilon_n,z_{n-1},p)$, $z_n=Z(\varepsilon_n,z_{n-1},p)$, $\varepsilon_n=Bu_n$, denge $\sum wB^{\mathsf T}\sigma_n=f_n$. Geriye doğru, $\bar z_N=\partial J/\partial z_N$ ile:

$$K_n^{\mathsf T}\lambda_n=-\Big(\frac{\partial J}{\partial u_n}+\sum_qB^{\mathsf T}\Big(\frac{\partial Z}{\partial\varepsilon}\Big)^{\mathsf T}\bar z_n\Big),\qquad \bar\sigma_n=w\,B\lambda_n$$

$$\bar z_{n-1}=\frac{\partial J}{\partial z_{n-1}}+\Big(\frac{\partial Z}{\partial z_{n-1}}\Big)^{\mathsf T}\bar z_n+\Big(\frac{\partial S}{\partial z_{n-1}}\Big)^{\mathsf T}\bar\sigma_n,\qquad \frac{dJ}{dp}\mathrel{+}=\Big(\frac{\partial Z}{\partial p}\Big)^{\mathsf T}\bar z_n+\Big(\frac{\partial S}{\partial p}\Big)^{\mathsf T}\bar\sigma_n$$

Malzemeden istenen tek işlem $(\bar\sigma,\bar z)\mapsto(\bar\varepsilon,\bar z_{n-1},\bar p)$. Yerel denklem $r(y;\varepsilon,z_{n-1},p)=0$ ise bu, tek bir devrik yerel çözümdür:

$$\Big(\frac{\partial r}{\partial y}\Big)^{\mathsf T}\mu=\bar y,\qquad (\bar\varepsilon,\bar z_{n-1},\bar p)=-\Big(\frac{\partial r}{\partial(\varepsilon,z_{n-1},p)}\Big)^{\mathsf T}\mu$$

Yerel Newton iterasyonları içinden türev almak gereksizdir; yalnız yakınsamış nokta kullanılır.

**Olay kuralı.** Yanıtın olaydaki davranışı [T: P09, P17]:

| Olay | Yanıt | Sol türev | Sağ türev | Etiket |
|---|---|---:|---:|---|
| Temas kapanması | kompliyans | −2,5e-7 | −5,0e-7 | kırık |
| Akma başlangıcı | son gerinim | −2,14e-2 | −1,94e-3 | kırık |
| Akma başlangıcı | dissipasyon | −7,8e6 | 0 | kırık |
| Hasar başlangıcı | gerilme | 1,015 | 0 | kırık |
| En küçük özdeğer, kesişme | λ_min | 1 | −1 | kırık |
| Aynısı, KS ya da p-norm | toplam | — | — | düzgün |
| Limit noktası, sabit yük | son yer değiştirme | — | — | **sıçrama** (değerin 0,8 katı) |
| Ani yük düşüşü | kopma işi | adjoint −0,500 | tam +0,500 | **sıçrama terimi eksik** |

## 5. Literatür araştırması

| Kaynak | Başlık | Erişim | Bu pakete katkısı | Bağlantı |
|---|---|---|---|---|
| Yazarı görülmedi, 2026 | Isotropic Failure Without Symmetry: Stochastic Fracture Topology Optimization Converges on and Rivals Bioinspired Architected Materials | arama özeti | Faz alanı kırılması içinden türev alan JAX çatısı (CRAX): özgünlük riskinin ana kaynağı. | [adres](https://arxiv.org/abs/2611.41498) |
| Yazarı görülmedi, 2026 | Memory-aware gradient enhancement for fracture-resistant topology optimization | arama özeti | Yarışan çatlak yollarında gradyanın yetersizliği. | [adres](https://arxiv.org/abs/2612.19607) |
| Yazarı görülmedi, 2026 | JAX-FEM-ANISO: Differentiable GPU-Accelerated Finite Element Framework for Inverse Identification of Finite-Strain Anisotropic Plasticity | arama özeti | Türevlenebilir anizotropik plastisite ve JAX-CPFEM'in varlığı: özgünlük riski. | [adres](https://arxiv.org/abs/2606.17390) |
| Ivarsson ve others 2021 | Plastic work constrained elastoplastic topology optimization | arama özeti | Yola bağlı adjoint ve plastik iş kısıtı; açık el yazması OSTI 1826871. | [10.1002/nme.6706](https://doi.org/10.1002/nme.6706) |
| Yazarı görülmedi, 2025 | Multimaterial topology optimization for finite strain elastoplasticity: Theory, methods, and applications | arama özeti | Sonlu gerinimde adjoint + AD, çevrimsel örnek; WP15-T1'in baz çizgisi. | [adres](https://arxiv.org/abs/2502.02052) |
| Yazarı görülmedi, 2026 | Thermo-Structural Topology Optimization Considering Nonlinear Creep | kısmen, otomatik okuyucuyla | creep_topology için dış karşılaştırma problemi. | [adres](https://arxiv.org/abs/2607.22833) |
| Frederiksen ve diğerleri 2025 | Improved third medium formulation for 3D topology optimization with contact | yalnız künye | Temaslı tasarımda etkin küme yerine üçüncü ortam. | [10.1016/j.cma.2024.117595](https://doi.org/10.1016/j.cma.2024.117595) |
| Yazarı görülmedi, 2026 | Specimen design for material parameter identification using topology optimization | arama özeti | TO ile deney numunesi tasarımı; model seçimini uzantı olarak anıyor. | [adres](https://arxiv.org/abs/2607.16865) |
| Griewank ve Walther 2000 | Algorithm 799: revolve: an implementation of checkpointing for the reverse or adjoint mode of computational differentiation | yalnız künye | WP15-T3. | — |
| White ve Voronin 2019 | (başlık kaydı eksik: kritik noktalar yakınında topoloji optimizasyonunun kötü konumlanması) | arama özeti | Küçük bozucuların farklı topoloji doğurması; P12'nin en yakın öncülü. Yalnız özet okundu. | [adres](https://www.osti.gov/biblio/1557061) |
| Sigmund 2022 | On benchmarking and good scientific practise in topology optimization | arama özeti | Karşılaştırma kuralları (WP15-T5). | — |
| Jia ve diğerleri | Controlling the fracture response of structures via topology optimization: From delaying fracture nucleation to maximizing toughness | arama özeti | Yoğunluk tabanlı, kırılma yanıtını denetleyen TO: WP04-T7'nin baz çizgisi. | [adres](https://par.nsf.gov/servlets/purl/10492195) |
| Noii ve diğerleri 2023 | Level-Set Topology Optimization for Ductile and Brittle Fracture Resistance Using the Phase-Field Method | arama özeti | Seviye kümesi + faz alanı + adjoint; sünek ve gevrek. | [adres](https://arxiv.org/abs/2302.12583) |
| Desai ve diğerleri | Topology optimization of structures undergoing brittle fracture | arama özeti | Francfort–Marigo modeliyle şekil türevi; cezalı tersinmezlik. | [adres](https://katalog.lib.cas.cz/KNAV/EdsRecord/edsair,edsair.doi.dedup.....748c6b6ac6e465a1b8eb51f593e346a6) |
| Yazarı görülmedi, 2024 | Gradient-free neural topology optimization: Towards effective fracture-resistant designs | arama özeti | Önceki adjoint türetimlerinin düzgün hedef varsaydığını, kırılmada bunun geçmediğini yazıyor: P17'nin nitel karşılığı. | [adres](https://arxiv.org/abs/2403.04937) |
| Yazarı görülmedi | (başlık görülmedi: kayma düzeltmeli GTN ile sünek kırılmaya dayanıklı TO, sonlu gerinim, yola bağlı adjoint) | arama özeti | GTN'li tasarım zaten yayımlanmış. | [adres](https://par.nsf.gov/servlets/purl/10325096) |

Erişim: arama özeti — 13; yalnız künye — 2; kısmen, otomatik okuyucuyla — 1. Hiçbir kaynağın tam metni baştan sona okunmadı; denklemler etiketleriyle verilmiştir.

## 6. Alternatif yöntemlerin karşılaştırması

**Türev yöntemleri**

| Yöntem | Ne zaman | Karar |
|---|---|---|
| Doğrudan duyarlılık | parametre sayısı ≤ yanıt sayısı (tanımlama) | T1'in ileri biçimi; aynı yerel çarpımlardan |
| Ayrık adjoint | tasarım (çok değişken) | **seçildi** |
| Sürekli adjoint | ayrıklaştırmayla tutarsız türev | alınmaz |
| Tam ters mod AD (bütün çözüm) | küçük prototip | bellek ve çözücü iterasyonu nedeniyle alınmaz |
| Kapalı fonksiyon türevi | denge ve yerel Newton | temel |
| HVP, ikinci mertebe | Newton tipi optimize edici, belirsizlik | yalnız elastik ve spektral düzeyde var; geçmişte ertelenir |
| Aktif küme türevi | temas | küme sabitken; sınırda etiket |
| Genelleştirilmiş türev (Clarke) | kırıkta | seçilen yan raporlanır |

**Optimize ediciler**

| Yöntem | Durum | Karar |
|---|---|---|
| OC, MMA, GCMMA, SiMPL | var | korunur |
| Artırılmış Lagrange | var | yerel kısıtın temel yolu |
| SQP, iç nokta (IPOPT) | yok | yalnız küçük problemde KKT referansı, isteğe bağlı |
| Güven bölgesi, izdüşümlü Newton | yok | ancak HVP ucuzlarsa |
| Yakınsal, demet (bundle), yarı düzgün Newton | yok | ancak olay kuralı, kırık yanıtlarda MMA'nın takıldığını gösterirse |
| Karma tamsayılı | yok | alınmaz; küçük örnekte küresel referans gerekirse truss_layout'un doğrusal programı var |
| Çok amaçlı, dayanıklı, risk ölçütlü | var | korunur |
| Güvenilirlik tabanlı (RBDO) | Uncertis'te SORA var | köprüyle |
| Dağılıma dayanıklı (DRO) | yok | alınmaz |

Hiçbirinin yakınsaması küresel en iyi olduğunu göstermez. KKT artığı yalnız yerel durağanlığın ölçüsüdür. Küresel iddia yalnız dışbükey problemde (kafes sistem yerleşimi) yapılabilir.

## 7. Önerilen algoritma

1. **T2:** Sözleşmeye isteğe bağlı `vjp`. Önce J2, Perzyna, Norton, Maxwell; sonra ötekiler; olmayan model `no_vjp` döndürür.
2. **T1:** `HistoryAdjoint(problem, response)`: ileri geçişte durum ve yer değiştirme saklanır (ya da checkpoint), geri geçişte yukarıdaki yineleme.
3. Var olan iki yapı sınıfı (viskoelastik, sürünme) yeni adjointle ≤ 1e-8 karşılaştırılır; uyuşunca ince sarmalayıcıya iner, silinmez.
4. **T4:** Her adımda olay sayaçları (akmaya geçen nokta, küme değişimi, hasara giren nokta, özdeğer aralığı); yanıt nesnesine etiket.
5. **T5:** Önce amaç ölçeği: ilk gradyandan alınır; çarpan c'ye dayanınca uyarı verilir ve ölçek küçültülür. Sonra P21'in genişletilmiş hâli.
6. **T6:** Yayımlanan her karşılaştırma üç işlemci yolu ve beş küçük bozucuyla; sonuç aralık olarak.

## 8. Pseudocode

```text
history_adjoint(forward record or checkpoints, J):
    z̄ ← ∂J/∂z_N;  ḡ ← 0
    for n = N..1:
        restore (u_n, z_n, z_{n−1}) or recompute from the checkpoint
        (ε̄₁, z̄₁, p̄₁) ← model.vjp(ε_n, z_{n−1}; σ̄ = 0, z̄)
        rhs ← ∂J/∂u_n + Σ_q Bᵀ ε̄₁;   λ ← −K_n⁻ᵀ rhs                  # same factorisation as forward
        (_, z̄₂, p̄₂) ← model.vjp(ε_n, z_{n−1}; σ̄ = w B λ, z̄ = 0)
        z̄ ← ∂J/∂z_{n−1} + z̄₁ + z̄₂;   ḡ += p̄₁ + p̄₂
        labels += events between n−1 and n
    return ḡ, labels        # "smooth" | "kink: left/right" | "jump: refused"
```

## 9. Modül ve API taslağı

```python
# core/constitutive.py (genişletme, isteğe bağlı yöntem)
class DifferentiableModel(ConstitutiveModel, Protocol):
    def vjp(self, kin, params, committed, *, stress_bar, state_bar) -> VJPResult: ...   # eps, state, params
# optimization/history_adjoint.py (yeni)
class HistoryAdjoint: ...          # torch.autograd.Function olarak da sunulur
# optimization/events.py (yeni)
@dataclass(frozen=True)
class Smoothness: label: Literal["smooth", "kink", "jump"]; events: Mapping[str, int]
class DerivativeRefused(ArithmeticError): ...
```

## 10. Veri tipleri

Adım kaydı: `u` (nstep, ndof), durum sözlüğü. Örnek bellek: 10⁵ nokta × 20 alan × 8 B = 16 MB/adım; 200 adımda 3,2 GB. Checkpoint'le ~2√N kayıt ve bir ek ileri geçiş: 28 kayıt, 0,45 GB [T: hesap].

## 11. Differentiability

Bu paketin konusu bu. Kural seti:

- **Düzgün:** türev döner; Taylor artığı 2. mertebe.
- **Kırık:** seçilen yanın türevi döner, etiketle. Test iki tek yanlı sonlu farkla yapılır; merkezi fark **kullanılmaz**, çünkü iki yanın ortalamasını verir ve yanlış türevi doğru gösterebilir.
- **Sıçrama:** türev döndürülmez; `DerivativeRefused`. Yalnız sıçrama terimi hesaplanabiliyorsa (tek katlı limit noktası, WP09-T2) düzeltilmiş türev döner.

## 12. Sayısal riskler

- Simetrik olmayan teğette $K^{\mathsf T}$ unutulursa hata küçük görünür (Chaboche asimetrisi 3e-3) ve sınamadan kaçar; Drucker–Prager ilişkisiz (8e-2) test modeli olarak zorunlu.
- İleri çözüm gevşek toleransla durursa adjoint, çözülen problemin türevi değildir; türev hatası ileri artıkla doğru orantılı. Tolerans birlikte raporlanır.
- 200+ adımda geri geçişte üstel büyüme (kararsız malzeme); $\lVert\bar z\rVert$ izlenir.

## 13. Parametre ve birim gereksinimleri

Yeni fizik parametresi yok. `events` toleransları birimsiz ve ölçekli: akma fonksiyonu/σ_y, boşluk/h, (λ₂−λ₁)/λ₁.

## 14. Doğrulama problemleri

- Mevcut üç adjointle karşılaştırma (viskoelastik, sürünme, J2).
- Chaboche çevrimi: Taylor artığı eğimi 2; ilişkisiz Drucker–Prager: devrik testi.
- ⟨v, Ju⟩ = ⟨Jᵀv, u⟩.
- P17: ani düşüşte `DerivativeRefused` ya da düzeltilmiş +0,500.
- Dış karşılaştırma: arXiv 2607.22833 konsolu.

| Kimlik | Problem | Karşılaştırılan | Referans | Eşiğin dayanağı | Durum |
|---|---|---|---|---|---|
| B35 | Sürünme altında konsol tasarımı | sürünme uyumu: 4,29 / 91,0 / 1897 mJ | arXiv 2607.22833 (makine özeti; sayılar elle doğrulanacak) | %5; önce ileri çözüm | planlı |
| B36 | Aynı girdi, başka işlemci yolu | değişen katı oranı, amaç saçılımı | P12: 22 örnekte 16'sı 1e-6 içinde | sınıf (tek, birkaç, kararsız) | prototip |

**Optimize edicilerin karşılaştırması** (P21 [T]). Depodaki `docs/olcumler/yontemler.md` bir problemi tek başlangıçla karşılaştırıyordu. Burada üç küçük 2-B problem, beşer başlangıç ve 200 iterasyon var; izdüşüm ve süreklilik yok. Yayılım, en kötü ile en iyi başlangıcın farkının en iyiye oranıdır.

| Problem | Yöntem | Uygun koşu | Amaç, ortanca | Yayılım | 0/1 tasarımda amaç | Durağanlık | İleri + adjoint çözüm | En iyinin %1'ine varış (ileri çözüm) | Süre |
|---|---|:---:|---:|---:|---:|---:|---:|---|---:|
| MBB, uyum | OC | 5/5 | 220,8 | %1,7 | 192,8 | 1,2e-2 | 200 + 0 | hiçbiri | 6,9 s |
| | MMA | 5/5 | 215,6 | %2,0 | 190,4 | 1,6e-3 | 200 + 0 | 5/5: 62–180 | 4,7 s |
| | GCMMA | 5/5 | 218,1 | %1,6 | 188,7 | 5,0e-4 | 419 + 0 | 3/5: 140–377 | 9,0 s |
| | SiMPL | 5/5 | 220,2 | %3,6 | 191,2 | 6,6e-3 | 424 + 0 | 2/5: 229–399 | 11,8 s |
| Isı alıcı, ısıl uyum | OC | 5/5 | 1 991 | %1,3 | 2 194 | 1,2e-2 | 200 + 0 | 4/5: 74–181 | 4,5 s |
| | MMA | 5/5 | 1 980 | %0,6 | 2 144 | 1,1e-3 | 200 + 0 | 5/5: 44–55 | 2,6 s |
| | GCMMA | 5/5 | 1 979 | %1,3 | 2 143 | 3,8e-4 | 624 + 0 | 5/5: 125–418 | 5,7 s |
| | SiMPL | 5/5 | 1 992 | %1,0 | 2 157 | 5,1e-3 | 455 + 0 | 4/5: 114–331 | 6,7 s |

Ters çeviricide (çıkış yer değiştirmesi, OC uygulanamaz) uygun koşuların amacı MMA'da −1,07 … −1,18 (4/5 uygun), GCMMA'da 0,00 … −1,23 (4/5), SiMPL'de −0,75 … −1,22 (5/5).

- **Başlangıç, yöntem kadar etkili.** Aynı yöntemde başlangıç değişince MBB'de katı elemanların %14–56'sı, ısı alıcıda %75–93'ü yer değiştiriyor; amaç yalnız %0,6–3,6 oynuyor. Yöntemlerin ortancaları arasındaki fark da aynı büyüklükte (%0,7–2,4).
- **Tek hacim kısıtlı uyumda düz MMA en ucuzu.** GCMMA ve SiMPL iki–üç kat ileri çözüm istiyor.
- **Ağ:** MBB'de 1 200 elemandan 10 800'e MMA'nın amacı 213,5'ten 217,2'ye çıkıyor (%1,7). Aynı ağda OC %3–4, SiMPL %0,3–1,3 geride. En ince ağda SiMPL'in çizgi araması 1 022 ileri çözüm istedi; MMA 200.
- **Amaç ölçeğinde kusur.** MMA ve GCMMA amacı ilk değerine bölüyor. Ters çeviricinin bir başlangıcında ilk değer 3,6e-4; ölçek 2 771'e çıkıyor, çarpan c = 1000 sınırına dayanıyor ve hacim kısıtı %46–58 aşılıyor. Kütüphane bunu `feasible=False` ile bildiriyor. Ölçek ilk gradyandan alınınca aynı başlangıç uygun ve −1,222 ile bitiyor; ama başka bir başlangıç sıfır çıkışlı tasarıma düşüyor. Yani ölçek kusuru ile kötü yerel çözüm iki ayrı sorundur.

Üç problem ve 200 iterasyon genelleme için yetmez; WP15-T5 en az sekiz problemle ve ön kayıtla tekrarlar. Durağanlık küçükse tasarım bir durağan noktadır, küresel en iyi değildir.

**İşlemci yolu saçılımı.** P12 [T]: 22 örnekten ikisinde %1'den fazla katı eleman değişti (gerilme AL %19, ısı alıcı %1,7). Uzun koşularda gerilme örneklerinde %45–71; bu koşular yakınsamamıştı. Üçü de "ok" ile biten mbb_simpl2d'de %10,2. **Dış pakette aynı şey görülmedi:** topoptlab'ın dört örneğinde en çok %0,05 (P16). Fark orada da iterasyonla büyüyor, ama son tasarım aynı kalıyor. Dört küçük örnek genelleme için yetmez; toporlogy'deki 2/22 oranı da 0/4 ile çelişmez.

## 15. Beklenen yakınsama davranışı

Taylor artığı adım yarılandığında 4 kat azalır. Tek yanlı farklar kırıkta birinci mertebeyle kendi yanlarına yakınsar. Sıçramada merkezi fark 1/h ile büyür: bu, sıçramanın en kolay tanınma yoludur.

## 16. Performans beklentisi ve ölçümü

Bir adjoint ≈ adım başına bir devrik çözüm (çarpanlama saklanırsa) + iki yerel VJP. İleri geçiş adım başına 4–8 Newton istediğinden geri geçiş süresinin ileri geçişin %15–40'ı olması beklenir; ölçülür. Checkpoint bir ileri geçiş ekler.

## 17. Bağımlılıklar

Başka paketlerden beklenen: WP01-T2 (Uygunluk takımı), WP09-T1 (HistoryProblem'de teğet öngörücü, çizgi arama ve adım denetimi), WP11-T1 (Eleman çarpımlarının iki adımda kurulması (yedi yer)). Bu paketin açtığı işler: WP04-T7, WP05-T4, WP08-T5, WP08-T6, WP09-T2, WP10-T4, WP14-T4, WP14-T5, WP18-T4.

## 18. Aşamalı uygulama planı

| İş | İçerik | Boyut (benzer iş: kod/test/test sayısı) | Önce | Grup | Puan | Kilometre taşı |
|---|---|---|---|:---:|---:|:---:|
| WP15-T6 | Tekrarlanabilirlik protokolü: işlemci yolları ve küçük bozucularla saçılım | S (test_portability / _anchors.py) | — | P0 | 3.94 | M1 |
| WP15-T4 | Olay kuralı: düzgün, kırık ve sıçramalı yanıtların etiketi | S (diagnostics.py (131 satır)) | — | P0 | 3.83 | M1 |
| WP15-T2 | Türev sözleşmesi: modelin vektör–Jacobian çarpımı | M (spectral_vjp + implicit.py (157 satır)) | WP01-T2 | P0 | 4.17 | M2 |
| WP15-T5 | Optimize edicilerin ortak ölçütlerle karşılaştırılması | M (benchmark.py (129 satır)) | WP15-T6 | P1 | 3.69 | M2 |
| WP15-T1 | Genel geçmiş adjointi: HistoryProblem'in tasarım ve parametre türevi | L (Sürünme TO (263/344/14) genellemesi) | WP15-T2, WP09-T1, WP11-T1 | P1 | 4.02 | M2 |
| WP15-T3 | Checkpoint (revolve) bütün geçmiş adjointlerinde | S (D3 checkpoint dilimi) | WP15-T1 | P2 | 3.52 | M2 |

Boyut, depoda bitmiş benzer bir dilimin satır sayısıyla verilir; takvim süresi verilmez.

## 19. Kabul ölçütleri

- **WP15-T1** — creep_topology ve viscoelastic_topology türevleri ≤ 1e-8; Chaboche çevriminde Taylor artığı 2. mertebe; bellek checkpoint ile adım sayısına doğrusaldan yavaş büyür.
- **WP15-T2** — 28 modelin VJP'si merkezi farkla ≤ 1e-6 ya da açıkça yok; ileri ve ters çarpım aynı (⟨v, Ju⟩ = ⟨Jᵀv, u⟩ ≤ 1e-12).
- **WP15-T3** — türev bit düzeyinde aynı; bellek ölçülür.
- **WP15-T4** — bilinen beş olayda doğru etiket; sıçramada türev döndürülmez, hata verilir.
- **WP15-T5** — 11 ölçüt, en az 8 problem, en az 5 başlangıç; amaç ölçeği başlangıç değerine bağlı olmaz; çarpan c sınırına dayanırsa uyarı ve yeniden ölçekleme (P21'in üçüncü başlangıcı uygun biter); başarım profili; yerel çözüm küresel diye sunulmaz.
- **WP15-T6** — yayımlanan her tasarım karşılaştırması saçılımla verilir; sınıf: tek tasarım, birkaç tasarım, kararsız.

## 20. Mimariye uyum

Torch yalnız dış yüzde kalır; malzeme VJP'leri NumPy'dir, bugünkü `core` kuralı bozulmaz. `ImplicitState` (var) denge ve yerel sistemlerin ortak aracı olur. Etiketler `summary.json`'a yazılır.

## 21. Açık bilimsel sorular

- Sıçrama terimi eklenmiş adjoint, çok sayıda düşüşü olan yapıda hâlâ ucuz mu? Düşüş başına bir kritik nokta çözümü gerekir.
- Hangi problem sınıfı işlemci yoluna duyarlı: yakınsamamış koşular mı, izdüşüm sürekliliği mi, yerel kısıt sayısı mı? P12 ve P16 yalnız soruyu kuruyor.
- Kırık yanıtlı kısıtlar MMA'da gerçekten takılmaya yol açıyor mu, yoksa ortalama tasarımda önemsiz mi?

## 22. Kapsam dışı

Genel amaçlı AD çatısı yazmak; JAX'a geçiş; sinir ağı ile parametrelenmiş tasarım; karma tamsayılı ve iki düzeyli optimizasyon; geçmişli problemde ikinci türev; küresel en iyilik iddiası.
