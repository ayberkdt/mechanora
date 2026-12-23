# WP11 — İleri sonlu eleman teknolojisi

**Kanıt etiketleri.** [K] kaynak okundu, hangi bölümü olduğu yazılı · [R] depoda uygulanmış ve test edilmiş · [T] bu paketin prototipinde ölçüldü ya da burada türetildi · [G] genel bilgi; uygulamadan önce kaynağından doğrulanacak · [A] yalnız özet ya da arama sonucu görüldü. P01–P21 prototipleri `prototypes/`, iş kimlikleri `schemas/research_tasks.json` içindedir.

**Karar.** Programın en ucuz ve en etkili değişikliği burada: yedi yerde kullanılan dört operandlı `einsum`, iki adımlı matris çarpımına çevrilince eleman rijitliği 41–111 kat hızlanıyor, sonuç 1,3e-15 içinde aynı (P11). WP17-T5'teki eleme sırasıyla birlikte tam doğrusal olmayan koşu 402,6 s'den 19,7 s'ye iniyor (P20). İkinci büyük iş, tasarım yanıtlarının (gerilme, burkulma, modal) genel ağda çalışması. IGA, XFEM, CutFEM, DG, ağsız yöntemler ve p-FEM alınmıyor.

## 1. Problemin tanımı

Depoda iki ayrı dünya var. Düzenli ızgarada zengin tasarım yanıtları, genel ağda zengin fizik. Bir braketi gerçek geometrisinde, plastisiteyle ve gerilme kısıtıyla tasarlamak bugün ikisinin de dışında. Ayrıca plastik akış sıkışmazdır; tam integrasyonlu H8 kilitlenir ve limit yükü fazla gösterir.

## 2. Depodaki karşılığı

| Kimlik | Yetenek | Sınıf | Kod, test, belge | Not |
|---|---|:---:|---|---|
| C120 | Izgara elemanları Q4, H8 ve uyumsuz modlar | 1 | `fem/elements.py:ke_h8`<br>`fem/elements.py:ke_q4im_from_D`<br>+1<br>`test_fem_mms.py`<br>+3<br>`docs/vv_katalog.json` | — |
| C121 | Genel ağ elemanları Q4, Q9, H8, T3, T6, T4, T10 | 1 | `fem/mesh/problem.py:ElasticProblem`<br>`fem/mesh/reference.py:ReferenceElement`<br>+1<br>`test_mesh_elements.py`<br>+3<br>`foundations/MESH_TOPOLOGY.md`<br>+1 | Analiz için; tasarım bağı C122. |
| C122 | Genel ağda topoloji optimizasyonu | 5 | `optimization/mesh_study.py:MeshElasticity`<br>`optimization/mesh_topology.py:optimize_mesh`<br>`test_mesh_topology.py`<br>+1<br>`foundations/MESH_TOPOLOGY.md` | Yalnız uyum ve hacim. |
| C123 | Karma u–p: Taylor–Hood, Q1–P0 (B-bar eşdeğeri), sıkışmaz elastisite | 4 | `fem/mesh/mixed.py:MixedElasticity`<br>`fem/mesh/mixed.py:MixedKG`<br>`test_mixed_kg.py`<br>+1<br>`foundations/MIXED_FEM.md` | Doğrusal; geçmişe bağlı malzemede yok. |
| C124 | Uyarlanabilir ağ ve hata göstergeleri | 4 | `fem/mesh/adaptivity.py:solve_adaptive_poisson`<br>`fem/mesh/adaptivity.py:zz_indicators`<br>`test_adaptivity.py`<br>`foundations/ADAPTIVITY.md` | 2-B Poisson, T3; elastisite ve hedef odaklı kestirim yok. |
| C125 | Son geometrinin T10 ile bağımsız çözümü | 4 | `post/verify.py:reverify`<br>`post/verify.py:mesh_convergence`<br>`test_post_verify.py`<br>+1<br>`docs/olcumler/dogrulama_turu.md` | gmsh isteğe bağlı. |
| C126 | F-bar, EAS, hedef odaklı kestirim, IGA, XFEM | 7 | — | İlk ikisi gerekli, son ikisi değil (WP11). |
| C127 | Doğrusal bağlar: periyodik, eşleşmeyen düğüm, makro sıçrama | 1 | `fem/mesh/constraints.py:LinearConstraints`<br>`fem/mesh/constraints.py:periodic`<br>`test_fem_assembly_constraints.py`<br>`foundations/ASSEMBLY_CONSTRAINTS.md` | Mortar bağının oturacağı altyapı. |

Sınıflar: 1 uygulanmış ve doğrulanmış; 2 uygulanmış, doğrulaması eksik; 3 yalnız malzeme noktası ya da bölge hesabı; 4 sonlu eleman analizi var, optimizasyon bağı yok; 5 optimizasyonda var, kapsamı sınırlı; 6 deneysel ya da endüstriyel doğrulama yok; 7 yok. Bütün referanslar `02_CURRENT_CAPABILITY_MATRIX.md` içinde.

**Izgara bağımlılığının on iki alandaki durumu:**

| Alan | Bugün | Engel | Bu programda |
|---|---|---|---|
| Gerilme kısıtı | ızgara | gerilme matrisi eleman başına tek | T2, ilk yanıt |
| Burkulma | ızgara | K_σ üreticisi ızgara elemanına bağlı | T2, ikinci |
| Modal, harmonik | ızgara | kütle hazır (`ElasticProblem.mass`), özdeğer sürücüsü ızgarada | T2, üçüncü |
| Malzeme yönü | ızgara (`TensorElasticity`) | skaler E sözleşmesi | T2 sonrası; D(ρ, θ) eleman başına |
| Çok faz | ızgara | aynı | aynı |
| Doğrusal olmayan yasa | genel ağ, türevsiz | adjoint yok | WP15-T1 |
| Temas | genel ağ, eşleşen | mortar yok | WP10-T1 |
| Katmanlı kabuk | yok | eleman yok | WP03-T1 |
| Uyarlanabilir ağ | 2-B Poisson | elastisite ve taşıma yok | T4 |
| Dayanıklı (robust) | ızgara; süzgeç genel ağda var | yalnız bağ | T2 ile |
| Şekil optimizasyonu | yok | düğüm türevi yok | açılmaz: önce son geometrinin yeniden ağlanması yeterli |
| Üretim kısıtı | ızgara | tarama yönü ızgaraya bağlı | en küçük kalınlık süzgeçle; çıkıntı açısı P2 |
| Son işlem | ikisi | — | değişmez |

`docs/mimari_plan.md` Bölüm 5 "yapısız ağda optimizasyon" için "şimdilik yapılmayacak" diyor. `optimize_mesh` ve `MeshElasticity` bu kararı fiilen aştı. T2 başlamadan bu madde açıkça güncellenmeli.

## 3. Eksik olan yetenek

1. Hızlı eleman çarpımı (T1).
2. Ağdan bağımsız fizik operatörü (T2).
3. Geçmişe bağlı malzemede kilitlenmesiz eleman (T3). Doğrusal elastikte Q1–P0 (B-bar eşdeğeri) ve Taylor–Hood zaten var [R].
4. Elastisitede ve tasarım türevinde hata kestirimi (T4).

## 4. Matematiksel temel

**İki adımlı çarpım.** $K_e=\sum_q w_q\,B_q^{\mathsf T}C_qB_q$: önce $(CB)_q$, sonra $B^{\mathsf T}(CB)$. Dört operandlı doğrudan toplama $O(n_q\,n_e^2\,m^2)$, iki adım $O(n_q\,(m^2n_e+m\,n_e^2))$ işlem ister (m = 6, n_e = 24 ya da 30).

**F-bar** (de Souza Neto [G]): $\bar F=(J_0/J)^{1/3}F$, $J_0$ eleman merkezindeki. Küçük gerinimde B-bar'a iner. Teğet simetrik değildir; doğrusal çözücü LU'ya geçer ya da simetrik kısmı önkoşul olur. T10'da karma u–p (T10/P1), mevcut `MixedElasticity`'nin geçmişe bağlı genişletmesi.

**Hedef odaklı kestirim.** $J(u)-J(u_h)\approx\sum_K\rho_K(u_h)\,(z-I_hz)$, $z$ ikil (dual) çözüm. Uyumda ikil çözüm $u$'nun kendisidir; ek maliyet yoktur.

**Tasarım türevinin hatası** [T: türetildi]. Optimize edicinin bir sonraki adımı $v=\Delta\rho$ olsun. Adımın öngörülen kazancı $G(u)=\sum_ev_e\,\partial J/\partial\rho_e$, $u$'nun ikinci dereceden fonksiyonudur ve kendi ikil problemi vardır:

$$Kw=\frac{\partial G}{\partial u}=-2\sum_ev_e\,E'(\rho_e)\,K_e^0u_e\quad(\text{uyum için})$$

Tek ek çözümle "bu adımın öngörülen kazancı, ayrıklaştırma hatasından büyük mü?" sorusu yanıtlanır. Değilse ağ inceltilir; büyükse inceltmek boşa gider.

## 5. Literatür araştırması

| Kaynak | Başlık | Erişim | Bu pakete katkısı | Bağlantı |
|---|---|---|---|---|
| Bathe ve Dvorkin 1985 | A four-node plate bending element based on Mindlin/Reissner plate theory and a mixed interpolation | depo kaydı (burada açılmadı) | MITC4 kesme bağı; FlatShell'de var, P05 katmanlı hâlini sınadı. | [10.1002/nme.1620210213](https://doi.org/10.1002/nme.1620210213) |
| Yazarı görülmedi, 2024 | Adaptive topology optimization for enhancing resistance to brittle fracture using the phase field model | arama özeti | Uyarlanabilir ağ + faz alanı + TO. | [adres](https://www.sciencedirect.com/science/article/abs/pii/S0045782524004936) |
| Simo ve Rifai 1990 | A class of mixed assumed strain methods and the method of incompatible modes | yalnız künye | Geliştirilmiş varsayılan gerinim. | — |
| Zienkiewicz ve Zhu 1992 | The superconvergent patch recovery and a posteriori error estimates. Part 1: The recovery technique | yalnız künye | Mevcut zz_indicators'ın elastisiteye taşınması. | — |
| Becker ve Rannacher 2001 | An optimal control approach to a posteriori error estimation in finite element methods | yalnız künye | Hedef odaklı kestirim (WP11-T4). | — |
| Bruggi ve Verani 2011 | A fully adaptive topology optimization algorithm with goal-oriented error control | arama özeti | Hedef odaklı uyarlanabilir TO'nun 2011'de yayımlandığını gösterir (başka bir yazının kaynakçasında görüldü). | — |
| Salazar de Troya ve Tortorelli 2018 | Adaptive mesh refinement in stress-constrained topology optimization | arama özeti | Gerilme kısıtında uyarlanabilir ağ; açık el yazması OSTI 1481053. | [10.1007/s00158-018-2084-2](https://doi.org/10.1007/s00158-018-2084-2) |
| MacNeal ve Harder 1985 | A proposed standard set of problems to test finite element accuracy | depo kaydı (burada açılmadı) | Kabuk ve plaka problem dizisi. | [10.1016/0168-874X(85)90003-4](https://doi.org/10.1016/0168-874X(85)90003-4) |
| de Souza Neto ve diğerleri 1996 | Design of simple low order finite elements for large strain analysis of nearly incompressible solids | yalnız künye | F-bar elemanının kaynağı (WP11-T3); denklem okunmadan uygulanmaz. | — |
| Munch ve diğerleri 2022 | Efficient Application of Hanging-Node Constraints for Matrix-Free High-Order FEM Computations on CPU and GPU | yalnız künye | Asılı düğümle matrissiz çözüm. | [10.1007/978-3-031-07312-0_7](https://doi.org/10.1007/978-3-031-07312-0_7) |

Erişim: yalnız künye — 5; arama özeti — 3; depo kaydı (burada açılmadı) — 2. Hiçbir kaynağın tam metni baştan sona okunmadı; denklemler etiketleriyle verilmiştir.

## 6. Alternatif yöntemlerin karşılaştırması

| Yöntem | Toporlogy'ye faydası | Karar |
|---|---|---|
| F-bar / B-bar | plastisitede kilitlenmeyi kaldırır, H8'de 40 satır | **P0** (T3) |
| Karma u–p, geçmişli | T10'da aynı iş; basınç alanı verir | T3'ün ikinci adımı |
| EAS, uyumsuz mod | Q4IM/H8IM ızgarada var; büyük basmada kararsızlaşabilir | plastisitede F-bar tercih |
| ANS (MITC) | kabukta var | WP03 |
| Seçmeli/indirgenmiş integrasyon + kum saati denetimi | açık çözücüde değerli | açık çözücü yok → alınmaz |
| Karma gerilme–yer değiştirme | garantili sınır (dengeli gerilme) | yalnız T4 yetmezse |
| p-FEM, hp | düzgün çözümde üstün; tasarım alanı süreksiz | alınmaz; Q9/T10 yeterli |
| IGA, NURBS | şekil tasarımı ve kabuk; CAD zinciri ister | alınmaz |
| CutFEM, sonlu hücre, gömülü sınır | seviye kümesi tasarımı | alınmaz; tasarım yoğunluk tabanlı |
| Hibrit gerilme elemanı | uyumsuz modla aynı işi görür [G] | alınmaz |
| Hiyerarşik şekil fonksiyonu | p-FEM'in ön koşulu | alınmaz |
| XFEM, DG, ağsız | — | alınmaz |

**Hata kestiriciler**

| Kestirici | Ölçtüğü | Ek maliyet | Karar |
|---|---|---|---|
| Artık temelli | enerji normu | eleman döngüsü | 2-B Poisson'da var [R]; elastisiteye T4 |
| Geri kazanım (Zienkiewicz–Zhu) | yumuşatılmış gradyanla fark | aynı | var [R]; gösterge, sınır değil |
| İkil ağırlıklı artık (DWR) | seçilen yanıt | bir ikil çözüm; uyumda sıfır | **seçildi** (T4) |
| Tasarım türevinin hatası | adımın kazancı | bir çözüm | T4'ün son adımı; Bölüm 4 |
| Dengelenmiş akı ya da gerilme | garantili üst sınır | yerel karma problemler | alınmaz |
| Hiyerarşik | bir üst mertebeyle fark | ikinci çözüm | yalnız denetimde |

Ağ kabalaştırma tasarımda boş kalan bölgeler için gerekir; durum taşınmayan doğrusal problemde T4'ün ikinci adımıdır. Çatlak ucu ve gerilme yığılması ayrı bir yöntem istemez: hedef J ya da bölgesel tepe gerilme seçilince DWR oraya inceltir.

## 7. Önerilen algoritma

1. **T1:** `fem/mesh/kernels.py` içine tek `btcb(B, C, w)`; yedi çağrı yeri ona bağlanır. Baseline farkı kayda geçer.
2. **T3:** `HistoryProblem(volumetric="none" | "fbar")`; varsayılan "none".
3. **T2:** `PhysicsOperator` protokolü: alan, eleman rijitliği, gerilme matrisi, geometrik rijitlik, kütle, süzgeç ağırlığı. Izgara sınıfları bunu mevcut hızlı yollarıyla sağlar; kod taşınmaz.
4. **T4:** Elastisitede artık göstergesi + ikil ağırlık; Dörfler işaretleme (var); son olarak G(u).

## 8. Pseudocode

```text
btcb(B[e,q,m,a], C[e,q,m,m] or C[m,m], w[e,q]):
    CB ← C @ B                              # batched matmul
    CB ← CB · w[..., None, None]
    return Σ_q Bᵀ @ CB                      # reshape (q·m, a): one matmul per element

adaptive_design_step(ρ, mesh):
    u ← solve;  g ← dJ/dρ;  v ← optimiser step
    G ← gᵀ v;  w ← solve K w = ∂G/∂u;  η_G ← Σ_K ρ_K(u)(w − I w) + …
    if |η_G| > θ |G|: refine the marked cells, transfer ρ (volume preserving), repeat
    else accept the step
```

## 9. Modül ve API taslağı

```python
# fem/mesh/kernels.py      def btcb(B, C, w) -> np.ndarray: ...
# fem/operator.py (yeni)
class PhysicsOperator(Protocol):
    n_cells: int
    def solve(self, E: torch.Tensor, F) -> torch.Tensor: ...
    def stress_matrix(self) -> CellwiseMatrix: ...
    def geometric_stiffness(self, u, E) -> sp.csr_matrix: ...
    def mass(self, rho) -> sp.csr_matrix: ...
# optimization/stress.py, buckling.py, dynamics.py: girişleri PhysicsOperator olur
# fem/mesh/adaptivity.py (genişletme)
def elastic_residual_indicators(problem, u) / goal_indicators(problem, u, z) -> np.ndarray: ...
```

## 10. Veri tipleri

`CellwiseMatrix`: tek matris (ızgara) ya da eleman başına (ne, m, a) dizi; tüketici ayrımı bilmez. Ağ değişince yoğunluk hacim ağırlıklı taşınır (`inherit_cell` var), geçmiş değişkenleri taşınmaz: geçmişli problemde ağ, yükleme sırasında değiştirilmez.

## 11. Differentiability

T1 ve T3 türevi değiştirmez (F-bar'ın adjointi simetrik olmayan teğetin devriğini ister). T2'de her yanıt Taylor artığıyla yeniden sınanır. T4: ağ inceltme türevde süreksizliktir; optimize edicinin eğrilik geçmişi (MMA asimptotları) sıfırlanır ve bu, iterasyon kaydına yazılır.

## 12. Sayısal riskler

- **T2'nin asıl riski performans:** düzenli ızgara tek K_e⁰ ile çalışır. Protokol bunu bozarsa her örnek yavaşlar; kabul ölçütü ızgara süresinde ±%2.
- F-bar'da büyük basmada kum saati benzeri mod; Cook ve basma testleri birlikte koşar.
- Dört operandlı çarpımı değiştirmek yuvarlamayı değiştirir: 1e-15 düzeyi fark, iterasyonlu tasarımda büyüyebilir (WP15-T6). Kayıtlı tasarımlar yeniden üretilmez, fark gerekçesiyle yazılır.
- İkil ağırlıkta $z$ aynı uzaydan alınırsa kestirim sıfır çıkar; yama ile yükseltilmiş $z$ kullanılır.

## 13. Parametre ve birim gereksinimleri

Yeni fizik parametresi yok. Uyarlama: işaretleme oranı θ_D (—), kabul oranı θ (—, başlangıç 0,2; kayıtlı bir taramayla seçilir). En büyük eleman sayısı kullanıcıdan.

## 14. Doğrulama problemleri

P15 [T], mevcut elemanlarla: Cook orta kenar sehimi 23,96 (Q9, 32×32); Kirsch 3,0022, mertebe 1,97, tam 3; Scordelis–Lo 0,3010; sıkıştırılmış silindir 1,858e-5. T3 için: kalın halkanın tam plastik basıncı $2\sigma_y\ln(b/a)/\sqrt3$ ve Prandtl zımbası $(2+\pi)k$.

| Kimlik | Problem | Karşılaştırılan | Referans | Eşiğin dayanağı | Durum |
|---|---|---|---|---|---|
| B01 | Cook membranı | yüklenen kenarın orta noktasının sehimi | P15: Q9 dizisinin limiti 23,97; sık anılan 23,96 (genel bilgi; kaynağı açılmadan kabul ölçütü olmaz) | son iki ağın farkı | prototip |
| B02 | Scordelis–Lo çatısı | serbest kenar ortasının düşey sehimi | P15: 0,3010 (32×32), limit 0,3016; sık anılan 0,3024 (genel bilgi; kaynağı açılmadan kabul ölçütü olmaz) | %1 | prototip |
| B03 | Diyaframlı sıkıştırılmış silindir | yük altındaki sehim | P15: 1,858e-5 (64×64); sık anılan 1,8248e-5 (genel bilgi; kaynağı açılmadan kabul ölçütü olmaz) | ağ belirtilerek %2 | prototip |
| B05 | Neredeyse sıkışmaz blok | L2 hatası, basınç | depodaki kilitlenme çalışması | ölçülen L2 hatası | depoda |
| B06 | Kalın cidarlı basınçlı silindir | radyal yer değiştirme, limit basınç | Lamé çözümü; von Mises limit basıncı 2σ_y ln(b/a)/√3 | %1 | planlı |
| B07 | Kirsch deliği | delik kenarında çevresel gerilme | 3 (tam) | h² · sabit | prototip |
| B08 | Timoshenko konsolu | uç sehimi, enerji hatası | Timoshenko ve Goodier | mertebe aralığı | depoda |

## 15. Beklenen yakınsama davranışı

H8 F-bar: yer değiştirmede h². Limit yük üstten yaklaşır (yer değiştirme tabanlı çözüm). Hedef kestiriminde etkinlik indeksi 0,8–1,2 düzgün problemde; köşe tekilliğinde inceltme oranı h^{2α} yerine serbestlik sayısının −1'inci kuvvetine döner.

## 16. Performans beklentisi ve ölçümü

P11 [T], bir iş parçacığı:

| Büyüklük | Bugün | Kaynak |
|---|---|---|
| Çarpım, H8 / T10 / Q9 | 82 / 111 / 41 kat hızlanır | tek başına ölçüldü |
| J2, 8 019 serbestlik, 13 iterasyon | 36,6 s; yaklaşık %76 çarpım, %13 doğrusal çözüm, %0,5 malzeme, kalanı toplama ve ötekiler | tam koşu + profil |
| J2, 38 475 serbestlik, 14 iterasyon | 402,6 s; %62 doğrusal çözüm, %0,25 malzeme, %38 kalan her şey | tam koşu |

Çarpım süresi sıfırlansa bile (Amdahl) ilk problem en çok 4,2 kat hızlanır; ikincide üst sınır 1,6 kattır. Bu yüzden T1 tek başına yetmez; doğrusal çözümle birlikte yapılır. İkisi birlikte P20'de ölçüldü: 8 019 serbestlikte 31,4 s → 1,83 s, 38 475'te 402,6 s → 19,7 s, 107 163'te 104 s.

## 17. Bağımlılıklar

Başka paketlerden beklenen: WP09-T1 (HistoryProblem'de teğet öngörücü, çizgi arama ve adım denetimi). Bu paketin açtığı işler: WP04-T1, WP04-T4, WP04-T5, WP06-T1, WP10-T1, WP15-T1, WP17-T1, WP17-T2, WP18-T2.

## 18. Aşamalı uygulama planı

| İş | İçerik | Boyut (benzer iş: kod/test/test sayısı) | Önce | Grup | Puan | Kilometre taşı |
|---|---|---|---|:---:|---:|:---:|
| WP11-T1 | Eleman çarpımlarının iki adımda kurulması (yedi yer) | S (< 60 satır değişiklik) | — | P0 | 4.12 | M0 |
| WP11-T3 | Sıkışmaz plastik akış için F-bar ya da karma u–p (HistoryProblem) | M (mixed.py (262 satır)) | WP09-T1 | P0 | 3.90 | M2 |
| WP11-T2 | Genel ağda fizik operatörü: gerilme, burkulma, modal ve yük durumu desteği | L (mesh_study (154) + stress (304) + buckling (375)) | WP11-T1 | P1 | 3.96 | M2 |
| WP11-T4 | Hedef odaklı hata kestirimi: yanıtın ve tasarım türevinin hatası | M (adaptivity.py (510 satır)) | WP11-T2 | P1 | 3.50 | M2 |

Boyut, depoda bitmiş benzer bir dilimin satır sayısıyla verilir; takvim süresi verilmez.

## 19. Kabul ölçütleri

- **WP11-T1** — eski sonuçlarla ≤ 1e-13 göreli; H8'de çarpım en az 20 kat hızlı; WP17-T5 ile birlikte 3,8e4 serbestlikte doğrusal olmayan koşu en az 10 kat (P20: 20 kat); bit düzeyi baseline farkı gerekçesiyle yazılır.
- **WP11-T2** — düzenli ağda ızgara yolu ile ≤ 1e-10; ızgara yolunun süresi ±%2 içinde kalır; her yanıt Taylor testinden geçer.
- **WP11-T3** — Cook membranı ve kalın halka limit yükü ≤ %1; Prandtl zımba yükü ağ incelince üstten yakınsar; basınç salınımı ölçülür.
- **WP11-T4** — etkinlik indeksi 0,8–1,2 (düzgün problem); türev hatası ağ dizisiyle doğrulanır.

## 20. Mimariye uyum

`PhysicsOperator` bir protokoldür, taban sınıf değildir; mevcut sınıflar miras değiştirmez. `configuration/registry.py` yeni fizik adı almaz; `mesh:` anahtarı olan YAML'da aynı yanıt adları çalışır. `optimize_mesh` geriye uyumlu kalır.

## 21. Açık bilimsel sorular

- "Adımın öngörülen kazancı"nı hedef alan uyarlama, uyumu hedef alandan daha az çözümle aynı tasarıma varıyor mu? Uyum hedefli uyarlama 2011'de yayımlandı (Bruggi ve Verani [A]); bu biçim için arama yapılmadı.
- Yuvarlama düzeyindeki farkın son tasarımı değiştirdiği problemlerde ağ hatası zaten daha mı büyük?

## 22. Kapsam dışı

IGA, NURBS geometri, XFEM/GFEM, CutFEM, sonlu hücre, DG, ağsız yöntemler, p- ve hp-uyarlama, anizotropik ağ inceltme, garantili hata sınırı (dengeli akı), şekil optimizasyonu, geçmişli problemde yeniden ağ örme.
