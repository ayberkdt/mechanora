# WP17 — Hesaplama başarımı ve HPC

**Kanıt etiketleri.** [K] kaynak okundu, hangi bölümü olduğu yazılı · [R] depoda uygulanmış ve test edilmiş · [T] bu paketin prototipinde ölçüldü ya da burada türetildi · [G] genel bilgi; uygulamadan önce kaynağından doğrulanacak · [A] yalnız özet ya da arama sonucu görüldü. P01–P21 prototipleri `prototypes/`, iş kimlikleri `schemas/research_tasks.json` içindedir.

**Karar.** Darboğaz GPU ya da MPI eksikliği değil, iki küçük kod tercihiydi. Eleman çarpımı iki adıma bölünüp doğrusal çözümde deponun kendi süper düğümlü Cholesky'si uygun bir eleme sırasıyla kullanılınca, 38 475 serbestlikli J2 problemi 402,6 s yerine 19,7 s sürüyor. Çözümün aynı kaldığı 8 019 serbestlikte doğrudan karşılaştırıldı: fark 1,2e-15 (P20). Aynı prototip 107 163 serbestliği tek iş parçacığında 104 s'de çözüyor. MPI ve GPU'da malzeme güncellemesi bu yüzden gerekçesiz.

## 1. Problemin tanımı

Araştırma modeli yalnız 10³ serbestlikte çalışıyorsa, ağ yakınsaması gösterilemez ve gerçek parça çözülemez. Hedef, tek bir iş istasyonunda 10⁵–10⁶ serbestliktir. Neyin yavaş olduğu tahminle değil ölçümle belirlenir.

## 2. Depodaki karşılığı

| Kimlik | Yetenek | Sınıf | Kod, test, belge | Not |
|---|---|:---:|---|---|
| C180 | Doğrudan çözücüler: süper düğümlü Cholesky, iç içe bölme, PARDISO | 1 | `solvers/supernodal.py:SupernodalCholesky`<br>`solvers/ordering.py:nested_dissection_dofs`<br>+1<br>`test_ordering.py`<br>+1<br>`docs/olcumler/cozucu_siralama.md` | — |
| C181 | Geometrik çok ızgara (CPU ve CUDA) | 2 | `solvers/gmg.py:GMGSolver`<br>`fem/elastic_gmg.py:ElasticityGMG`<br>`test_gmg.py`<br>`docs/olcumler/A2.md` | CPU yolu doğrulanmış; CUDA CI'da koşmuyor (NOT VERIFIED). Yalnız 3-B ızgara. |
| C182 | Genel ağda önkoşullu çözüm, eyer noktası önkoşulları | 4 | `fem/mesh/linear.py:jacobi_pcg`<br>`solvers/saddle.py:BlockPreconditioner`<br>`test_mesh_assembly.py`<br>+1<br>`foundations/SADDLE_POINT.md`<br>+1 | Çok ızgara yok; doğrudan çözücü belleği sınır. |
| C183 | MPI, GPU'da malzeme güncellemesi, paralel RVE | 7 | — | — |

Sınıflar: 1 uygulanmış ve doğrulanmış; 2 uygulanmış, doğrulaması eksik; 3 yalnız malzeme noktası ya da bölge hesabı; 4 sonlu eleman analizi var, optimizasyon bağı yok; 5 optimizasyonda var, kapsamı sınırlı; 6 deneysel ya da endüstriyel doğrulama yok; 7 yok. Bütün referanslar `02_CURRENT_CAPABILITY_MATRIX.md` içinde.

## 3. Eksik olan yetenek

1. Genel ağda eleme sırası: ızgara iç içe bölme kullanıyor, genel ağ SuperLU'nun COLAMD sırasını.
2. Genel ağda çok ızgara önkoşulu.
3. Darboğazların ayrı ayrı izlenmesi ve gerileme uyarısı.
4. Bağımsız mikro çözümlerin paralel yürütülmesi.

**Zaten var olanlar** [R]: bütün noktaları tek dizi çağrısında işleyen toplu malzeme güncellemesi ve eleman çekirdekleri; ızgarada matrissiz çok ızgara (Chebyshev yumuşatıcı); önkoşullu eşlenik gradyan (Krylov); çarpanlamayı adjointte yeniden kullanan türevlenebilir örtük çözüm; doğrusal indirgenmiş model (POD). Blok seyrek biçim ve önbelleğe göre ayarlanmış toplama önerilmiyor: toplama 0,04 s, yani kazanacak bir şey yok.

**Ölçülen on darboğaz** [T: P07, P11, P19; bir iş parçacığı, bu kap]:

| Darboğaz | Ölçüm | Payı bugün |
|---|---|---|
| Newton teğeti: eleman çarpımı | 10 976 H8'de 9,5 s; iki adımda 0,16 s | en büyük (küçük ağda) |
| Çarpanlama | 37 125 bilinmeyende 12,7 s; Cholesky + iç içe bölme 1,07 s | en büyük (büyük ağda) |
| Genel toplama | aynı ağda 0,04 s | önemsiz |
| Doğrusal olmayan iterasyon | adım başına 5–8 | WP09-T1 azaltır |
| Malzeme güncellemesi | J2 0,68; Chaboche 3,9; GTN 7,2; Hill48 41,6; sonlu yasalar 37–69 µs/nokta | %0,25–0,5 (J2) |
| Geçmiş saklama | J2 80; Chaboche 224; Maxwell 216 B/nokta | 10⁶ noktada 0,1–0,2 GB/adım |
| Gradyan (doğrusal, kendine eşlenik) | 103 155'te 0,04 s; 1,16·10⁶'da 1,5 s | önemsiz |
| Ağ inceltme (T3) | 8 192 → 64 898 hücre 0,61 s | önemsiz |
| RVE çözümü | nokta başına 19–2 243 ms | FE²'nin tamamı |
| Son işlem | 10 976 hücrede VTU 0,05 s; ZZ göstergesi 64 898 hücrede 0,03 s | önemsiz |

## 4. Matematiksel temel

**Eleme sırası.** Üç boyutlu ağda iyi bir iç içe bölmenin dolgusu $O(n^{4/3})$, işlemi $O(n^2)$'dir. P19'da dolgu 70,3 milyondan 37,4 milyona iniyor (SuperLU, aynı matris). Sıra yalnız koordinat ve komşuluktan çıkar; ağın düzenli olması gerekmez.

**Başa baş noktası.** Doğrudan çözüm $c_1n^2$, çok ızgara $c_2n$. Ölçülen noktalar: doğrudan 37 125'te 1,07 s, 103 155'te 7,3 s (üs ≈ 1,9); ızgarada çok ızgara 56 355'te 0,87 s, 1,16·10⁶'da 30 s. Izgarada kesişme birkaç 10⁴ serbestliktedir. Genel ağda çok ızgara olmadığından doğrudan çözücünün sınırı bellektir: 107 163'te 4,4 GB.

**Amdahl.** P11'de malzeme payı %0,5. Malzemeyi sonsuz hızlandırmak toplam süreyi en çok %0,5 azaltır. İki değişiklikten sonra pay yeniden ölçülür; ancak %30'u aşarsa yığın (batch) ya da GPU gündeme gelir.

## 5. Literatür araştırması

| Kaynak | Başlık | Erişim | Bu pakete katkısı | Bağlantı |
|---|---|---|---|---|
| Yazarı görülmedi, 2026 | (tek duyarlıklı 3-B topoloji optimizasyonu, RTX 3060'ta 33,5 milyon eleman) | arama özeti | Tek düğümde ulaşılan boyut: MPI kararının karşı kanıtı. | [adres](https://arxiv.org/abs/2611.12027) |
| Kronbichler ve Kormann 2019 | Fast matrix-free evaluation of discontinuous Galerkin finite element operators | yalnız künye | Matrissiz çarpımın kazancının mertebeyle değişimi. | [10.1145/3325864](https://doi.org/10.1145/3325864) |
| Munch ve diğerleri 2022 | Efficient Application of Hanging-Node Constraints for Matrix-Free High-Order FEM Computations on CPU and GPU | yalnız künye | Asılı düğümle matrissiz çözüm. | [10.1007/978-3-031-07312-0_7](https://doi.org/10.1007/978-3-031-07312-0_7) |
| Bell ve diğerleri 2023 | PyAMG: Algebraic Multigrid Solvers in Python | yalnız künye | Genel ağda önkoşul adayı (WP17-T2). | [10.21105/joss.05495](https://doi.org/10.21105/joss.05495) |
| Demmel ve diğerleri 1999 | A supernodal approach to sparse partial pivoting | yalnız künye | Bugün kullanılan SuperLU'nun yöntemi. | — |
| George 1973 | Nested dissection of a regular finite element mesh | depo kaydı (burada açılmadı) | Izgarada var olan eleme sırası; WP17-T5 onu koordinatlardan genel ağa taşır. | [10.1137/0710032](https://doi.org/10.1137/0710032) |

Erişim: yalnız künye — 4; arama özeti — 1; depo kaydı (burada açılmadı) — 1. Hiçbir kaynağın tam metni baştan sona okunmadı; denklemler etiketleriyle verilmiştir.

## 6. Alternatif yöntemlerin karşılaştırması

| Yöntem | Kazanç | Bedel | Karar |
|---|---|---|---|
| İki adımlı çarpım | × 41–111 (yalnız çarpım) | yok | **P0** (WP11-T1) |
| Koordinat tabanlı iç içe bölme + var olan Cholesky | × 12 (çarpanlama) | < 100 satır | **P0** (T5) |
| PARDISO | × daha | Intel lisanslı ikili; her makinede yok | isteğe bağlı, var |
| Cebirsel çok ızgara (PyAMG) | 10⁵ üstünde bellek | yeni bağımlılık; yakınsama yüksek kontrastta belirsiz | T2'de aday A |
| Geometrik çok ızgara, iç içe ağ | en hızlı | iç içe ağ ister | T2'de aday B; ızgarada var |
| Matrissiz çarpım | bellek; yüksek mertebede hız | düşük mertebede kazanç az | T2 ile birlikte ölçülür |
| Alan ayrıştırma (FETI, BDDC) | dağıtık bellek | büyük altyapı | alınmaz |
| GPU çok ızgara | var (CUDA) | CI'da sınanmıyor | korunur; NOT VERIFIED etiketi kalır |
| GPU'da malzeme | bugün en çok %0,5 | çift kod | alınmaz |
| Karma hassasiyet | önkoşulda float32 | yakınsama sınaması | GMG'de var; yayılmaz |
| MPI | > 10⁷ serbestlik | altyapının tamamı | P3; önce PETSc bağı |
| Düşük bellekli adjoint, checkpoint | geçmişli tasarım | bir ileri geçiş | WP15-T3 |

## 7. Önerilen algoritma

1. **T5:** Düğüm grafiği → en uzun eksende ortanca kesim → ayırıcı (alt yarının üst yarıya değen düğümleri) → özyineleme, yaprak 64 düğüm. Sıra ağ ve sınır koşulu değişmedikçe saklanır.
2. Simetrik ve pozitif pivot: Cholesky. Pivot ≤ 0: aynı sırayla LU, olay kaydı. Simetrik olmayan yasa (`thermo` künyesinden, WP02-T5): doğrudan LU.
3. **T1:** `python -m toporlogy bench` on satırı ayrı ölçer; önceki kayda oranı yazar, saniyeyi değil.
4. **T2:** PyAMG ve iç içe ağ GMG aynı üç problemde; kontrast 1, 1e-3, 1e-9.
5. **T3:** Süreç havuzu, sabit sıra, iş başına bir BLAS iş parçacığı.

## 8. Pseudocode

```text
geometric_dissection(X, graph, leaf = 64):
    stack ← [all nodes]
    while stack:
        S ← pop;  if |S| ≤ leaf: emit S; continue
        axis ← longest extent of X[S];  cut ← median
        upper ← {x > cut};  separator ← {i ∈ lower : i has a neighbour in upper}
        push separator (emitted last), upper, lower \ separator
    return parts in elimination order                      # dense blocks of the supernodal factorisation

tangent_solve(K, b):
    if structure == "symmetric":
        try: supernodal_cholesky(K, order).solve(b)
        except CholeskyPivotError: record event; lu(K, order).solve(b)
    else: lu(K, order, threshold = 0.1).solve(b)
```

## 9. Modül ve API taslağı

```python
# solvers/ordering.py (genişletme)
def mesh_dissection_blocks(points, cells, ncomp, free, leaf=64) -> tuple[np.ndarray, np.ndarray]: ...
# fem/mesh/linear.py (genişletme)
class Factorization:
    def __init__(self, A, structure="spd", solver=None, order=None, blocks=None) -> None: ...
# execution/bench.py (yeni)                 def run_bench(cases, out) -> BenchReport: ...
# solvers/amg.py (yeni, isteğe bağlı)       class MeshPreconditioner: ...
```

`order=None` bugünkü davranıştır; kayıtlı sonuçlar değişmez. `HistoryProblem` sırayı kendisi verir.

## 10. Veri tipleri

Eleme sırası int64 (nf,), blok boyları int64. Başarım kaydı: problem adı, serbestlik, süre, tepe bellek, iş parçacığı, işlemci adı, BLAS adı ve sürümü, commit.

## 11. Differentiability

Sıra ve çözücü değişikliği türevi değiştirmez; yuvarlama düzeyinde fark getirir. İterasyonlu çözücüde türev hatası çözücü toleransıyla doğru orantılıdır: tolerans, istenen gradyan hatasının en az 10 kat altında tutulur ve Taylor testiyle doğrulanır.

## 12. Sayısal riskler

- Cholesky limit noktasından sonra yanlış değil, **durur** (pivot ≤ 0); LU'ya sessizce düşmek kararsız dengeyi gizleyebilir. Bu yüzden olay kaydı zorunlu.
- Neredeyse sıkışmaz malzemede koşul sayısı büyür; artık denetimi korunur.
- Çok ızgarada boşluk elemanlarının kontrastı 1e-9: yakınsama durursa doğrudan çözücüye düşme (ızgarada var).
- Saniyelerin karşılaştırılması: bu kaptaki 2 çekirdek ile kullanıcının dizüstü aynı değildir. Belgeler yalnız aynı koşudaki oranı kullanır.

## 13. Parametre ve birim gereksinimleri

Yaprak boyu 64 düğüm (depodaki ızgara ölçümüyle aynı [R]; genel ağda taranır), eşik pivotu 0,1. Bellek MB, süre s, bilinmeyen sayısı.

## 14. Doğrulama problemleri

- P20 [T]: 8 019 serbestlikte yer değiştirme farkı 1,2e-15, iterasyon sayısı aynı (5, 8).
- Izgara [T]: 103 155 serbestlikte varsayılan yol 28,9 s, var olan `cholesky` seçeneği 7,3 s; iş 1e-13 içinde aynı. Seçenek PARDISO'suz makinede varsayılan değil; kayıtlı bit düzeyi sonuçları değiştireceği için bu ayrı bir karardır.
- Simetrik olmayan teğet (Drucker–Prager ilişkisiz): LU yolu.
- Kritik nokta sonrası: pivot olayı.

Bu pakete bağlı katalog problemi yok; doğrulama, prototiplerin ve kullanan paketlerin problemleriyle yapılır.

## 15. Beklenen yakınsama davranışı

Çok ızgarada iterasyon sayısı ağdan bağımsız: ızgarada 8·10³ → 1,16·10⁶ serbestlikte 11 → 10 (P11). Genel ağda aynı davranış kabul ölçütüdür.

## 16. Performans beklentisi ve ölçümü

10⁴, 10⁵ ve 10⁶ serbestlik matrisi ve ölçüm düzeni `13_HPC_AND_PERFORMANCE_PLAN.md` içinde. Ölçülmeyen hücre boş bırakılır.

## 17. Bağımlılıklar

PyAMG (MIT) yalnız T2'nin adayı ve isteğe bağlı. Başka paketlerden beklenen: WP06-T1 (FE² referansı), WP11-T1 (Eleman çarpımlarının iki adımda kurulması (yedi yer)), WP11-T2 (Genel ağda fizik operatörü). Bu paketin açtığı işler: yok.

## 18. Aşamalı uygulama planı

| İş | İçerik | Boyut (benzer iş: kod/test/test sayısı) | Önce | Grup | Puan | Kilometre taşı |
|---|---|---|---|:---:|---:|:---:|
| WP17-T5 | Genel ağda koordinat tabanlı iç içe bölme: simetrik teğette süper düğümlü Cholesky, değilse aynı sırayla LU | S (Z1 kohezif yasa (204/256/9)) | — | P0 | 4.06 | M0 |
| WP17-T1 | Performans tabanı ve gerileme izleme | S (benchmarks_f12a243.json) | WP11-T1 | P0 | 3.88 | M0 |
| WP17-T2 | Genel ağda çok ızgara önkoşulu ve matrissiz çarpım | M (gmg.py (600 satır)) | WP11-T2, WP17-T1 | P1 | 3.88 | M2 |
| WP17-T3 | Mikro çözümlerin paralel yürütülmesi | S (< 150 satır) | WP06-T1 | P2 | 3.31 | M6 |
| WP17-T4 | Dağıtık bellek (MPI) | XL (yeni altyapı) | WP17-T2 | P3 | 2.25 | M7 |

Boyut, depoda bitmiş benzer bir dilimin satır sayısıyla verilir; takvim süresi verilmez.

## 19. Kabul ölçütleri

- **WP17-T1** — on darboğaz ayrı ölçülür; süre yerine oran izlenir (aynı makine, aynı koşu).
- **WP17-T2** — 2·10^5 serbestlikten sonra WP17-T5'in doğrudan çözücüsünden hızlı ya da daha az bellekli; iterasyon sayısı ağla büyümez; kontrast 1e-9'da yakınsama kaydı.
- **WP17-T3** — sonuç çekirdek sayısından bağımsız (bit düzeyinde); verim ölçülür.
- **WP17-T4** — tek düğümde sınır ölçülmeden başlanmaz; PETSc ile bağ önce denenir.
- **WP17-T5** — çözüm LU ile ≤ 1e-10 göreli; 3,7e4 bilinmeyende çarpanlama en az 8 kat hızlı (P19: 12 kat); pozitif olmayan pivotta LU'ya düşer ve bunu kaydeder; limit noktası gizlenmez.

## 20. Mimariye uyum

Çözücü seçimi `Factorization` içinde kalır; fizik kodu yalnız yapıyı ("symmetric", "general") bildirir. `docs/mimari_plan.md` MPI'yi "şimdilik yapılmayacak" diyor; bu paket o kararı değiştirmiyor.

## 21. Açık bilimsel sorular

- Yoğunluk tasarımının gri bölgelerinde cebirsel çok ızgaranın iterasyon sayısı, tasarım siyah–beyaza yaklaşırken nasıl değişir?
- İterasyonlu çözücü toleransı ile son tasarımın saçılımı (WP15-T6) arasında ölçülebilir bir bağ var mı?

## 22. Kapsam dışı

FETI, BDDC; dağıtık bellek; GPU'da malzeme güncellemesi ve seyrek matris; kendi seyrek matris biçimimiz; başka kitaplıklarla hız yarışı. Hız karşılaştırması yalnız aynı problem, aynı hata ve aynı makinede anlamlıdır ve bu programın hedefi değildir.
