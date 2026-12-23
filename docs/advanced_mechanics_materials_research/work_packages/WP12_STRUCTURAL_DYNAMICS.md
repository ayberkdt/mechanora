# WP12 — İleri yapısal dinamik

**Kanıt etiketleri.** [K] kaynak okundu, hangi bölümü olduğu yazılı · [R] depoda uygulanmış ve test edilmiş · [T] bu paketin prototipinde ölçüldü ya da burada türetildi · [G] genel bilgi; uygulamadan önce kaynağından doğrulanacak · [A] yalnız özet ya da arama sonucu görüldü. P01–P21 prototipleri `prototypes/`, iş kimlikleri `schemas/research_tasks.json` içindedir.

**Karar.** Uzay aracı doğrulama zincirinin parçaları depoda dağınık ve ızgaraya bağlı. Zinciri tamamlayan üç halka eksik: altı rijit eksende etkin kütle, şok tepki spektrumu ve altsistem indirgemesi. Bunlar küçük, veri istemez ve doğrulaması kolaydır. Açık zaman adımlı çözücü ve darbe alınmıyor.

## 1. Problemin tanımı

Bir uydu parçası dört dinamik yükle denetlenir: sinüs taraması, rastgele titreşim, şok ve bunların öncesinde frekans gereği. Mühendisin istediği çıktı tek bir özfrekans değil, şu zincirdir:

```text
modlar → etkin kütle (6 eksen) → çentikleme ve sinüs → rastgele (3 eksen) → gerilme RMS → yorulma
                                                   └→ şok: SRS → tepe gerilme
```

Zincirin her halkası bir öncekinin çıktısını okur. Bugün tek eksen ve düzenli ızgarada, rastgele titreşim halkası çalışıyor.

## 2. Depodaki karşılığı

| Kimlik | Yetenek | Sınıf | Kod, test, belge | Not |
|---|---|:---:|---|---|
| C130 | Özfrekans ve tasarımı, mod izleme | 5 | `fem/modal.py:Modal`<br>`optimization/dynamics.py:MinEigenvalueKS`<br>+1<br>`test_modal.py`<br>+2<br>`foundations/EIGEN_RELIABILITY.md` | Statik u durumu yok; ızgara. |
| C131 | Harmonik yanıt ve tasarımı, hareketli taban | 5 | `fem/harmonic.py:HarmonicElasticity`<br>`fem/harmonic.py:modal_response`<br>+1<br>`test_vibration.py`<br>`prereg/TMD_T6_vibration.md` | Taban uyarımı yalnız analizde. |
| C132 | Newmark ile doğrusal zaman çözümü ve dinamik uyum | 5 | `fem/dynamics_newmark.py:Newmark`<br>`optimization/transient.py:DynamicCompliance`<br>`test_newmark.py`<br>`docs/vv_katalog.json` | Sayısal sönümsüz; doğrusal. |
| C133 | Şok tepki spektrumu, Craig–Bampton, çok eksenli tayf, dönme eksenlerinde etkin kütle | 7 | — | — |
| C135 | Etkin modal kütle: bir ötelenme ekseni, statik artık düzeltmesiyle | 4 | `fem/random_response.py:RandomResponse`<br>`test_vibration.py`<br>`prereg/TMD_T6_vibration.md` | Kiriş sonucu 0,6131 ile sınanmış; altı rijit yön ve genel ağ yok. |
| C134 | Doğrusal olmayan dinamik, açık zaman adımı | 7 | — | — |

Sınıflar: 1 uygulanmış ve doğrulanmış; 2 uygulanmış, doğrulaması eksik; 3 yalnız malzeme noktası ya da bölge hesabı; 4 sonlu eleman analizi var, optimizasyon bağı yok; 5 optimizasyonda var, kapsamı sınırlı; 6 deneysel ya da endüstriyel doğrulama yok; 7 yok. Bütün referanslar `02_CURRENT_CAPABILITY_MATRIX.md` içinde.

Denetim notları [R]: `random_response` atılan modların statik katkısını artık vektörüyle ekliyor (iyi); etkin kütle payını tek ötelenme ekseni için veriyor. `Newmark` ortalama ivmeyle sabit, sayısal sönümsüz. Harmonik yanıt hareketli tabanla analizde var, tasarımda yok. Statik ve modal durum aynı Study'de birlikte istenemiyor.

## 3. Eksik olan yetenek

1. Altı rijit yön (üç ötelenme, üç dönme) için katılım ve etkin kütle; genel ağda modlar.
2. SRS: taban darbesinden tek serbestlik zarfı ve yapının şok yanıtı.
3. Craig–Bampton ve kesme hatası kestirimi.
4. Çapraz tayf matrisiyle çok eksenli rastgele titreşim.
5. Doğrusal olmayan zaman çözümü ve denetimli sayısal sönüm.

## 4. Matematiksel temel

**Etkin kütle.** $R\in\mathbb R^{n\times6}$ rijit hareketler, $\phi_r$ kütleye göre normalize:

$$\Gamma_{rj}=\phi_r^{\mathsf T}MR_j,\qquad m_{rj}=\Gamma_{rj}^2,\qquad \sum_r m_{rj}=R_j^{\mathsf T}MR_j$$

Toplam eşitliği, bütün modlar alındığında tam sağlanır; bu en iyi sınamadır. Dönme eksenlerinde referans noktası sonuçla birlikte yazılır.

**Şok tepki spektrumu.** Her $f$ için $\ddot z+2\zeta\omega\dot z+\omega^2z=-\ddot u_g(t)$ çözülür, $\text{SRS}(f)=\max_t|\ddot u_{abs}|$. Zaman ilerletmesi, parçalı doğrusal girdide **tam** olan yinelemeyle (Nigam–Jennings tipi [G]). Yapı yanıtı üst sınırı: $\sum_r|\Gamma_r\phi_r|\,\text{SRS}(f_r)/\omega_r^2$ (mutlak toplam) ve kareler toplamının kökü; ikisi de tahmindir, zaman çözümüyle karşılaştırılır.

**Craig–Bampton.**

$$\begin{Bmatrix}u_b\\u_i\end{Bmatrix}=\begin{bmatrix}I&0\\-K_{ii}^{-1}K_{ib}&\Phi_i\end{bmatrix}\begin{Bmatrix}u_b\\q\end{Bmatrix}$$

Kesme hatası göstergesi: atılan modların statik katkısının enerjisi; ölçülen hatayla karşılaştırılmadan sınır diye sunulmaz.

**Çok eksenli rastgele.** $S_{\sigma\sigma}(\omega)=H(\omega)\,S_{aa}(\omega)\,H^{\mathsf H}(\omega)$, $S_{aa}\in\mathbb C^{3\times3}$ Hermitsel ve yarı pozitif tanımlı. Girdi bu iki koşulu sağlamıyorsa reddedilir.

**Genelleştirilmiş-α** [G]: $\alpha_m=\frac{2\rho_\infty-1}{\rho_\infty+1},\ \alpha_f=\frac{\rho_\infty}{\rho_\infty+1},\ \gamma=\tfrac12-\alpha_m+\alpha_f,\ \beta=\tfrac14(1-\alpha_m+\alpha_f)^2$. $\rho_\infty=1$ sayısal sönümsüzdür.

## 5. Literatür araştırması

| Kaynak | Başlık | Erişim | Bu pakete katkısı | Bağlantı |
|---|---|---|---|---|
| Preumont ve Piefort 1994 | Predicting random high-cycle fatigue life with finite elements | depo kaydı (burada açılmadı) | Eşdeğer von Mises tayfı. | — |
| Chung ve Hulbert 1993 | A time integration algorithm for structural dynamics with improved numerical dissipation: the generalized-alpha method | yalnız künye | WP12-T4. | [10.1115/1.2900803](https://doi.org/10.1115/1.2900803) |
| Simo ve Tarnow 1992 | The discrete energy-momentum method. Conserving algorithms for nonlinear elastodynamics | yalnız künye | Enerji korunumlu seçenek. | — |
| Craig ve Kurdila 2006 | Fundamentals of Structural Dynamics | depo kaydı (burada açılmadı) | Craig–Bampton ve katılım çarpanları. | — |
| Miles 1954 | On structural fatigue under random loading | depo kaydı (burada açılmadı) | Miles bağıntısı (depoda miles_rms). | — |

Erişim: depo kaydı (burada açılmadı) — 3; yalnız künye — 2. Hiçbir kaynağın tam metni baştan sona okunmadı; denklemler etiketleriyle verilmiştir.

Yer seviyeleri (GSFC-STD-7000, ECSS-E-HB-32-26 ve fırlatıcı kılavuzları) bu turda açılmadı. Kod varsayılan bir tayf **içermez**; kullanıcı kendi görev belgesinden girer ve kaynağı yazar.

## 6. Alternatif yöntemlerin karşılaştırması

| Konu | Seçenekler | Karar |
|---|---|---|
| Zaman integrasyonu | Newmark (var), HHT-α, genelleştirilmiş-α, enerji–momentum | genelleştirilmiş-α: HHT onun özel hâli. Enerji–momentum yalnız uzun süreli büyük dönmede gerekir |
| Açık merkezi fark | koşullu kararlı; kütle köşegen | alınmaz; önce dış kodla ihtiyaç |
| Altsistem | Craig–Bampton, serbest arayüz (Rubin), POD | Craig–Bampton: arayüz sabit, uydu–fırlatıcı pratiğiyle uyumlu |
| Şok | zaman çözümü, SRS zarfı | ikisi birlikte; zarf tek başına yeterli sayılmaz |
| Sönüm | modal, oransal, oransal olmayan (karmaşık mod) | modal; karmaşık mod ancak ölçülmüş yerel sönümleyici varsa |
| Doğrusal olmayan titreşim | harmonik denge | alınmaz |
| Taban uyarımı | hareketli taban, verilen ivme | harmonik ve rastgelede var [R]; geçicide T1 |
| Mod süperpozisyonu | statik düzeltmeli, düzeltmesiz | düzeltmeli hâli var [R]; kesme hatası T2 |
| Frekans yanıtıyla tasarım | harmonik kompliyans, frekans kısıtı | var [R]; hareketli tabanla tasarım yok |
| Geometrik sönüm (ışıma) | sonsuz ortam sınırı | alınmaz: uzaydaki yapının çevresinde ortam yok |

## 7. Önerilen algoritma

1. **T1:** `effective_mass(modal, reference_point)` → 6×nmod tablo; `shock_response_spectrum(pulse, f, ζ)`; `shock_response(modal, srs)`.
2. **T3:** `random_response` girişinde `PSD | CrossPSD`; tek eksen özel hâli bit düzeyinde aynı kalır.
3. **T2:** Kısıt modları mevcut çarpanlamayla; sabit arayüz modları `Modal` ile; indirgenmiş M, K ve geri dönüş matrisi.
4. **T4:** `HistoryProblem` artığına atalet terimi; aynı Newton (WP09-T1).
5. Zinciri çalıştıran tek işlev: `spacecraft_chain(study_result, environment)`; her halkanın girdisini ve kaynağını rapora yazar.

## 8. Pseudocode

```text
shock_response_spectrum(a_g[t], dt, freqs, ζ):
    for f in freqs:
        A, B ← exact one-step matrices for piecewise-linear a_g        # 2×2 each, functions of ω·dt, ζ
        z ← 0;  for n: z ← A z + B [a_n, a_{n+1}]
        peak ← max |−2ζω ż − ω² z| over the pulse and one free period after it
    warn if dt > 1/(10 f_max)

spacecraft_chain(part, env):
    modes ← solve until Σ m_eff ≥ target share per axis (default 90 %, reported per axis)
    check f1 ≥ env.f_min
    σ_rms ← random_response(modes, env.cross_psd);  D ← critical-plane damage (WP08-T2)
    σ_shock ← shock_response(modes, env.srs)
    table: load case, margin, model limits, source of every level
```

## 9. Modül ve API taslağı

```python
# fem/modal_tables.py (yeni)
def effective_mass(M, Phi, coords, reference=(0, 0, 0)) -> EffectiveMass: ...      # (nmod, 6), toplamlar
# core/shock.py (yeni)
def shock_response_spectrum(accel, dt, frequencies, zeta=0.05) -> np.ndarray: ...
# core/random_vibration.py (genişletme)      class CrossPSD: ...   # 3×3 Hermitsel, PSD denetimi
# optimization/rom.py (genişletme)           class CraigBampton: ...
# post/environment.py (yeni)                 def spacecraft_chain(result, environment) -> ChainReport: ...
```

## 10. Veri tipleri

`EffectiveMass`: frekans (nmod,), katılım (nmod, 6), pay (nmod, 6), toplam (6,), referans noktası. `CrossPSD`: frekans (nf,), matris (nf, 3, 3) complex128; birim g²/Hz ya da (m/s²)²/Hz, sınıfın alanı.

## 11. Differentiability

Etkin kütle ve frekans, tek katlı modda türevlenir; mod yer değiştirince kırık (mevcut mod izleme ve KS kullanılır). RMS gerilme düzgündür. SRS tepe anı değişince kırıktır; p-norm ile zamanda toplanabilir. Şok yanıtı tasarım kısıtı olarak önerilmiyor: tepe anı atlaması optimize ediciyi yanıltır.

## 12. Sayısal riskler

- Kesilmiş modlarla küçük gerilme: artık vektörü olmadan sabit noktada gerilme eksik çıkar; genel ağda da eklenmeli.
- SRS'de örnekleme: yüksek f'de dt yetersizse tepe kaçar.
- Boşluk elemanlarında yerel modlar: yoğunluk tasarımında kütle/rijitlik oranı; depoda ele alınmış [R], genel ağda yeniden sınanır.
- Doğrusal olmayan çözücüde ρ∞ < 1 enerji yer; plastik dissipasyonla karıştırılmaması için ayrı yazılır.

## 13. Parametre ve birim gereksinimleri

ζ (—, kaynağıyla; varsayılan %2 bir varsayımdır), PSD (g²/Hz), ivme (m/s²), kütle (kg), dönme ataleti (kg·m²). Birim karışması en sık hata olduğundan g ile m/s² arasındaki çarpan nesnede saklanır, kullanıcı koduna bırakılmaz.

## 14. Doğrulama problemleri

- Konsol kirişte ilk mod etkin kütle payı 0,6131 [R]; toplam, bütün modlarla.
- Yarım sinüs darbesinin SRS'i: kapalı biçim.
- Craig–Bampton: bütün modlarla tam sistem; mod sayısı azaldıkça hata eğrisi.
- Çok eksenli tayf: aynı tayftan üretilmiş zaman geçmişi.
- Genelleştirilmiş-α: tek serbestlikte sayısal sönüm oranı ρ∞ ile.

| Kimlik | Problem | Karşılaştırılan | Referans | Eşiğin dayanağı | Durum |
|---|---|---|---|---|---|
| B11 | Taylor silindir çarpması | son boy, mantar çapı | yayımlanmış veri henüz seçilmedi | deney saçılımı | engelli |
| B34 | Yarım sinüs taban darbesi | SRS | tek serbestlik derecesi | %0,1 | planlı |

## 15. Beklenen yakınsama davranışı

SRS yinelemesi parçalı doğrusal girdide tam; hata yalnız örneklemeden, dt². Craig–Bampton frekansları üstten yaklaşır; bağıl hata (ω/ω_kesme)⁴ mertebesinde beklenir [G], ölçülür. Genelleştirilmiş-α ikinci mertebe.

## 16. Performans beklentisi ve ölçümü

SRS: 1000 frekans × 10⁵ adım, vektörleştirilince saniyeler (beklenti; ölçülecek). Craig–Bampton'ın kazancı yalnız çok yük durumu ya da çok kez bağlanan altsistemde olur; bu, mod çözümü süresiyle birlikte raporlanır. Özdeğer çözümü bugün genel ağda ölçülmedi.

## 17. Bağımlılıklar

Başka paketlerden beklenen: WP09-T1 (HistoryProblem'de teğet öngörücü, çizgi arama ve adım denetimi). Bu paketin açtığı işler: WP07-T5, WP08-T2, WP18-T1, WP18-T2.

## 18. Aşamalı uygulama planı

| İş | İçerik | Boyut (benzer iş: kod/test/test sayısı) | Önce | Grup | Puan | Kilometre taşı |
|---|---|---|---|:---:|---:|:---:|
| WP12-T1 | Uzay aracı zinciri: etkin modal kütle, taban uyarımı, şok tepki spektrumu | M (T6 titreşim (573/386/15)) | — | P1 | 4.08 | M3 |
| WP12-T3 | Çok eksenli rastgele titreşim: çapraz tayf matrisi | S (random_response.py (98 satır)) | WP12-T1 | P1 | 3.81 | M5 |
| WP12-T2 | Craig–Bampton indirgemesi ve kesme hatası | M (rom.py (188) + modal (361)) | WP12-T1 | P1 | 3.77 | M5 |
| WP12-T4 | Genelleştirilmiş-α ile doğrusal olmayan zaman çözümü | M (dynamics_newmark.py (269 satır)) | WP09-T1 | P1 | 3.38 | M5 |
| WP12-T5 | Açık zaman adımlı çözücü | L (yeni çözücü) | WP12-T4 | P2 | 2.56 | M7 |

Boyut, depoda bitmiş benzer bir dilimin satır sayısıyla verilir; takvim süresi verilmez.

## 19. Kabul ölçütleri

- **WP12-T1** — etkin kütle toplamı = toplam kütle (≤ 1e-10); tek serbestlikte SRS kapalı biçim ≤ %0,1; yarım sinüs darbesi.
- **WP12-T2** — bütün modlar alınınca tam sistemle ≤ 1e-9; kesme hatası kestirimi gerçek hatayı kapsar.
- **WP12-T3** — tek eksende mevcut sonuçla ≤ 1e-12; bağıntılı iki eksende benzetimle ≤ %5.
- **WP12-T4** — ikinci mertebe; ρ∞ ile sayısal sönüm eğrisi; ρ∞ = 1'de enerji kayması ölçülür.
- **WP12-T5** — dalga yayılımı kapalı biçim; önce dış kodla ihtiyaç kanıtlanır.

## 20. Mimariye uyum

`core/shock.py` ve `CrossPSD` FE bilmez. Zincir bir `post` adımıdır: bitmiş tasarımın bağımsız denetimi. Study'ye yalnız frekans ve RMS gerilme yanıtı girer; bunlar zaten var.

## 21. Açık bilimsel sorular

- Etkin kütle payı kısıt olarak verilirse optimize edici modu "gizleyebilir mi" (kütleyi çok sayıda küçük moda bölmek)? Ölçüt pay değil RMS yanıt olmalı mı?
- Kademeli kafes dolgulu parçada homojenleştirilmiş modal model hangi frekansa kadar geçerli? (WP07-T3 ile)

## 22. Kapsam dışı

Darbe, dalga yayılımı, açık integrasyon; elastik bant aralığı ve vibroelastik metamalzeme; harmonik denge; akustik–yapı etkileşimi; giroskopik ve sönümlü karmaşık modlar. Zincirin çıktısı test kabulü ya da uçuş uygunluğu belgesi değildir.
