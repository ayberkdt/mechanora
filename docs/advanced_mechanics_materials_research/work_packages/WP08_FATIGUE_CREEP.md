# WP08 — Yorulma, sürünme ve ömür tahmini

**Kanıt etiketleri.** [K] kaynak okundu, hangi bölümü olduğu yazılı · [R] depoda uygulanmış ve test edilmiş · [T] bu paketin prototipinde ölçüldü ya da burada türetildi · [G] genel bilgi; uygulamadan önce kaynağından doğrulanacak · [A] yalnız özet ya da arama sonucu görüldü. P01–P21 prototipleri `prototypes/`, iş kimlikleri `schemas/research_tasks.json` içindedir.

**Karar.** Tek eksenli yorulma ve Norton sürünmesi hazır. En büyük açık çok eksenli yorulma: eşdeğer gerilme genliği bazı yüklerde tehlikesiz görünen ama kıran bir geçmişi sıfır hasar sayar. Sıra: kritik düzlem → FE'den K(a) ile çatlak büyümesi → yorulma kısıtlı tasarım. Sürünme-yorulma ömrüyle tasarım veri olmadan P3'te kalır.

## 1. Problemin tanımı

Uzay ve makine parçalarında ömrü üç şey bitirir: yüksek çevrimli yorulma (titreşim), düşük çevrimli yorulma (ısıl çevrim, akma) ve sürünme. Deponun ömür fonksiyonları tek bir gerilme genliği ister. Yapı ise her noktada altı bileşenli ve faz farklı bir geçmiş verir.

Neden önemli, tek örnek [T]: çekme $\sigma=S\sin\omega t$ ve burulma $\tau=(S/\sqrt3)\cos\omega t$ birlikte etki ederse $\sigma_{vM}(t)=S$ sabittir. Von Mises geçmişinin genliği sıfır, tahmini ömür sonsuzdur. Oysa yüzeye dik her düzlemde kayma gerilmesi çevrim yapar; genliği en az S/2'dir.

## 2. Depodaki karşılığı

| Kimlik | Yetenek | Sınıf | Kod, test, belge | Not |
|---|---|:---:|---|---|
| C090 | Tek eksenli yorulma: S–N, ε–N, SWT, Goodman, rainflow, Miner; Paris büyümesi | 3, 6 | `core/fatigue.py:rainflow`<br>`core/fatigue.py:strain_life`<br>+2<br>`test_fatigue.py`<br>`prereg/ASM_L1_fatigue.md` | Çok eksenli ölçüt yok. |
| C091 | Rastgele titreşim yorulması: RMS von Mises, dar bant, Dirlik | 4, 6 | `core/random_vibration.py:dirlik_damage_rate`<br>`core/random_vibration.py:rms_von_mises`<br>+1<br>`test_vibration.py`<br>`prereg/TMD_T6_vibration.md` | Bir seferde tek eksen. |
| C092 | Sürünme: Norton, Norton–Bailey, sürünme-plastisite | 4, 6 | `core/creep.py:NortonCreep`<br>`core/creep.py:NortonBaileyCreep`<br>+1<br>`test_creep.py`<br>+2<br>`foundations/CREEP_FORMULATIONS.md`<br>+1 | Üçüncül sürünme ve kopma yok. |
| C093 | Sürünme altında topoloji optimizasyonu, tam geçmiş adjointi | 5, 6 | `optimization/creep_topology.py:CreepStructure`<br>`optimization/creep_topology.py:pnorm_creep_strain`<br>`test_creep_topology.py`<br>+2<br>`prereg/CO_creep_topology.md`<br>+1 | Norton, 2-B, kendi sınıfı. |
| C094 | Çok eksenli yorulma, sürünme kopması, yorulma kısıtlı tasarım | 7 | — | — |

Sınıflar: 1 uygulanmış ve doğrulanmış; 2 uygulanmış, doğrulaması eksik; 3 yalnız malzeme noktası ya da bölge hesabı; 4 sonlu eleman analizi var, optimizasyon bağı yok; 5 optimizasyonda var, kapsamı sınırlı; 6 deneysel ya da endüstriyel doğrulama yok; 7 yok. Bütün referanslar `02_CURRENT_CAPABILITY_MATRIX.md` içinde.

## 3. Eksik olan yetenek

1. Çok eksenli ölçütler ve düzlem taraması; rastgele titreşimde çapraz tayf.
2. Çatlak büyümesinde eşik, kırılma sınırı, gecikme ve FE'den K(a).
3. Üçüncül sürünme, kopma ömrü ve dış değerleme belirsizliği.
4. Ömrün topoloji optimizasyonunda kısıt olması.

## 4. Matematiksel temel

**Kritik düzlem ölçütleri** (düzlem normali n) [G; her biri uygulanmadan önce kaynağından okunur]:

| Ölçüt | İfade | Alan |
|---|---|---|
| Findley | $\max_n\,[\tau_a(n)+k\,\sigma_{n,max}(n)]$ | yüksek çevrim |
| Sines (değişmez) | $\sqrt{J_{2,a}}+k\,\sigma_{h,m}$ | yüksek çevrim, oransal |
| Dang Van | $\max_t[\tau_{mezo}(t)+a\,\sigma_h(t)]\le b$ | sonsuz ömür |
| Brown–Miller | $\max_n[\Delta\gamma/2+S\,\Delta\varepsilon_n]$ | düşük çevrim |
| Fatemi–Socie | $\max_n\frac{\Delta\gamma}{2}\big(1+k\,\sigma_{n,max}/\sigma_y\big)$ | düşük çevrim, kayma tipi çatlak |
| SWT (düzlemde) | $\max_n[\sigma_{n,max}\,\varepsilon_{n,a}]$ | çekme tipi çatlak |

**Ömür kısıtının ölçeklenmesi.** Basquin'de hasar $D=\sum_i n_i/N_i\propto\sigma^k$, $k=-1/b\approx5$–$12$. D'yi doğrudan kısıtlamak optimizasyonu bozar: gerilme %10 artınca k = 10'da hasar 2,6 kat artar. Bunun yerine

$$g_e=D_e^{1/k}-1\le0$$

gerilmede doğrusaldır ve tek yük durumunda gerilme kısıtına indirgenir [T]. WP08-T5 bu biçimi kullanır.

**Çatlak büyümesi** [G]: Paris $da/dN=C\,\Delta K^m$ (var [R]); Walker $C\big[\Delta K/(1-R)^{1-\gamma}\big]^m$; NASGRO tipi $C\big[\tfrac{1-f}{1-R}\Delta K\big]^n\frac{(1-\Delta K_{th}/\Delta K)^p}{(1-K_{max}/K_c)^q}$. Sonuncunun altı parametresi vardır; açık lisanslı parametre bulunmadan yalnız biçim olarak eklenir.

**Sürünme hasarı** (Kachanov–Rabotnov) [G]; kopma süresi sabit gerilmede elle çıkar [T]:

$$\dot\varepsilon=A\Big(\frac{\sigma}{1-\omega}\Big)^n,\quad \dot\omega=\frac{B\sigma^r}{(1-\omega)^\phi}\ \Rightarrow\ t_r=\frac{1}{(1+\phi)B\sigma^r}$$

**Süre–sıcaklık parametresi:** Larson–Miller $P=\theta\,(C+\log_{10}t_r)$. Belirsizliği üsteldir: P'deki %1 hata, θ = 900 K ve C + log t_r = 25'te log t_r'yi 0,25, yani ömrü 1,8 kat kaydırır [T].

## 5. Literatür araştırması

| Kaynak | Başlık | Erişim | Bu pakete katkısı | Bağlantı |
|---|---|---|---|---|
| Chaboche 1989 | Constitutive equations for cyclic plasticity and cyclic viscoplasticity | yalnız künye | Statik toparlanma ve hız terimleri (WP02-T3). | [10.1016/0749-6419(89)90015-6](https://doi.org/10.1016/0749-6419(89)90015-6) |
| Chaboche ve diğerleri 2012 | Cyclic inelastic constitutive equations and their impact on the fatigue life predictions | yalnız künye | Çevrimsel yasa seçiminin ömür tahminine etkisi. | [10.1016/j.ijplas.2012.01.010](https://doi.org/10.1016/j.ijplas.2012.01.010) |
| Carrara ve diğerleri 2020 | A framework to model the fatigue behavior of brittle materials based on a variational phase-field approach | yalnız künye | Yorulmalı faz alanı (P3). | [10.1016/j.cma.2019.112731](https://doi.org/10.1016/j.cma.2019.112731) |
| Shamsaei ve diğerleri 2011 | Multiaxial fatigue evaluation using discriminating strain paths | yalnız künye | Kritik düzlem ölçütlerini ayıran gerinim yolları. | — |
| Dirlik 1985 | Application of computers in fatigue analysis | depo kaydı (burada açılmadı) | Mevcut Dirlik uygulaması. | — |
| Preumont ve Piefort 1994 | Predicting random high-cycle fatigue life with finite elements | depo kaydı (burada açılmadı) | Eşdeğer von Mises tayfı. | — |
| Ivarsson ve others 2021 | Plastic work constrained elastoplastic topology optimization | arama özeti | Yola bağlı adjoint ve plastik iş kısıtı; açık el yazması OSTI 1826871. | [10.1002/nme.6706](https://doi.org/10.1002/nme.6706) |
| Yazarı görülmedi, 2025 | Multimaterial topology optimization for finite strain elastoplasticity: Theory, methods, and applications | arama özeti | Sonlu gerinimde adjoint + AD, çevrimsel örnek; WP15-T1'in baz çizgisi. | [adres](https://arxiv.org/abs/2502.02052) |
| Yazarı görülmedi, 2026 | Stress-constrained Topology Optimization for Metamaterial Microstructure Design | arama özeti | Yüksek çevrimli yorulma ve artırılmış Lagrange. | [adres](https://arxiv.org/abs/2602.19662) |
| Yazarı görülmedi, 2025 | Thermo-mechanical fatigue damage constrained topology optimization | arama özeti | Sıcaklığa bağlı Basquin, optimize kirişlerde deney. | [adres](https://www.sciencedirect.com/science/article/pii/S0045782525005985) |
| Yazarı görülmedi, 2026 | Thermo-Structural Topology Optimization Considering Nonlinear Creep | kısmen, otomatik okuyucuyla | creep_topology için dış karşılaştırma problemi. | [adres](https://arxiv.org/abs/2607.22833) |
| NASA | Guidance On Strength, Fatigue, and Fracture Control Requirements for Additively Manufactured Spaceflight Hardware | arama özeti | Eklemeli imalat parçasında dayanım, yorulma ve kırılma denetimi gerekleri; açılmadı. | [adres](https://standards.nasa.gov/structures-mechanical-systems) |
| NASA | Fracture Control Implementation Handbook for Spaceflight Hardware, Volume 1 and 2 | arama özeti | Kırılma denetimi uygulaması; açılmadı. | [adres](https://standards.nasa.gov/structures-mechanical-systems) |

Erişim: arama özeti — 6; yalnız künye — 4; depo kaydı (burada açılmadı) — 2; kısmen, otomatik okuyucuyla — 1. Hiçbir kaynağın tam metni baştan sona okunmadı; denklemler etiketleriyle verilmiştir.

## 6. Alternatif yöntemlerin karşılaştırması

| Model | Veri | Gerilme bileşenleriyle ilişki | Sınır | Deneyle doğrulama | Karar |
|---|---|---|---|---|---|
| S–N, Basquin | tek eksenli R = −1 | tek genlik | akma üstünde geçersiz | farklı R'de numune | var |
| ε–N, Coffin–Manson, Morrow | gerinim denetimli | yerel gerinim | ağ yakınsamış gerinim ister | çentikli numune | var |
| Goodman, Gerber, SWT | R etkisi | ortalama gerilme | basma ortalaması belirsiz | R taraması | var; Gerber gereksiz |
| Miner | — | — | sıra etkisi yok | blok yükleme | var |
| Doğrusal olmayan birikim | blok deneyleri | — | parametre çoğalır | aynı | alınmaz |
| Findley, SWT düzlem | burulma + eksenel | altı bileşen, faz | malzemeye bağlı k | faz farklı deney | **P1** |
| Fatemi–Socie | ayrıca σ_y | aynı + akma | elastik-plastik gerinim gerekir | faz farklı düşük çevrim | P1'in ikinci adımı |
| Dang Van | iki sonsuz ömür deneyi | mezo gerilme | yalnız güvenli / değil | iç temas | P2 |
| Dirlik, dar bant | PSD | bugün tek eksen | durağan, Gauss | sarsıcı | var; çok eksen WP08-T2 |
| Paris, Walker | da/dN–ΔK | K(a) | kısa çatlak hariç | CT numunesi | var / S |
| Norton, Norton–Bailey | sürünme eğrisi | J2 akışı | üçüncül yok | çekme sürünmesi | var |
| Kachanov–Rabotnov | kopma süreleri | + azami asal gerilme payı | ağ bağımlı yerelleşme | çok eksenli kopma | P2 |

Birincil (Norton–Bailey) ve ikincil (Norton) sürünme ile gerilme gevşemesi depoda kapalı biçimle sınanmış [R]; üçüncül bölge yok.

**Ömür hedefli tasarım problemleri**

| Problem | Formülasyon | Yeri |
|---|---|---|
| Verilen ömürde en küçük kütle | $g_e$ yerel alan, artırılmış Lagrange | T5 (P1) |
| Hizmet süresi sonunda en küçük sürünme | son yer değiştirme, tam geçmiş adjointi | var [R]; Study'ye bağlı değil |
| N çevrim sonunda en büyük kalan rijitlik | çatlak boyu K(a) ile ilerler, kompliyans o çatlakla | T4 ve WP04-T6'dan sonra; önce son denetim |
| Sürünme–yorulma kısıtı | iki hasarın toplamı | T6 (P3); açık veri yok |
| Güvenilirlik tabanlı tasarım | ömür saçılımı, SORA | Uncertis köprüsü (WP14-T3) |
| Hasar toleranslı hafif yapı | başlangıç çatlağı, muayene aralığı | T4; önce son denetim |
| Yük geçmişinin tasarıma girmesi | blok tayfı: her blok bir yük durumu, hasarlar toplanır | T5 içinde |

## 7. Önerilen algoritma

1. **Düzlem taraması:** yarım küreyi eşit alanlı N_θ düzleme böl; her düzlemde normal gerilme geçmişi ve kayma yolu; kayma genliği en küçük çevreleyen daire ile; en kötü 5 düzlem çevresinde yerel iyileştirme.
2. **Çevrim sayımı** kritik düzlemdeki kayma bileşeninde rainflow; σ_n,max o çevrimin aralığından.
3. **Titreşim:** gerilme çapraz tayfı → her düzlemde normal ve kayma PSD'si → Dirlik.
4. **Çatlak:** K(a) birkaç a değerinde FE ile; aralık log-log kübik; büyüme bu eğriyle ve K_max = K_c'de durur.
5. **Tasarım:** $g_e$ yerel alan olarak artırılmış Lagrange'a.

## 8. Pseudocode

```text
critical_plane_life(sig[t, 6], criterion, material):
    planes ← equal-area directions on a hemisphere (N ≥ 400)
    for n in planes:
        s_n[t] ← n·σ[t]·n;   τ[t] ← in-plane shear vector (2 components)
        τ_a ← radius of the smallest circle that contains the path τ[t]
        P[n] ← criterion(τ_a, max s_n)
    n* ← refine the best 5 planes by a local search;   check P(n*) unchanged for a rotated input
    cycles ← rainflow(dominant component of τ on n*)
    D ← Σ 1 / N(P_i);   return life, n*, share of planes within 5 % of the worst
```

## 9. Modül ve API taslağı

```python
# core/multiaxial_fatigue.py (yeni)
def plane_histories(sig, normals) -> tuple[np.ndarray, np.ndarray]: ...
def findley(sig, k) / swt_plane(sig, eps) / fatemi_socie(sig, eps, k, sy) -> PlaneResult: ...
def critical_plane_life(sig, criterion, curve, *, eps=None) -> LifeEstimate: ...   # mevcut LifeEstimate
# core/fatigue.py (genişletme)
class WalkerLaw: ...    class GrowthLimits: ...          # ΔK_th, K_c
def grow_crack(K_of_a, law, a0, spectrum, limits) -> CrackGrowthEvent: ...
# optimization/fatigue.py (yeni)
class FatigueDamageField(LocalField): ...                # D^(1/k) − 1
```

## 10. Veri tipleri

Gerilme geçmişi (nt, np, 6); bellek nt·np·48 B: 10⁴ adım ve 10⁵ noktada 48 GB. Bu yüzden iki aşama: önce değişmezlerle eleme (en kötü %1 nokta), sonra tam geçmiş. Sonuç `LifeEstimate` + düzlem normali + eleme eşiği.

## 11. Differentiability

- Oransal yükte $D^{1/k}$ düzgün. Rainflow'da çevrim eşleşmesi değişince kırık; düzlem değişince kırık (max). İkisi de p-norm ile yumuşatılabilir; rastgele titreşimde spektral moment yolu zaten düzgündür.
- Sürünme geçmişinin tam adjointi depoda var [R] ve Norton'da sonlu farkla uyumlu.
- Kopma süresi yük dağılımına üstel bağlı: tasarım türevi $r/\sigma$ ile büyür; kısıt logaritmada yazılır.

## 12. Sayısal riskler

- Çentik gerilmesi ağla yakınsamadan ömür hesaplamak: ömürdeki hata ≈ k × gerilme hatası. %5 gerilme hatası, k = 10'da ömrü 1,6 kat değiştirir.
- Yoğunluk tabanlı tasarımda basamaklı sınırda sahte tepe; son ömür yalnız bağımsız ağda.
- Kachanov–Rabotnov ω → 1'de ağ bağımlı; WP04-T5 olmadan yapısal kopma tahmini verilmez.

## 13. Parametre ve birim gereksinimleri

σ_f', ε_f' (Pa, —), b, c (—), k (—), C ve m (ΔK birimiyle birlikte; MPa√m ve Pa√m karışması ömrü 10^(6m) kat bozar, kart birimi zorunlu), ΔK_th, K_c (Pa√m), A, n, Q (sürünme), B, r, φ. Ömür verisi log-normal saçılımıyla kaydedilir; ortalama eğri tek başına kabul edilmez.

## 14. Doğrulama problemleri

- Tek eksende mevcut SWT ve S–N ile aynı sonuç.
- 90° faz farklı çekme–burulma: Findley'nin sıfırdan farklı, von Mises geçmişinin sıfır hasar vermesi (negatif kontrol).
- Döndürülmüş tensörle aynı ömür.
- Çok eksenli rastgele: aynı tayftan üretilmiş zaman geçmişi ile.
- Deney: faz farklı çekme–burulma veri seti; bu turda seçilmedi (WP14).

| Kimlik | Problem | Karşılaştırılan | Referans | Eşiğin dayanağı | Durum |
|---|---|---|---|---|---|
| B19 | Kompakt çekme numunesi | K(a), J, yük–açılma | Peterson/Tada tipi K bağıntısı (genel bilgi; kaynağı açılmadan kabul ölçütü olmaz) | %1 (K) | planlı |
| B35 | Sürünme altında konsol tasarımı | sürünme uyumu: 4,29 / 91,0 / 1897 mJ | arXiv 2607.22833 (makine özeti; sayılar elle doğrulanacak) | %5; önce ileri çözüm | planlı |

arXiv 2607.22833'teki konsol, `creep_topology` için hazır bir dış problemdir: aynı yasa, aynı ağ, aynı yük. Kapsam farkı: orada kararlı ısı çözümü bağlı, bizde sıcaklık veriliyor. Sayılar makine özetinden alındı; karşılaştırma öncesi elle okunacak.

## 15. Beklenen yakınsama davranışı

Düzlem taramasında hata açısal adımın karesi. Paris integrali kapalı biçime ODE toleransıyla yakınsar. Sürünmede geri Euler birinci mertebe (depoda ölçülmüş [R]). Dirlik'in benzetime göre farkı yöntem hatasıdır, ağ ya da adımla kapanmaz.

## 16. Performans beklentisi ve ölçümü

Nokta başına 400 düzlem × nt işlem; vektörleştirilmiş NumPy ile ölçülecek, sayı verilmiyor. Tasarımda ek maliyet yük durumu başına bir adjoint; ölçüm: iterasyon başına çözüm sayısı ve süre.

## 17. Bağımlılıklar

Başka paketlerden beklenen: WP02-T3 (Birleşik viskoplastik Chaboche), WP02-T5 (Termodinamik künye), WP03-T10 (VCCT ve J ile kohezif sonuçların çapraz denetimi), WP12-T3 (Çok eksenli rastgele titreşim), WP14-T1 (Malzeme kartı 2), WP15-T1 (Genel geçmiş adjointi), WP15-T4 (Olay kuralı). Bu paketin açtığı işler: WP18-T2, WP18-T4.

## 18. Aşamalı uygulama planı

| İş | İçerik | Boyut (benzer iş: kod/test/test sayısı) | Önce | Grup | Puan | Kilometre taşı |
|---|---|---|---|:---:|---:|:---:|
| WP08-T1 | Çok eksenli yorulma: kritik düzlem ve gerilme değişmezi ölçütleri | M (T6 titreşim (573/386/15)) | — | P1 | 3.98 | M4 |
| WP08-T4 | Çatlak büyümesi: eşik, kritik tokluk ve gecikme; K katsayısı FE'den | S (L1 yorulma (422 satır) dilimi) | WP03-T10 | P1 | 3.92 | M4 |
| WP08-T5 | Yorulma kısıtlı topoloji optimizasyonu (yüksek çevrim) | M (stress_augmented_lagrangian (local.py)) | WP08-T1, WP15-T4 | P1 | 3.83 | M4 |
| WP08-T2 | Çok eksenli rastgele yorulma: gerilme çapraz tayfından ömür | S (T6 titreşim (573/386/15) dilimi) | WP12-T3, WP08-T1 | P1 | 3.71 | M5 |
| WP08-T3 | Sürünme hasarı ve kopma ömrü, uzun dönem belirsizliği | M (Sürünme TO (263/344/14)) | WP14-T1, WP02-T5 | P2 | 3.38 | M4 |
| WP08-T6 | Sürünme-yorulma ömrü kısıtlı tasarım | L (Sürünme TO (263/344/14)) | WP08-T3, WP02-T3, WP15-T1 | P3 | 2.60 | M7 |

Boyut, depoda bitmiş benzer bir dilimin satır sayısıyla verilir; takvim süresi verilmez.

## 19. Kabul ölçütleri

- **WP08-T1** — tek eksende mevcut SWT ve gerilme ömrü ≤ 1e-12; düzlem taraması dönmeden bağımsız ≤ 1e-6; yayımlanmış bir çok eksenli veri seti ömür saçılımı ×2 içinde.
- **WP08-T2** — benzetilen geçmişlerin rainflow sayımıyla ≤ %10; tek eksende Dirlik ile ≤ 1e-12.
- **WP08-T3** — sabit gerilmede kapalı biçim ≤ 1e-8; dış değerleme sınırı kartta: ölçülen sürenin en çok 3 katı.
- **WP08-T4** — sabit genlikte kapalı biçim ≤ 1e-8; K(a) FE ile el kitabı ≤ %1.
- **WP08-T5** — tek yükte gerilme kısıtına indirgenir; yayımlanmış L-kirişi sonucu; son tasarım bağımsız ağda denetlenir.
- **WP08-T6** — arXiv 2607.22833 konsolu ile ileri çözüm karşılaştırması; kapsam sorusu önce yazılır.

## 20. Mimariye uyum

`core` yalnız gerilme geçmişi alır, FE bilmez. Sonuç nesnesi mevcut `LifeEstimate`; kalibrasyon aralığı dışındaki ömür bugün olduğu gibi işaretlenir. `FatigueDamageField` mevcut yerel kısıt altyapısını kullanır; yeni optimize edici gerekmez.

## 21. Açık bilimsel sorular

- Eleme adımı (değişmezle ilk %1) kritik noktayı hangi olasılıkla kaçırır?
- Yorulma kısıtı, gerilme kısıtından farklı bir **topoloji** verir mi, yoksa yalnız kalınlık mı değişir? Oransal yükte fark olmaması beklenir; faz farklı yükte sorulmaya değer.
- Uzun süreli sürünme kopmasında dış değerleme belirsizliği tasarım kütlesine nasıl yansır?

## 22. Kapsam dışı

Kısa çatlak büyümesi; temas yorulması (fretting); kaynak yorulması; TMF'de faz etkisi; NASGRO veri tabanının kendisi (lisanslı); sertifikasyon amaçlı hasar toleransı analizi.
