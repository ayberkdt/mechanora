# WP18 — Havacılık ve uzay demonstratörleri

**Kanıt etiketleri.** [K] kaynak okundu, hangi bölümü olduğu yazılı · [R] depoda uygulanmış ve test edilmiş · [T] bu paketin prototipinde ölçüldü ya da burada türetildi · [G] genel bilgi; uygulamadan önce kaynağından doğrulanacak · [A] yalnız özet ya da arama sonucu görüldü. P01–P21 prototipleri `prototypes/`, iş kimlikleri `schemas/research_tasks.json` içindedir.

**Karar.** Beş demonstratör, iş paketlerinin birleştiği yerdir; yeni fizik burada yazılmaz. Her biri üç basamakla büyür ve basamak, ancak kullandığı fiziğin kendi kanıtı varsa açılır. İlk hedef A1 ve B1: ikisi de P0 ve P1 işleriyle ulaşılabilir. D, veri olmadan yalnız yöntem gösterimidir.

**Uyarı, her çıktının ilk satırında:** bu örnekler araştırma demonstratörüdür. Uçuşa uygun değildir, sertifikasyona hazır değildir, tasarım yükü olarak kullanılmaz.

## 1. Problemin tanımı

Bir yeteneğin mühendislik değeri, tek başına çalıştığında değil, bir parçanın kararını değiştirdiğinde görülür. Demonstratörün sorusu "bütün modüller birlikte koşuyor mu?" değil, "hangi modül çıkarılırsa karar değişir?"dir. Her demonstratör bu yüzden bir **çıkarma çalışması** (ablation) içerir.

## 2. Depodaki karşılığı

| Kimlik | Yetenek | Sınıf | Kod, test, belge | Not |
|---|---|:---:|---|---|
| C190 | Havacılık ve uzay demonstratörleri | 7 | — | Yirmi iki örnek dosyası var; hiçbiri beş demonstratörün kapsamını taşımıyor. |

Sınıflar: 1 uygulanmış ve doğrulanmış; 2 uygulanmış, doğrulaması eksik; 3 yalnız malzeme noktası ya da bölge hesabı; 4 sonlu eleman analizi var, optimizasyon bağı yok; 5 optimizasyonda var, kapsamı sınırlı; 6 deneysel ya da endüstriyel doğrulama yok; 7 yok. Bütün referanslar `02_CURRENT_CAPABILITY_MATRIX.md` içinde.

Yakın örnekler: `shell_cylinder`, `vibration_bracket2d`, `hot_bracket2d`, `graded_gyroid3d`, `fiber_angle_cantilever2d` ve `stress_lbracket2d` YAML dosyaları. Hiçbiri kompozit kabuk, FE cıvatası ya da deneysel karşılaştırma içermiyor.

## 3. Eksik olan yetenek

Demonstratör başına eksik halka (iş kimlikleriyle) aşağıda; ayrıntılı basamaklar `14_AEROSPACE_DEMONSTRATORS.md` içinde.

| | Demonstratör | Bugün eksik |
|---|---|---|
| A | Kompozit uydu paneli | katmanlı kabuk (WP03-T1), sandviç (T8), katman hasarı (T3), kabuk burkulması (WP09-T4) |
| B | Metal braket | genel ağda yanıtlar (WP11-T2), FE cıvatası (WP10-T3), çok eksenli yorulma (WP08-T2) |
| C | Eklemeli imalat kafesi | yönlü rijitlik (WP07-T1), dayanım zarfı (T2), doğrudan karşılaştırma (T3), kusur (T4) |
| D | Yüksek sıcaklık parçası | birleşik viskoplastisite (WP02-T3), kopma (WP08-T3), artık gerilme (WP13-T1), **veri** |
| E | Kompozit basınçlı kap | eğri katmanlı kabuk, lif yolu kısıtı (WP03-T7), ilerlemeli hasar (T3) |

## 4. Matematiksel temel

Ortak problem kalıbı:

$$\min_{x}\ m(x)\quad\text{s.t.}\quad f_1\ge f_{min},\ \ \lambda_{burk}\ge\lambda_{min},\ \ \max_{e,k}I_{e,k}\le1/s,\ \ D_{yor}\le1/s_D,\ \ x\in\mathcal X_{üretim}$$

Her kısıtın yanında dört bilgi durur: hesaplayan model, doğrulama düzeyi, emniyet katsayısının kaynağı, etkin olup olmadığı.

**El hesabı başlangıç noktaları.** Optimizasyondan önce yazılır; sonuç bundan kötü ya da açıklanamaz biçimde iyiyse durulur.

*A, sandviç panel:* $D\approx\dfrac{E_ft_f(h_c+t_f)^2}{2(1-\nu^2)}$, $f_1=\dfrac{\pi}{2}\sqrt{\dfrac{D}{m''}}\Big(\dfrac1{a^2}+\dfrac1{b^2}\Big)$ (basit mesnet, kesme ihmal; kesme eklenince düşer).

*E, basınçlı kap:* ağ (netting) kuramı [T: iki denge denkleminden]:

$$t_\alpha=\frac{pR}{2\sigma_f\cos^2\alpha},\qquad t_{90}=\frac{pR\,(2-\tan^2\alpha)}{2\sigma_f}$$

Örnek: R = 0,2 m, patlama basıncı 45 MPa, α = 15°, σ_f = 2 326 MPa (IM7/8552 tek yönlü değer; sarılmış kapta azaltma katsayısı gerekir): $t_\alpha$ = 2,07 mm, $t_{90}$ = 3,73 mm.

## 5. Literatür araştırması

| Kaynak | Başlık | Erişim | Bu pakete katkısı | Bağlantı |
|---|---|---|---|---|
| NASA 1968 | Buckling of Thin-Walled Circular Cylinders | depo kaydı (burada açılmadı) | Silindir burkulmasında azaltma katsayısı; tasarım standardı, doğrulama değil. | [adres](https://ntrs.nasa.gov/citations/19690013955) |
| NASA 2021 | Requirements for Threaded Fastening Systems in Spaceflight Hardware | depo kaydı (burada açılmadı) | Depoda Bölüm 4.4'e kadar okunmuş. 24 Aralık 2026'da standards.nasa.gov'da sürüm B, değişiklik 0, etkin. | [adres](https://standards.nasa.gov/standard/nasa/nasa-std-5020) |
| NASA | Guidance On Strength, Fatigue, and Fracture Control Requirements for Additively Manufactured Spaceflight Hardware | arama özeti | Eklemeli imalat parçasında dayanım, yorulma ve kırılma denetimi gerekleri; açılmadı. | [adres](https://standards.nasa.gov/structures-mechanical-systems) |
| NASA | Fracture Control Implementation Handbook for Spaceflight Hardware, Volume 1 and 2 | arama özeti | Kırılma denetimi uygulaması; açılmadı. | [adres](https://standards.nasa.gov/structures-mechanical-systems) |
| NASA | (başlık kısmen görüldü: Structural Design and Test …) | arama özeti | Emniyet katsayılarının kaynağı; kullanmadan önce açılacak. | [adres](https://standards.nasa.gov/structures-mechanical-systems) |

Erişim: arama özeti — 3; depo kaydı (burada açılmadı) — 2. Hiçbir kaynağın tam metni baştan sona okunmadı; denklemler etiketleriyle verilmiştir.

## 6. Alternatif yöntemlerin karşılaştırması

| Seçenek | Artı | Eksi | Karar |
|---|---|---|---|
| Beş demonstratör aynı anda | görünürlük | hiçbiri kanıtlı olmaz | hayır |
| Tek büyük demonstratör | derinlik | bütün işler birbirini bekler | hayır |
| Üç basamaklı merdiven | her basamak kendi başına yayımlanabilir | daha çok bakım | **evet** |
| Endüstri parçası | gerçeklik | veri ve gizlilik | yalnız açık geometriyle |

## 7. Önerilen algoritma

1. Yük ve gerek belgesi (açık kaynak ya da "varsayım" etiketi).
2. El hesabı başlangıç tasarımı.
3. Topoloji/istif/boyut optimizasyonu.
4. Son geometri → bağımsız ağ → bütün denetimler (tasarımda kullanılmayan modeller dahil).
5. Saçılım: üç işlemci yolu, beş bozucu, malzeme belirsizliği (Uncertis).
6. Çıkarma çalışması: her kısıt sırayla kaldırılır; kütle ve yeni ihlal yazılır.
7. Durum tablosu: her satırda VERIFIED / PARTLY / NOT VERIFIED.

## 8. Pseudocode

```text
demonstrator(name, step):
    req ← load requirements;  assert every level has a source or the label "assumed"
    x0 ← hand design;  record margins
    x ← optimise(x0, constraints(step))
    part ← body-fitted geometry(x);  checks ← all analyses of the step on the new mesh
    for path in cpu_paths × perturbations: scatter.append(optimise(...))
    for c in constraints: ablation[c] ← optimise without c, then check c
    status ← evidence.status for every physics used                       # WP16
    write report: first line = research demonstrator, not flight-qualified
```

## 9. Modül ve API taslağı

```text
examples/demonstrators/
    A1_panel_stiffness.yaml … A3_panel_damage.yaml
    B1_bracket_static.yaml …
    requirements/<name>.yaml          # yük, kaynak, emniyet katsayısı
    expected/<name>.json              # aralık (tek sayı değil), saçılımdan
execution/demonstrator.py             # yukarıdaki sıra; yeni fizik içermez
```

## 10. Veri tipleri

Gerek dosyası: yük adı, değer, birim, kaynak, emniyet katsayısı, kaynağı. Sonuç dosyasında üç şey durur: payların tablosu (yük, kısıt, değer, sınır, pay, model, durum), saçılım aralığı ve çıkarma çalışmasının tablosu.

## 11. Differentiability

Tasarım kısıtı olarak yalnız "düzgün" ve "kırık" etiketli yanıtlar kullanılır. İlerlemeli hasar, patlama yükü ve göçme son denetimdedir; optimizasyona girmez (WP15-T4).

## 12. Sayısal riskler

- Birleşik problemde kısıtların biri sürekli etkin, öteki hiç etkin değilse örnek bir şey göstermez; çıkarma çalışması bunu ortaya çıkarır.
- Son geometriye geçişte kütle ve gerilme kayması; kayma rapora yazılır.
- Basamaklar arası karşılaştırma yalnız aynı ağ ve aynı yükle yapılır.

## 13. Parametre ve birim gereksinimleri

IM7/8552: bu paketteki küme (WP03, Bölüm 13). Al 6061-T6 ve Ti-6Al-4V: MIL-HDBK-5J değerleri (depoda). Bal peteği: açık veri seçilmedi → "assumed". Yük seviyeleri kullanıcıdan; depo varsayılan bir fırlatıcı tayfı taşımaz.

## 14. Doğrulama problemleri

A: delikli kupon (P13) ve kupon düzeyinde deliksiz çekme. B: çatal ya da konsol kupon, cıvata formülüyle fark. C: basma kuponu (açık veri seçilince). E: Navier/silindir kapalı biçimleri; patlama deneyi yok.

Bu pakete bağlı katalog problemi yok; doğrulama, prototiplerin ve kullanan paketlerin problemleriyle yapılır.

Demonstratörün **kendisi** doğrulanmış sayılmaz; yalnız bileşenleri. Bu cümle her raporda yer alır.

## 15. Beklenen yakınsama davranışı

Son denetim iki ağda; kütle değişmez, paylar h ile yakınsar. Tasarımın kendisinin ağdan bağımsızlığı süzgeç yarıçapı sabitken sınanır.

## 16. Performans beklentisi ve ölçümü

A1 kabuk modeli 10⁴ serbestlik; bir dizüstünde dakikalar (beklenti). B2 genel ağda 10⁵ serbestlik × 100–300 iterasyon: WP17-T5 ile iterasyon başına ~7–8 s doğrudan çözüm (P19'un ızgara ölçümü) → 0,2–0,7 saat, geri kalanı hariç. Her demonstratörün toplam süresi ve tepe belleği kayda girer.

## 17. Bağımlılıklar

Başka paketlerden beklenen: WP02-T3 (Birleşik viskoplastik Chaboche), WP03-T3 (İlerlemeli katman hasarı), WP03-T4 (Değişken mod oranlı kohezif yasa), WP03-T6 (İstif tasarımı), WP03-T7 (Lif yolu sürekliliği ve eğrilik kısıtı), WP03-T8 (Sandviç), WP07-T2 (Kafes dayanım zarfı), WP07-T3 (Doğrudan çözülen kafes ile homojenleştirilmiş çözümün karşılaştırma düzeneği), WP07-T4 (Üretim kusuru), WP08-T2 (Çok eksenli rastgele yorulma), WP08-T3 (Sürünme hasarı ve kopma ömrü, uzun dönem belirsizliği), WP08-T5 (Yorulma kısıtlı topoloji optimizasyonu (yüksek çevrim)), WP09-T4 (Katmanlı kabukta geometrik rijitlik ve burkulma yanıtı), WP10-T3 (Ön yüklü cıvatanın FE modeli ve 5020B formülleriyle karşılaştırma), WP11-T2 (Genel ağda fizik operatörü), WP12-T1 (Uzay aracı zinciri), WP12-T3 (Çok eksenli rastgele titreşim), WP13-T1 (Eklemeli imalat artık gerilmesi), WP15-T1 (Genel geçmiş adjointi). Bu paketin açtığı işler: yok.

## 18. Aşamalı uygulama planı

| İş | İçerik | Boyut (benzer iş: kod/test/test sayısı) | Önce | Grup | Puan | Kilometre taşı |
|---|---|---|---|:---:|---:|:---:|
| WP18-T1 | Demonstratör A: kompozit uydu paneli | L (birleşim) | WP03-T3, WP03-T4, WP03-T6, WP03-T8, WP09-T4, WP12-T1 | P2 | 3.19 | M3 |
| WP18-T5 | Demonstratör E: kompozit basınçlı kap | L (birleşim) | WP03-T3, WP03-T7, WP09-T4 | P2 | 3.06 | M3 |
| WP18-T4 | Demonstratör D: yüksek sıcaklık parçası | L (birleşim) | WP02-T3, WP08-T3, WP13-T1, WP15-T1 | P2 | 2.69 | M7 |
| WP18-T2 | Demonstratör B: metal braket | L (birleşim) | WP10-T3, WP08-T2, WP08-T5, WP12-T3, WP11-T2 | P2 | 3.19 | M5 |
| WP18-T3 | Demonstratör C: eklemeli imalat kafesi | L (birleşim) | WP07-T2, WP07-T3, WP07-T4 | P2 | 3.00 | M6 |

Boyut, depoda bitmiş benzer bir dilimin satır sayısıyla verilir; takvim süresi verilmez.

## 19. Kabul ölçütleri

- **WP18-T1** — her fizik kendi V&V kaydıyla; uçuş uygunluğu iddiası yok.
- **WP18-T2** — son geometri bağımsız ağda; cıvata yükleri FE tepkilerinden.
- **WP18-T3** — doğrudan çözülen kafesle fark raporu; burkulma ve akma sınırı birlikte.
- **WP18-T4** — ömür tahmini belirsizlikle; dış değerleme sınırı.
- **WP18-T5** — patlama yükü bant olarak; sarım kuralları son tasarımda.

## 20. Mimariye uyum

Demonstratör sürücüsü yalnız Study, `post` ve kanıt tablosunu çağırır. İçinde `if demonstrator == ...` türü fizik dalı bulunmaz; bu bir mimari testle korunur.

## 21. Açık bilimsel sorular

- Hangi doğrulama düzeyi, hangi kararı gerçekten değiştiriyor? Çıkarma çalışması bunun ilk nicel yanıtını verir.
- Çok kısıtlı problemde saçılım, tek kısıtlıya göre büyüyor mu?

## 22. Kapsam dışı

Gerçek görev parçası; yer testi planı; sertifikasyon belgesi; hidrojen ya da kriyojenik uyumluluk; darbe ve mikrometeorit; üretim makinesi kodu.
