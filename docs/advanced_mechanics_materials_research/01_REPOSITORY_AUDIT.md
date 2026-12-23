# 01 — Depo denetimi

Denetlenen durum: `main`, commit `c592772` (23 Aralık 2026). Yöntem: kaynak kodu okundu, her yetenek için kod, test ve belge arandı, yirmi bir küçük prototip yazıldı. On sekizi kütüphaneyi olduğu gibi koşturuyor; P14 onların sonuçlarını YKN'ye bağlıyor, P16 dış bir paketi, P17 kütüphanesiz bir denklemi sınıyor. README esas alınmadı.

**Kanıt etiketleri.** [K] kaynak okundu, hangi bölümü olduğu yazılı · [R] depoda uygulanmış ve test edilmiş · [T] bu paketin prototipinde ölçüldü ya da burada türetildi · [G] genel bilgi; uygulamadan önce kaynağından doğrulanacak · [A] yalnız özet ya da arama sonucu görüldü. P01–P21 prototipleri `prototypes/`, iş kimlikleri `schemas/research_tasks.json` içindedir.

## 1. Kısa sonuç

- **Güçlü yan: sayısal disiplin.** 28 malzeme modelinin hepsi nesnellik, teğet ve enerji sınamasından geçti; bu denetim hiçbir bünye modelinde hata bulmadı (P01). Dört yasa bağımsız bir kodla 13 hane uyuyor (P10).
- **Zayıf yan: birleşme.** En ileri fizik (plastisite, sürünme, hasar, kohezif, faz alanı) tasarım zincirine bağlı değil; tasarımın zengin yanıtları da yalnız düzenli ızgarada.
- **En ciddi kusur:** genel ağdaki doğrusal olmayan çözücü, sıradan bir J2 çubuğunda ağ inceltilince adımı reddediyor (P04) ve gereğinden yaklaşık 20 kat yavaş (P20). İkisi de yüz satırın altında düzeltilir.
- **En büyük boşluk:** hiçbir sonuç ölçümle karşılaştırılmamış.
- **CI:** `main` dalının son koşusu kırmızı. Düzeltme iki commit olarak hazır (`fix/rounding-across-cpus`), henüz birleştirilmedi.

## 2. Boyut ve yapı

| Paket | Dosya | Satır | İçerik |
|---|---:|---:|---|
| `core` | 43 | 14 500 | tensör, spektral, malzeme yasaları, yorulma, laminat, kristal, ısı bağıntıları |
| `optimization` | 48 | 12 815 | Study, yanıtlar, kısıtlar, geçmişli tasarım, tanımlama, belirsizlik |
| `configuration` | 23 | 8 793 | YAML, kayıt, katalog kuralları |
| `fem` (ızgara) | 25 | 7 317 | elastik, burkulma, modal, akış, ısı, kabuk, plaka |
| `fem/mesh` | 27 | 7 172 | genel ağ, geçmişli çözücü, arayüz, faz alanı, temas, J |
| `solvers` | 15 | 4 358 | Newton, yol izleme, Cholesky, çok ızgara |
| `post`, `execution`, `boundary`, `design`, `optimizers`, `references` | 59 | 12 834 | geometri, koşu, sınır koşulu, süzgeç, optimize edici, 246 kaynak kaydı |
| **Toplam** | **243** | **68 764** | (kökteki 3 dosya dahil) |

Test tarafı: 253 test dosyası, 65 308 satır, 2 560 test fonksiyonu; parametrelerle 5 000'den fazla hızlı ve 179 yavaş test. 100 ön kayıt dosyası. Hata kütüğünde 152 kesin beklenen başarısızlık (124 düşük, 28 orta risk) ve 33 atlama kaydı var. Katalog 13 fizik, 15 eleman, 44 benchmark tanıyor.

## 3. README'de geçmeyen ya da geri planda kalan yetenekler

| Yetenek | Yer | Durumu |
|---|---|---|
| GTN: çekirdeklenme, birleşme, sonlu gerinim | `core/porous_plasticity.py` | çalışıyor; düzenlileştirme yok, büyük adımda takılıyor |
| Kohezif arayüz, DCB, ENF, MMB | `core/cohesive.py`, `fem/mesh/delamination.py` | çalışıyor; MMB yayılması %54 fazla |
| Faz alanı kırılması (AT1, AT2) | `fem/mesh/phase_field.py` | çalışıyor; bu denetimde ilk yapısal sınamasını geçti (P08) |
| Sonlu plastisite ve viskoelastisite | `core/finite_plasticity.py`, `core/finite_viscoelastic.py` | FE'ye bağlı |
| Chaboche, Hill48 | `core/cyclic_plasticity.py` | yalnız malzeme noktası; FE testi yok |
| Sürünme, sürünme-plastisite, sürünme altında tasarım | `core/creep.py`, `optimization/creep_topology.py` | çalışıyor; tam geçmiş adjointi var |
| LaRC04 | `core/larc04.py` | doğrusal kayma; kaynağı okunarak yazılmış |
| J integrali | `fem/mesh/jintegral.py` | 2-B doğrusal |
| Temas, Coulomb sürtünmesi | `fem/mesh/contact.py` | eşleşen düğüm |
| Taylor çarpanı, doku | `core/crystal.py` | akma hesabı; kristal plastisitesi değil |

## 4. İki doğrusal olmayan yol

Depoda iki ayrı doğrusal olmayan FE yolu var ve ortak kodları az.

| | `fem/nonlinear.py` | `fem/mesh/history.py` |
|---|---|---|
| Ağ | düzenli ızgara | genel ağ, yedi eleman |
| Malzeme | birim modüllü: SVK, neo-Hooke, J2 | sözleşmedeki bütün fiziksel yasalar |
| Türev | var (uyum, dissipasyon) | **yok** |
| Newton | ortak `solvers/newton.py`, çizgi arama, yay uzunluğu | kendi döngüsü; öngörücü ve çizgi arama yok |
| Study | var | yok |

Bu ayrım bir hata değil, geçmişten gelen bir sonuç. Program iki yolu birleştirmez: ikincisine öngörücü, hızlı çözüm ve türev verir (WP09-T1, WP11-T1, WP17-T5, WP15-T1).

## 5. Bu denetimin ölçerek bulduğu sorunlar

| # | Bulgu | Kanıt | Karşılığı |
|---:|---|---|---|
| 1 | `HistoryProblem.step`, verilen yer değiştirmeyi yazıp içeriyi eski yerinde bırakıyor (satır 179–180). J2 çubuğu 24×6×6 ve 32×8×8 ağda ikinci adımda reddediliyor | P04 | WP09-T1 |
| 2 | Yedi yerde dört operandlı `einsum`; H8'de iki adımlı çarpımdan 82 kat yavaş | P11, P19 | WP11-T1 |
| 3 | Genel ağ, simetrik teğeti SuperLU'nun COLAMD sırasıyla çözüyor: 12,7 s; deponun kendi Cholesky'si uygun sırayla 1,07 s | P19 | WP17-T5 |
| 4 | Izgarada, PARDISO olmayan makinede varsayılan doğrudan çözücü var olan `cholesky` seçeneğinden 4 kat yavaş | P19 | karar, WP17-T5'in notu |
| 5 | `ArrudaBoyce` N < 1'i, `Ogden` \|α\| < 1'i sessizce kabul ediyor | P02 | WP02-T1 |
| 6 | Küçük gerinim yasası 4,05° saf dönmede akma gerilmesi kadar sahte gerilme üretiyor; uyarı yok | P02 | WP01-T3 |
| 7 | Kafes tasarımı izotropik ortalamayla; depo bu yüzden 11 kafesin 10'unu reddediyor. Reddi aşan kullanıcıda hata ρ = 0,3'te 8 kafeste %20'nin üstünde | P18 | WP07-T1 |
| 8 | Faz alanında 3-B dördüncü mertebe tensör 2-B problemde de kuruluyor; kapalı biçim 22 kat hızlı | P08 | WP04-T1 |
| 9 | Aynı girdi, başka işlemci yolunda 22 örneğin ikisinde %1'den fazla farklı tasarım | P12 | WP15-T6 |
| 10 | YKN taraması 97 `@cite` kaydının 3'ünü görüyor | P14 | WP16-T1 |
| 11 | MMA ve GCMMA amacı ilk değerine bölüyor. Mekanizma örneğinin bir başlangıcında ilk değer 3,6e-4; çarpan c = 1000 sınırına dayanıyor, hacim kısıtı %46–58 aşılıyor. Kütüphane sonucu `feasible=False` ile bildiriyor | P21 | WP15-T5 |

## 6. Önceden bilinen ve hâlâ açık konular

- **MMB:** kohezif yasa mod oranını hasar başlarken donduruyor; yayılma yükü LEFM'nin %54 üstünde (kayıt ASM Z12).
- **GTN:** bazı %5 gerinim artışlarında yerel çözüm başarısız (DF07b), FE'de ıraksama (DX02).
- **3-B Hashin:** kaynağın denklemi okunamadığı için durdurulmuş. Doğru karar.
- **Kabuk:** yüzler dikdörtgen olmak zorunda; delme serbestliğinin ölçeği kapanmamış (R08).
- **Risk kütüğü:** 13 kayıttan R03, R08, R09, R11, R12 ve R13 kapanmamış görünüyor. R11 ("CI yerelde geçip orada kalıyor") bu çalışmanın düzeltme dalıyla kapanır; R12 ("yalnız sentetik malzeme") WP14 ile.
- **`docs/mimari_plan.md` Bölüm 5** genel ağda optimizasyonu "şimdilik yapılmayacak" diyor, ama `optimize_mesh` var. Belge güncellenmeli.

## 7. CI durumu

- `tests` işi `main`'de başarısız (23 Aralık). Neden: başka işlemcide yuvarlama farkı. Yerelde üç işlemci yolunda geçen düzeltme `fix/rounding-across-cpus` dalında; iki commit, bundle olarak verildi.
- `backends` haftalık işi 7, 14 ve 21 Aralık'ta başarısız. Bu denetimde kayıtları açılmadı; nedeni bilinmiyor.
- CUDA yolu CI'da koşmuyor. Kütüphane bunu `NOT VERIFIED` diye yazıyor; doğru.

## 8. Üç sık karışan ayrım

1. **Fail-safe topoloji optimizasyonu ≠ kırılma mekaniği.** Seçilmiş bir bölge silinir; tokluk, enerji ve yol yoktur.
2. **Özdeğer burkulması ≠ göçme yükü.** Kusursuz yapının çatallanma tahminidir.
3. **Etkin rijitlik ≠ dayanım; Taylor çarpanı ≠ kristal plastisitesi; ilk katman kırılması ≠ laminat dayanımı.** Her çiftin ilki depoda var, ikincisi yok.

## 9. Bu denetimin sınırları

- Bir makinede (2 çekirdek, 8 GB, GPU yok) yapıldı. Süreler başka makineye taşınmaz; oranlar yol göstericidir.
- 179 yavaş testin tamamı bu turda yeniden koşturulmadı. Önceki turda koşturulanlar geçti.
- `configuration`, `post` ve `boundary` paketlerinin kodu yalnız arayüz düzeyinde okundu.
- Kapsam dışında bırakılan ısı ve akış modülleri sınıflandırıldı, yeniden sınanmadı.
