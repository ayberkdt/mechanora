# Sonucu değiştirebilen varsayılanlar

31 Aralık 2026 – 1 Ocak 2027. 312 kaydın kapanışı ([`vv_kapanan.md`](vv_kapanan.md)) bazı yöntemlerin varsayılanını da değiştirdi. Eski
bir hesap bugün başka bir sayı verirse nedeni büyük olasılıkla bu listededir. Son sütun eski davranışın nasıl geri geleceğini söyler;
çizgi olan yerde eskisi hatalıydı ve geri gelmiyor.

| Yer | Önce | Şimdi | Ne zaman fark eder | Eskisi |
|:---|:---|:---|:---|:---|
| Ara yüz yasası, `core.cohesive.CohesiveLaw` | hasar, başladığı andaki mod karışımıyla ilerler | o andaki karışımla ilerler | karışım yol boyunca değişiyorsa; karışık mod eğilmesinde çatlağın yürüdüğü yük %54 yüksek çıkıyordu | `history="frozen"` |
| DCB, `fem.mesh.delamination.opening_control` | adım küçülünce duruyordu | numunenin düştüğü bir sonraki dengeye iniyor, sıçramayı yazıyor | bir ara yüz noktası ayrılırken | `settle=0` |
| Rastgele titreşimde yorulma, `core.spectral_fatigue` | Tovo–Benasciutti | α₀,₇₅² D_NB | geniş bantta ve iki tepede eski hasar %17'ye, k ≥ 8'de %33'e kadar eksikti | `method="tovo_benasciutti"` |
| Sünme, `core.creep.integrate_creep` | iki yarım adımın sonucu | tam adımla iki yarım adımın birleşimi | aynı adım sayısında hata 2,1e-3 yerine 5e-5 | `extrapolate=False` |
| Akış, `fem.flow.Flow` | kararlılaştırma katsayısı 12 | 24 | en ince ağda hız hatası üçte bir az | `stabilisation=12` |
| Çerçeve, `fem.frame` | kesit burulurken serbestçe çarpılır | çarpılma sabiti olan kesit, tutulduğu yerde çarpılamaz; `fix` her şeyi tutuyorsa onu da tutar | ince açık kesitte burulma ve yanal burkulma; Z çubuğun frekansı katıdan %14 ayrıydı, şimdi %0,14 | `Section(Cw=0)`, `fix(…, warping=False)` |
| İnce parçanın kabuğu, `workflow.thin.shell_of` | birleşimde gövdenin flanş içindeki şeridi iki kez, yuvarlak köşe hiç | ikisi de bir kez | kütle ve kabuğun birleşim çizgisi boyunca rijitliği | `joints=False` (birleşimdeki bütün düzeltmeler kapanır) |
| İnce katı elemanlar (`thin=True`) | enine kayma orta düzlemden | noktanın kendi yüksekliğinden | kalınlığı değişen eğri cidarda %18'e kadar | – |
| `solvers` ve `fem.mesh.linear.Factorization` | `"spd"` denen ama öyle olmayan matrisi sessizce çözer | `ValueError` | ters dönmüş hücre, burkulma yükünün üstündeki yük | `"symmetric_indefinite"` |
| MMA, `optimizers.MMA` | salınan değişken salınmaya devam eder | dört kez üst üste geri dönen değişkenin asimptotları yaklaşabilir | optimumu sınırların içinde olan değişkenler; adım sayısı ve bulunan yerel optimum değişebilir | `MMA(settle=0)` |
| Alt problem, `optimizers.MMA` ve `GCMMA` | L-BFGS-B nerede durduysa orada kalır (yirmide biri yarım) | Newton adımlarıyla sonuna kadar çözülür | sınırları çok farklı büyüklükte olan ya da adım kutusu içinde tutturulamayan problemler | – |
| `optimization.study.Study.run` | küçük adım koşuyu her zaman bitirir | kısıtını bozan bir tasarımdan çıkan küçük adım bitirmez | uygun olmayan başlangıç, süreksiz kısıt; koşu uzayabilir, `max_iter` yine sınırdır | – |
| Parça çalışması, `workflow.part_study` | en çok 12 tur | 30 tur; arama çoğu kez kendi biter | son turlarda kazanılan kütle | `rounds=12` |
| Bitmiş yüzey, `post.finalize` ve `post.pipeline.remesh` | kenarlar ve delik ağızları kesik, kirişlerin hacmi eksik, ince yerde üçgenler birbirini kesebilir | kenar, köşe, delik ağzı ve hacim korunur; kesişen üçgen önlenir ve sayılır (`report["crossings"]`) | hacim %1'e, dörtyüzlüyle yeniden hesap %14'e kadar | – |
| Prony dizisi, `core.fractional.prony_error_budget` | dal süreleri pencerenin alt ucundan başlar | bir onluk aşağıdan | hata dal sayısıyla düşmüyordu | `tau_span=(t_lo, 10 * t_hi)` |
| Vekil model, `optimization.surrogate`, `noise="none"` | külçe 1e-10 | 1e-12, yuvarlama isterse 1e-10'a kadar | veri noktalarındaki sapma 1,3e-6 yerine 1,4e-8 | – |
| Model önerisi, `workflow.idealize` | ağırlıklar çarpılmasız kirişe göre | bugünkü kiriş ve kabuğa göre yeniden uyduruldu | hangi modelin ilk önerildiği | – |

**Eniyileyicideki iki değişikliğin etkisi** depodaki 22 örnekte ölçüldü (son tasarımın amaç değeri, eski davranışa göre): 11 örnekte fark %0,01'in altında;
altısında sonuç %2,5'e kadar daha iyi (`stress_al_lbracket2d` −%2,5, `fiber_matrix_angle_cantilever2d` −%0,7), beşinde %1,3'e kadar daha kötü (`strong_mbb2d` +%1,3,
`fail_safe2d` +%0,2). Kötüleşenlerde koşu başka bir yerel optimumda bitiyor; kısıtlar her iki durumda da tolerans içinde.

**Yeni uyarılar.** `DrillingWarning`: düz yüzlü kabuk eğri bir cidarın burulmasını %1'den çok yumuşatıyor. `GreyCellWarning`: birim hücre
aramasından dönen hücrenin hiçbir yeri ne dolu ne boş.
