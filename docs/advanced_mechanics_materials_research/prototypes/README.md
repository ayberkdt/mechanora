# Prototipler

Yirmi bir küçük, yalıtılmış sayısal deney. Hiçbiri toporlogy'yi değiştirmez ve hiçbiri üretim kodu değildir. On sekizi kütüphaneyi koşturur; P14 sonuç dosyalarını, P16 dış bir paketi, P17 yalnız bir denklemi kullanır. Hiçbiri ön kayıtlı değildi: sonuçları keşif ya da sonradan yapılmış sayılır.

Denetlenen commit `c592772`, 23–24 Aralık 2026; 2 çekirdek, 8 GB, GPU yok. Süreler başka makineye taşınmaz.

```bash
export PYTHONPATH=<toporlogy>/src OMP_NUM_THREADS=1
cd prototypes
python p01_constitutive_conformance.py --json results/p01.json      # her betikte --json ve kullanım satırı var
```

| # | Soru | Kısa sonuç | Not |
|---|---|---|---|
| P01 | 28 malzeme modeli nesnel, izotrop, enerjice tutarlı mı? | evet; üç negatif kontrol beklendiği gibi kalıyor | ~20 s |
| P02 | Modeller nerede geçersizleşiyor, geçersiz parametreyi reddediyor mu? | 26 kümeden 22'si reddedildi; Ogden \|α\| < 1 ve Arruda–Boyce N < 1 sessizce geçti | |
| P03 | Küçük gerinim yasaları sonlu gerinimde kullanılabilir mi? | 17 model, ~45 satırlık köprüyle; γ ≤ 0,5'e kadar çarpımsal modelle %0,3 | |
| P04 | Genel ağın Newton döngüsü ne kadar büyük adımı kaldırıyor? | 24×6×6'da reddediyor; öngörücüyle yakınsıyor | `--only-refinement` kısa sürüm |
| P05 | Katmanlı MITC4 kabuk, depodaki A, B, D ile doğru mu? | Navier'e 2. mertebe; a/h = 1000'de 0,999 | |
| P06 | Hıza bağlı kristal kayması Taylor programına yaklaşıyor mu? | sapma 1/n | |
| P07 | FE², malzeme sözleşmesinin arkasına oturuyor mu, maliyeti ne? | Hill–Mandel 2,5e-13; makro nokta başına 19–2 243 ms | |
| P08 | Faz alanı kodu Griffith yükünü veriyor mu? | ℓ = 0,02'de 0,994–0,999 | uzun: 1–5 dk/koşu |
| P09 | Olay noktalarında türev var mı? | beşinde kırık, birinde sıçrama; KS ve p-norm düzgün | |
| P10 | Yasalar bağımsız kodla aynı mı? | ≤ 2,7e-13; Perzyna'da norm dönüşümü gerekir | Python 3.11 ve NEML 1.5.4 |
| P11 | Zaman nereye gidiyor? | çarpım ve çarpanlama; malzeme < %1 | `--big` ~15 dk |
| P12 | Aynı girdi başka işlemcide aynı tasarım mı? | 22'de 2'si değil | ~1 saat |
| P13 | Açık delikli laminat ölçümü tutuyor mu? | üst sınır varsayımıyla −%2 … +%6 | veri: NTRS 20070035071 |
| P14 | YKN zinciri toporlogy'ye uyuyor mu? | 14 not, 0 kusur; eskime doğru yayılıyor | YKN gerekir; `--scan` depo taramasını ekler |
| P15 | Dört klasik problem | Cook, Kirsch, Scordelis–Lo, silindir | |
| P16 | P12'nin sorusu topoptlab'a sorulursa? | dört örnekte en çok %0,05 | topoptlab (GPL-3) yalnız çalıştırılır |
| P17 | Ani yük düşüşünde kopma işinin türevi? | ayrık adjoint ters işaretli; sıçrama terimi düzeltiyor | kütüphane gerekmez |
| P18 | İzotropik kafes yasası ne kadar yanlış? | ρ = 0,3'te 8/11 kafeste > %20 | kütüphane bunların çoğunu zaten reddediyor |
| P19 | P11'in ayırmadığı darboğazlar | Cholesky + iç içe bölme 12 kat; ızgarada 4 kat | `--big` ~3 dk |
| P20 | İki değişiklik birlikte? | 402,6 s → 19,7 s, aynı çözüm | `--big` 10⁵ serbestlik, 4,4 GB |
| P21 | OC, MMA, GCMMA, SiMPL ve beş başlangıç | başlangıç, optimize edici kadar etkili; amaç ölçeğinde bir kusur | ~15 dk; `--scaling`, `--memory` |

Bilinen eksikler:

- P13'ün üst sınırı (±45 liflerinin de kırıldığı) ilk sonuç görüldükten sonra eklendi.
- P11'de genel ağ H8, ~5·10⁴ serbestlik, 500 saniyelik sınırda sonuç vermedi; satır boş bırakıldı.
- P21'de tepe bellek dört optimize edicide aynı çıktı (784 MB): kitaplık yüklemesi belirliyor, optimize edicinin kendi payı ölçülemedi.
- P12 ve P16'da işlemci yolları tek makinede, kitaplık değişkenleriyle taklit edildi; gerçek farklı işlemci değildir.
