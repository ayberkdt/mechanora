# 17 — P13, P17 ve P20 hangi koşullarda geçerli?

Uygulama programı bu üç sonucun yeniden sınanmasını istedi. P20 üretim kodunda baştan ölçüldü. P13 ikinci bir laminatla sınandı. P17'nin koşulları kendi
kaydından ve yeni küçük hesaplardan çıkarıldı. Bu dosya 24 Aralık 2026'da, prototipler ana dala alındıktan sonra yazıldı.

## P20: doğrusal olmayan adım yirmi kat hızlı

**Geçerli olduğu yer.** Sürenin eleman çarpımında ve çarpanlamada geçtiği koşular. Üretim kodunda aynı problem, aynı makine ve aynı toleransla
ölçüldü (`docs/foundations/prereg/SE4_bench.md`):

| Problem | Serbestlik | Eski | Yeni | Kat |
|---|---:|---:|---:|---:|
| J2, H8 | 38 475 | 431 s | 14,3 s | 30 |
| J2, H8 | 8 019 | 32,1 s | 1,6 s | 20 |
| J2, T10 | 8 019 | 26,8 s | 1,3 s | 21 |
| Drucker–Prager, H8 (simetrik olmayan teğet) | 8 019 | 24,1 s | 1,7 s | 15 |
| sonlu gerinimli J2, H8 | 8 019 | 31,2 s | 9,1 s; SE6'dan sonra 4,8 s | 3,4; SE6'dan sonra 6,5 |

**Geçerli olmadığı yer.**

- Malzeme yasası pahalıysa kazanç küçülür. Sonlu gerinimde sürenin %81'i malzemedeydi.
- 2 000 bilinmeyenin altında eski çözücü kullanılıyor; orada çarpanlama hızlanmaz.
- Ölçüler çubuk içindir. Aynı bilinmeyen sayısında küp gibi bir gövdenin ayırıcıları daha büyük, çarpanı daha doludur.
- PARDISO'nun kurulu olması sonucu değiştirmiyor: eski geçmiş çözücüsü onu hiç kullanmıyor, genel matrisi SuperLU ile çarpanlıyordu. PARDISO kuruluyken (NumPy 2.2.6,
  SciPy 1.14.1, tek iş parçacığı) 8 019 serbestlikte J2 30,3 → 1,7 s, Drucker–Prager 24,7 → 1,9 s; 38 475 serbestlikte J2 400 s'de bitmeyen koşu yerine 16,5 s.
- P20'nin eski koşusu kütüphanenin kendi adımıyla değil, P04'ün öngörücüsüyle yapılabilmişti: kütüphane o ağda adımı reddediyordu.

## P13: delikli IM7/8552 laminatı

**P13'ün kendisi doğrulama değildi.** Alt sınır (yalnız 0° katmanlarının lifleri kopar) önce hesaplandı ve beş çapta %13–21 düşük kaldı. ±45° liflerinin de koptuğu üst
sınır sonuç görüldükten sonra eklendi; −%2 … +%6 bu ikinci varsayımın sonucudur.

**İkinci laminatla sınama (SB5).** Model P13'teki hâliyle donduruldu, bant ve ölçütler önceden yazıldı, hiçbir sayı ayarlanmadı. Veri başka bir gruptan (Wisnom ve
ark. 2010), dizilim başka: [45/90/−45/0]₄ₛ.

| Delik | Deney (s) | Tahmin | Fark | 2 s bandı | Sonuç |
|---:|---:|---:|---:|---:|---|
| 25,4 mm | 331 (9,9) MPa | 332 | +%0,3 | 28,6 | içinde |
| 12,7 mm | 374 (3,8) | 370 | −%1,2 | 21,9 | içinde |
| 6,35 mm | 433 (8,8) | 436 | +%0,6 | 29,3 | içinde |
| 3,175 mm | 478 (14,8) | 524 | +%9,5 | 40,8 | **dışında** |

| Koşul | Durum |
|---|---|
| Laminat | iki yarı-izotrop dizilim, 0,125 mm katmanlar |
| Geometri | w/d = 5–6, çap 2–25 mm |
| Girdi | deliksiz dayanım aynı laminattan ölçülmüş; lif tokluğu katmandan |
| ±45° katkısı | lif doğrultusundaki tokluğun cos θ ile sayılması: kesit birim uzunlukta cos θ kadar lif keser. Bu kendi gerekçem, bir kaynaktan değil |
| Kırılma yolu | düz ve tek; ayrılma, lif boyunca yarılma ve kalınlık etkisi yok |

**Sınırı.** 6 mm'den küçük delikte tahmin yüksek kalıyor. Makale küçük numunelerde lif çekilmesi bildiriyor; düz çatlakta bu yok. Kalın katman, başka dizilim ve basma denenmedi.
**Körlük.** Model ikinci makale okunmadan önce sabitti, ama hesap yapılmadan önce makale okunmuştu; ön kayıtta elle yapılmış kestirim de (+11, +2,5, −0,5, +1 %) yazılıdır.
Dört noktalı bir sonuçtur.

## P17: kopma işinin türevinde ters işaret

**Geçerli olduğu yer.** Yük bir adım içinde sıfıra düşüyorsa (yapı yumuşama eğiminden esnekse) ve düşüşün yeri tasarıma bağlıysa: adjoint düşüşü sabit adımda
tutar, kayan sınırın katkısını görmez. Tek çubuk için kapalı biçimle gösterildi: −0,50 yerine +0,50. Eksik terim eklenince fark adım sayısıyla azalır.

**Geçerli olmadığı ya da bilinmeyen yer.**

- Yük sürekli azalıyorsa (yapı yumuşama eğiminden rijitse) sıçrama yoktur ve sıradan adjoint doğrudur.
- Viskoz düzenlileştirme sorunu ancak adım düşüşün genişliğini iyi çözüyorsa kaldırır. P17'nin tablosunda adım genişliğin 0,8 katıyken adjoint +1,35 (doğrusu
  0,52), 0,1 katıyken 0,58 (0,50); 0,04 katı ve altında fark %3'ün altında. Yani bir düşüş için yaklaşık yirmi beş adım gerekir.
- Birden çok kopma, dallanma ya da kopma sırasının tasarımla değişmesi denenmedi. Sıra değişince yanıt türevlenemez; terim eklemek yetmez.
- Bir sonlu eleman probleminde gösterilmedi. Sonuç bir serbestlikli modele aittir.

**Kural.** Kütüphanede kopma işi ya da son yük türevlenecekse önce olay sınıfı bildirilmeli (WP15-T4). Sınıf sıçrama ise ya düzeltilmiş türev verilmeli ya da
türev reddedilmelidir.

**Durum (SC4).** Kural artık kodda: `SolvedHistory.gradients` yumuşayan adımları arıyor, yolu sıçrıyorsa türevi reddediyor. Düzeltilmiş türev verilmiyor.
