# Doğrulama ve validasyon protokolü

Deponun kuralları geçerli ([12](../advanced_mechanics_materials_research/12_VERIFICATION_VALIDATION_PLAN.md), [TOLERANCES](../foundations/TOLERANCES.md)). Bu belge dinamiğe özgü olanı ekler.

## 1. Referans türleri

Her sonuç referansının türüyle yazılır. Tür düştükçe sonucun söylediği azalır.

| Tür | Anlamı | Örnek |
|:---:|:---|:---|
| R1 | kapalı biçim ya da basılmış sayı, kodun dışından | bisiklet karşılaştırmasının 14 basamaklı özdeğerleri |
| R2 | aynı problemin **başka bir yöntemle** çözümü | kovaryans: frekans integrali ile Lyapunov denklemi |
| R3 | başka bir ekibin kodu | scikit-fem, pyfe3d, Abaqus'ün basılmış sonucu |
| R4 | değişmezler ve dengeler | momentum, enerji, iz, simetri |
| R5 | aynı kodun yakınsaması | ağ, adım, mod sayısı |
| R6 | deney | ölçülmüş frekans |

R5 tek başına yetmez. R2, iki yol aynı kabulü paylaşıyorsa R5 sayılır.

## 2. Bir dilimin adımları

1. `docs/foundations/prereg/DYn_ad.md`: yöntem, denenip bırakılan seçenekler, commit'ten önce bilinenler, denetimler; her sınırın gerekçesi.
2. Kod ve testler, **koşulmadan** aynı commit'te.
3. İlk koşu; günlüğü saklanır.
4. Sonuç aynı belgeye yazılır. Tutmayan sınır gevşetilmez: gerçek sapma beklenen başarısızlık olur, testin kendi kusuru yazılır ve düzeltilmiş sınama yanına konur.

## 3. Olumsuz denetim

Her dilimde en az bir sınama, kasıtlı yanlışın yakalandığını gösterir (eksik terim, yanlış işaret, atlanan mod). Kör bir sınama hiçbir şey kanıtlamaz.

## 4. Dinamiğe özgü ölçüler

| Nicelik | Ölçü |
|:---|:---|
| özdeğer çifti | geriye dönük hata; küme için blok artık |
| mod sayısı | atalet sayımı |
| mod şekli | basitse MAC, kümeyse asal açı |
| FRF | bağıl fark, en kötü frekansta; ortalama değil |
| en büyük yanıt | banttaki en büyük değer ve onu veren frekans |
| zaman integrasyonu | mertebe, enerji ve momentum kayması |
| rastgele yanıt | RMS; benzetimde güven aralığı |

## 5. Deney

Kalibrasyon ile kör sınama ayrılır: kör sınamada tahmin, ölçüme bakılmadan önce commit'lenir. Ölçüme erişim yoksa sonuç **NOT VERIFIED** kalır; tahmin yine kayda girer.
