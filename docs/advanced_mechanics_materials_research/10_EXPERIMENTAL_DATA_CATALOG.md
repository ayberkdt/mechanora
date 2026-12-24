# 10 — Deneysel veri kataloğu

Amaç, hangi modelin hangi ölçümle sınanabileceğini bugünkü gerçek erişim durumuyla göstermek. Hiçbir ham dosya bu pakete konmadı; indirme WP14-T2'nin işidir.

**Kanıt etiketleri.** [K] kaynak okundu, hangi bölümü olduğu yazılı · [R] depoda uygulanmış ve test edilmiş · [T] bu paketin prototipinde ölçüldü ya da burada türetildi · [G] genel bilgi; uygulamadan önce kaynağından doğrulanacak · [A] yalnız özet ya da arama sonucu görüldü. P01–P21 prototipleri `prototypes/`, iş kimlikleri `schemas/research_tasks.json` içindedir.

## 1. Bugün kullanılabilir setler

| Set | İçerik | Kaynak | Lisans | Bizim erişimimiz | Rol önerisi |
|---|---|---|---|---|---|
| IM7/8552 açık delik, d = 2–10 mm | dayanım, saçılım, 5'er numune; malzeme sabitleri | NASA NTRS 20070035071 [K] | kamuya açık el yazması | tablo makine özetiyle okundu; P13'te kullanıldı | doğrulama |
| IM7/8552 deliksiz [90/0/±45]3s | 845,1 MPa | aynı [K] | aynı | aynı | kalibrasyon değil, denetim |
| IM7/8552 kalifikasyon, ham | 238 s. | NCAMP CAM-RP-2009-015 [A] | Dağıtım Beyanı A | adres görüldü | kalibrasyon (elastik, dayanım) |
| IM7/8552 istatistik | 105 s. | NCAMP NCP-RP-2009-028 Rev B [A] | Dağıtım Beyanı A | adres görüldü | saçılım |
| IM7/8552 ölçekli açık delik, 3,175–25,4 mm | iki ölçekleme biçimi | Green, Wisnom, Hallett 2004; Wisnom ve Hallett 2009 [A] | açık kopya; koşul okunacak | özet | doğrulama ve negatif kontrol |
| IN625 çekme, farklı hızlar | numune başına CSV | NIST AM Bench 10.18434/mds2-2760 [A] | NIST açık lisansı | açıklama sayfası | üç hız kalibrasyon, bir hız doğrulama |
| IN625 çekme, farklı yönler | — | 10.18434/mds2-2588 [A] | aynı | aynı | anizotropi (Hill48) |
| IN718 baskı kirişi | sehim, gerinim, artık gerilme | 10.18434/mds2-2711 [A] | aynı | aynı | WP13-T1 |
| IN718 mikro yapı | — | 10.18434/mds2-2692 [A] | aynı | aynı | WP05 girdisi |
| IN625 sıcakta basma, HEDM | kafes gerinimi | 10.18434/mds2-2768 [A] | aynı | aynı | WP05-T1 |
| Gevrek kırılmanın dokuz problemi | ağ ve eğriler | Duke Research Data Repository, kayıt 401 [A] | okunmadı | adres | WP04-T1, T2 |
| Ti-6Al-4V ve Al 2024-T3, Johnson–Cook | sabitler ve deneyler | DOT/FAA/AR-03/57 [R] | kamuya açık | depoda okunmuş | WP02-T2 |

## 2. Dikkat edilmesi gereken iki bilinen sorun

- **CAI verisi.** NCAMP'ın CAM-RP-2013-020 raporu, 2008 IM7/8552 programında darbe düzeneğinin yanlış kurulduğunu bildiriyor [A]. Darbe sonrası basma değerleri bu rapor okunmadan kullanılmaz.
- **Doğrulama için eksik belirsizlik.** NTRS makalesi numune saçılımını veriyor, malzeme sabitlerinin belirsizliğini vermiyor. P13 bu yüzden "karşılaştırıldı", "doğrulandı" değil.

## 3. Öncelikli malzemeler

| Malzeme | Elastik, dayanım | Pekleşme, çevrim | Kırılma, yorulma | Sıcaklık | Boşluk |
|---|---|---|---|---|---|
| Al 2024-T3 | yok | Johnson–Cook sabitleri (FAA) [R] | Johnson–Cook kopması (FAA) [R] | yalnız JC terimi | elastik ve dayanım kartı, çevrim |
| Al 6061-T6 | depoda (MIL-HDBK-5J, A ve B) [R] | aranmadı | aranmadı | k, c_p, α düşük sıcaklıkta (NIST) [R] | pekleşme, yorulma |
| Al 7075-T6 | yok | aranmadı | aranmadı | yok | her şey |
| Ti-6Al-4V | depoda, tavlı levha ve sac (MIL-HDBK-5J) [R] | Johnson–Cook sabitleri (FAA) [R] | Johnson–Cook kopması (FAA) [R] | k, c_p, α (NIST) [R] | çevrim, HCP parametreleri |
| Inconel 718 | yok; yalnız k ve α (NIST) [R] | aranmadı | aranmadı | yok | E(θ), σ_y(θ), sürünme |
| Inconel 625 (AM) | AM Bench [A] | AM Bench, iki hız [K]; yöne bağlı akma beş açıda, depoda [K] | — | kısmi | çevrim |
| Paslanmaz çelik (304, 316) | E, k, α (NIST) [R] | aranmadı | aranmadı | var (düşük sıcaklık) [R] | dayanım, sürünme |
| IM7/8552 | NTRS, NCAMP | — | tokluklar NTRS'te [K] | oda + ΔT kür | kesme doğrusal olmayışı |
| IM7/977-3 | aranmadı | — | aranmadı | aranmadı | her şey |
| GFRP (cam/epoksi) | aranmadı | — | aranmadı | aranmadı | her şey |
| Bal peteği çekirdek | aranmadı | — | — | — | her şey |
| AM kafes basması | seçilmedi | — | — | — | her şey |

"Aranmadı" bu turda arama yapılmadığını söyler; verinin olmadığını değil.

## 4. Genel veri tabanları

| Kaynak | Ne verir | Bu program için |
|---|---|---|
| NIST (kriyojenik özellikler, AM Bench) | ölçülmüş, kaynaklı, açık | birinci tercih |
| NASA NTRS | rapor ve makale; tablo elle alınır | birinci tercih; kompozit ve kırılma |
| FAA teknik raporları | Johnson–Cook, çarpma, bağlantı | hıza bağlı metal |
| Materials Project, NOMAD | hesaplanmış (DFT) tek kristal elastik sabitleri | yalnız WP05'in C₁₁, C₁₂, C₄₄ girdisi; tür etiketi `literature (computed)` |
| Üniversite depoları (Duke, Bristol) | makaleye ekli ham veri | sınama problemleri |
| MMPDS | tasarım değerleri | **ticari**: tablo ve sayı girilmez |
| CMH-17 | kompozit tasarım değerleri | **ticari**: aynı; NCAMP raporları açık karşılığı |
| MIL-HDBK-5J | son açık sürüm (2003) | depoda kullanılıyor [R]; güncel MMPDS'in yerine geçmez |

## 5. Kayıt biçimi

```yaml
schema: 2
kind: measured                      # measured | literature | fitted | assumed | synthetic
designation: IM7/8552               # 1
grade: "190 gsm, 35 % RC"           # 2
heat_treatment: NOT RECORDED        # 3  boş bırakılamaz
process: autoclave                  # 4
orientation: "[90/0/45/-45]3s"      # 5
temperature: {min: 296, max: 296, unit: K}
strain_rate: NOT RECORDED
specimen: {type: open hole tension, hole_mm: 6, width_mm: 36}
loading: uniaxial tension
test: {type: static, standard: NOT RECORDED}
source: {text: "Camanho, Maimí, Dávila 2007", locator: "tablo (numara elle doğrulanacak)", url: "https://ntrs.nasa.gov/citations/20070035071", doi: null}
licence: public release (NTRS)
uncertainty: {type: specimen standard deviation, value: 25.3, unit: MPa}
samples: 5
acquisition: transcribed from a table
validity: {note: "oda sıcaklığı, w/d = 6"}
extrapolation: forbidden
correlation: NOT RECORDED
calibration: none
validation: {role: validation, preregistration: null}
data: {quantity: strength, value: 438.7, unit: MPa}
sha256: null                        # ham dosya varsa zorunlu
```

## 6. İlk üç adım

1. NTRS tablosu gözle okunur, dört sayı makine özetiyle karşılaştırılır.
2. AM Bench IN625 dosyaları indirilir; SHA-256, birim ve lisans yazılır; kalibrasyon–doğrulama ayrımı ön kayda girer.
3. Açık delik sınaması ön kayıtla yeniden koşulur; ardından Wisnom–Hallett'in kalın katmanlı seti negatif kontrol olarak eklenir.
