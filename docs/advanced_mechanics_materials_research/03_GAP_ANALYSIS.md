# 03 — Eksiklik analizi

Her satır bir ölçüme ya da depodaki bir kayda dayanır. "Listede yok" tek başına eksik sayılmadı: eksik, bir kararı engelleyen ya da yanıltan boşluktur.

**Kanıt etiketleri.** [K] kaynak okundu, hangi bölümü olduğu yazılı · [R] depoda uygulanmış ve test edilmiş · [T] bu paketin prototipinde ölçüldü ya da burada türetildi · [G] genel bilgi; uygulamadan önce kaynağından doğrulanacak · [A] yalnız özet ya da arama sonucu görüldü. P01–P21 prototipleri `prototypes/`, iş kimlikleri `schemas/research_tasks.json` içindedir.

## 1. Güvenilirliği bozan eksikler (önce bunlar)

| # | Eksik | Neyi bozuyor | Büyüklüğü | Çözüm |
|---:|---|---|---|---|
| G1 | Deneyle doğrulama hiç yok | her fiziksel iddiayı | sıfır veri seti | WP14-T1, T2; WP16-T4 |
| G2 | Doğrusal olmayan çözücüde öngörücü yok | ağ yakınsaması gösterilemiyor | 24×6×6 J2 çubuğu reddediliyor [T] | WP09-T1 |
| G3 | Doğrusal olmayan yol 20 kat yavaş | 10⁴'ün üstü pratikte kapalı | 402,6 s → 19,7 s [T] | WP11-T1, WP17-T5 |
| G4 | Doğrusal olmayan fizik için bağımsız kod yok | aynı yanlışın iki kez yazılması | dört yasa bu çalışmada karşılaştırıldı [T] | WP16-T2 |
| G5 | Olay noktasında türev kuralı yok | türev sessizce yanlış olabilir | kopma işinde **işaret ters** [T] | WP15-T4 |
| G6 | Tasarımın tekrarlanabilirliği raporlanmıyor | yayımlanan karşılaştırmaları | 22 örneğin 2'sinde > %1 [T] | WP15-T6 |
| G7 | Küçük gerinim bekçisi yok | dönen parçada sahte gerilme | 0,4°'de akmanın %1'i [T] | WP01-T3 |
| G8 | Kafes yasası yönsüz | 11 kafesin 10'u tasarımda kapalı; reddi aşınca rijitlik 2 kata kadar yanlış | 8 kafeste > %20 [T] | WP07-T1 |

## 2. Yetenek eksikleri

| # | Eksik | Neden önemli | Önkoşulu | Çözüm |
|---:|---|---|---|---|
| G9 | Geçmişe bağlı problemin genel ağda türevi | bütün ileri fiziği tasarıma bağlayan tek kapı | WP15-T2 | WP15-T1 |
| G10 | Genel ağda gerilme, burkulma ve modal yanıt | gerçek geometri | WP11-T1 | WP11-T2 |
| G11 | Katmanlı kabuk | bütün kompozit hat | — | WP03-T1 |
| G12 | İlerlemeli katman hasarı | ilk katman kırılması dayanımı %27–51 az gösteriyor [T] | G2, G11 | WP03-T3 |
| G13 | Değişken mod oranlı kohezif yasa | MMB %54 fazla [R] | — | WP03-T4 |
| G14 | Sıkışmaz plastik akışta eleman | limit yük fazla çıkar | G2 | WP11-T3 |
| G15 | Çok eksenli yorulma | faz farklı yükte sıfır hasar tahmini [T] | — | WP08-T1 |
| G16 | Altı eksen etkin kütle, SRS, çapraz tayf | uzay aracı denetim zinciri | — | WP12-T1, T3 |
| G17 | Eşleşmeyen ağda temas | montaj ve cıvata | WP11-T2 | WP10-T1 |
| G18 | Limit yük Study yanıtı | kararlılığa duyarlı tasarım | G5 | WP09-T2 |
| G19 | Kafes dayanımı ve sonlu boyut etkisi | rijitlik dayanım değildir | G8 | WP07-T2, T3 |
| G20 | FE² ve indirgenmiş model | mikro yapıdan yapıya | G2, G3 | WP06-T1, T2 |

## 3. Altyapı eksikleri

| # | Eksik | Çözüm |
|---:|---|---|
| G21 | Kart künyesinde 22 alanın çoğu yok; veri türü ayrımı yok | WP14-T1 |
| G22 | İddiadan ölçüme makinece izlenen zincir yok | WP16-T1 |
| G23 | Yeni test eşiğinin yazılı gerekçesi zorunlu değil | WP16-T5 |
| G24 | Başarım gerilemesi izlenmiyor | WP17-T1 |
| G25 | Belirsizlik kodunun iki kopyası (toporlogy ve Uncertis) | WP14-T3 |
| G26 | Genel ağda çok ızgara yok; 10⁵'te doğrudan çözüm 4,4 GB [T] | WP17-T2 |

## 4. Eksik gibi görünüp eksik olmayanlar

| Konu | Neden eklenmiyor |
|---|---|
| Nesnel gerilme hızları (Jaumann, Green–Naghdi) | Hencky ve çarpımsal formülasyon onları gereksiz kılıyor |
| Yeoh, HGO, CPB06, Yld89, Lemaitre | aynı işi yapan yasa var ya da veri yok |
| XFEM, IGA, CutFEM, ağsız, peridinamik | tasarım yoğunluk tabanlı; maliyet büyük, kazanç gösterilmemiş |
| MPI, GPU'da malzeme güncellemesi | malzeme payı %0,5; tek düğümde 10⁵ yeni açıldı |
| Yeni optimize edici | dört tanesi var; önce aynı ölçütle karşılaştırılmaları gerekir |
| Yeni kafes geometrisi | on birinin yönlü rijitliği henüz kullanılmıyor |
| Moleküler dinamik, mikro yapı faz alanı | başka araçların işi (WP13) |
| Yeni belirsizlik ve kalibrasyon kodu | Uncertis'te var |

## 5. Eksiklerin birbirine bağı

G2 ve G3 dışındaki 24 eksiğin 9'u doğrudan ya da dolaylı biçimde bu ikisine bağlı (G9, G10, G12, G14, G17, G19, G20, G24, G26): çözücü dayanıklı ve hızlı olmadan ne ağ yakınsaması ne FE² ne de genel adjoint gösterilebilir. Yol haritası bu yüzden yeni fizikle değil, küçük bir onarımla başlıyor.

En çok işi açan on beş iş:

| İş | İçerik | Doğrudan açtığı | Dolaylı dahil | Grup |
|---|---|---:|---:|:---:|
| WP01-T2 | Uygunluk takımı: her sözleşme modeli için nesnellik, izotropi, teğet, enerji ve dissipasyon sınaması | 11 | 39 | P0 |
| WP11-T1 | Eleman çarpımlarının iki adımda kurulması (yedi yer) | 5 | 28 | P0 |
| WP09-T1 | HistoryProblem'de teğet öngörücü, çizgi arama ve adım denetimi | 8 | 25 | P0 |
| WP14-T1 | Malzeme kartı 2: tam künye ve beş veri türü | 4 | 13 | P0 |
| WP03-T1 | Katmanlı MITC4 kabuk: A, B, D, kesme rijitliği ve katman geri kazanımı | 6 | 10 | P1 |
| WP11-T2 | Genel ağda fizik operatörü: gerilme, burkulma, modal ve yük durumu desteği | 4 | 9 | P1 |
| WP15-T2 | Türev sözleşmesi: modelin vektör–Jacobian çarpımı | 2 | 8 | P0 |
| WP15-T1 | Genel geçmiş adjointi: HistoryProblem'in tasarım ve parametre türevi | 6 | 6 | P1 |
| WP14-T2 | İlk ölçülmüş veri setleri: IN625 çekme, IM7/8552 delikli ve deliksiz | 4 | 6 | P0 |
| WP15-T4 | Olay kuralı: düzgün, kırık ve sıçramalı yanıtların etiketi | 4 | 6 | P0 |
| WP06-T1 | FE² referansı: RVE'nin malzeme sözleşmesi üstünden çağrılması | 3 | 6 | P1 |
| WP16-T2 | Bağımsız kod düzeneği: NEML, scikit-fem, CalculiX, MFEM | 2 | 6 | P0 |
| WP10-T1 | Eşleşmeyen ağlarda yüzey-yüzey temas (küçük kayma, dual mortar) | 4 | 5 | P1 |
| WP12-T1 | Uzay aracı zinciri: etkin modal kütle, taban uyarımı, şok tepki spektrumu | 3 | 5 | P1 |
| WP14-T3 | Uncertis köprüsü: kalibrasyon, belirsizlik ve güvenilirlik | 3 | 5 | P0 |
