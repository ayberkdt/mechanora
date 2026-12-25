# Eksik çözümlemesi

Soru "hangi fonksiyon yok" değil, "hangi mühendislik sorusu bugün yanıtlanamıyor ya da sessizce yanlış yanıtlanıyor". Madde madde durum [yetenek matrisinde](CURRENT_CAPABILITY_MATRIX.md).

## 1. Sessiz yanlışlar (önce bunlar)

| Soru | Bugünkü yanıt | Neden yanlış olabilir | Dilim |
|:---|:---|:---|:---|
| En düşük k mod hangileri? | k özdeğer | Tekrarlı özdeğerin bir kopyası eksik olabilir (F1) | DY4 |
| Bu frekans bandında kaç mod var? | yanıtlanamıyor | Lanczos bulduğunu verir, bulamadığını söylemez | DY4 |
| Kütlenin yüzde kaçı bu modlarda? | ızgarada pay | payda serbest düğümlerin kütlesi (F4) | DY3 |
| Bu bantta en büyük titreşim genliği ne? | verilen noktalardaki en büyük | tepe iki noktanın arasında kalabilir (F5) | DY12 |
| Birinci eğilme modunu yükselttim mi? | birinci sıradaki modu yükselttin | sıra değişmiş olabilir (F6) | DY9 |

## 2. Eksik temel

| Konu | Neye engel | Dilim |
|:---|:---|:---|
| Kütle dağılımı: merkez, asal eksenler, belirsizlikleri; ağ, yüzey ve montaj için | spin kararlılığı, balans, uydu ağırlık merkezi gereği, serbest cisim dinamiği | DY1 |
| Dönme ve momentum: serbest dönme, kararlılık, korunumlu integratör | uydu ayrılması, yutasyon, WP04'ün Lie grubu maddesi | DY2 |
| Esnek cismin rijit hareketi: momentum, ortalama eksenler, atalet yükü dengesi | serbest-serbest yapıda durağan ve modal yanıt | DY3 |
| Sönümlü özdeğer problemi | karmaşık modlar, kararlılık, jiroskopik etki, viskoelastik | DY5 |
| Kümenin türevi | tekrarlı frekansta tasarım, modların birleşmesi | DY6 |
| Ortak modal analiz | üç ayrı yol var; enerji, katılım ve gerilme her birinde başka | DY8 |

## 3. Bilerek alınmayanlar

| Madde | Gerekçe |
|:---|:---|
| Akustik–yapı ve tam akış–yapı etkileşimi (WP06.3) | yapıya bağlı akış çözücüsü yok; program "bağlaşımın doğruluğu gösterilmeden iddia yok" diyor |
| Alan ayrıştırma, dağıtık çözücü, GPU (WP14) | bu ortamda tek düğüm, 2 çekirdek, GPU yok; ölçülemeyen başarım iddia edilmez |
| Katman katman kabuk kuramları, solid-shell (WP10) | katmanlı kabuk + dengeden katmanlar arası gerilme %4'ün içinde; önce ölçümle ihtiyaç gösterilmeli |
| Sertifikasyon, uçuşa uygunluk | hiçbir belge bu amaçla kullanılamaz |

## 4. Araştırma sorusu olanlar

- Bir banttaki en büyük FRF'nin kanıtlı değeri tasarım amacı olabilir mi? Tepe frekansı tasarımla kayar; en büyük değer tek tepede düzgün, iki tepe eşitlendiğinde kırıktır (DY12, DY14).
- Lanczos'un kaçırdığı modu sayan ucuz bir denetim: sönümleme (deflation) ile ikinci geçiş kanıt değil, atalet sayımı kanıttır. Farkın bedeli ne (DY4)?
- Tasarımın asal ekseni, asal momentler yaklaşınca ne kadar güvenilir? Açı belirsizliği 1/(J₂ − J₁) ile büyür (DY1).
