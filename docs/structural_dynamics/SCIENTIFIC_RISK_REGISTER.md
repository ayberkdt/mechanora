# Bilimsel risk kaydı

Yalnız sonucu **sessizce** yanlış yapabilecek şeyler. Durum: *açık*, *denetimli* (bir test ya da çalışma anı denetimi yakalıyor), *kapalı*.

| No | Risk | Belirtisi | Denetim | Durum |
|:---|:---|:---|:---|:---|
| DR01 | Özdeğer çözücüsü bir modu atlar (F1) | "en düşük k mod" listesinde boşluk; etkin kütle toplamı eksik kalır | çözümden sonra sönümlenmiş ikinci geçiş; istenince atalet sayımı (Sylvester) | DY4 |
| DR02 | Tekrarlı ya da yakın modların tek tek karşılaştırılması | MAC düşük, oysa altuzay aynı | küme altuzayı, asal açılar | denetimli (`eigen_report`) |
| DR03 | Tasarım değişirken modların yer değiştirmesi (F6) | amaç bir iterasyonda sıçrar; yanlış mod iyileşir | mod kimliği, kesişme ve sapma ayrımı | DY9 |
| DR04 | FRF tepesinin iki örnek arasında kalması (F5) | sönüm küçüldükçe büyüyen, görünmeyen hata | banttaki en büyük değerin kanıtı | DY12 |
| DR05 | Yapısal (histeretik) sönümün zaman alanında kullanılması | darbe yanıtı darbeden önce başlar | nedensellik ölçüsü; zaman alanında reddedilir | DY10 |
| DR06 | Etkin kütle payının yanlış tabana bölünmesi (F4) | pay kaba ağda yüksek | bütün kütle | DY3 |
| DR07 | Modal kesme hatasının bilinmemesi | az modda küçük görünen gerilme | durağan artık ve hesaplanabilir üst sınır | DY11 |
| DR08 | Asal eksenlerin yakın momentlerde anlamsızlaşması | küçük bir kütle ekseni 40° çevirir | 1/(aralık) ile büyüyen açı belirsizliği; küme olarak bildirme | DY1 |
| DR09 | Çapraz spektrumun fiziksel olmaması | negatif varyans, 1'i aşan koherans | pozitif yarı tanımlılık; aradeğerlemede korunması | DY16 |
| DR10 | Sayısal sönümün fiziksel sönüm sanılması | enerji düşer, sönüm verilmemişken | spektral yarıçap ve sayısal sönüm oranı rapora yazılır | DY15 |
| DR11 | Yüksek mertebeli doğrusallaştırmada kötü ölçek | özdeğerin geriye dönük hatası büyük | ölçekleme, özdeğer başına geriye dönük hata | DY5 |
| DR12 | Gri hücrelerin yapay düşük frekanslı modu | mod enerjisi düşük yoğunlukta | `low_density_share` | denetimli |
| DR13 | Aynı varsayımı paylaşan iki kodun uyuşmasının doğrulama sanılması | iki kod aynı, deney başka | referans türü her sonucun yanında yazılır | denetimli (protokol) |
| DR14 | Kapalı biçimin bellekten yanlış yazılması | test ile kod aynı yanlışta birleşir | ikinci, bağımsız bir yol: sayısal integral, yüksek basamak ya da simgesel türev | denetimli (protokol) |
| DR15 | Rijit cisim modlarının sıfıra yakın ama sıfır olmayan özdeğerle dinamik yanıta karışması | düşük frekansta büyüyen yanıt | rijit modlar ayrıştırılır, momentumla sınanır | DY3, DY8 |
