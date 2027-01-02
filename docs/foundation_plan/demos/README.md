# Altı gösterim

Altı parça, yükten tasarıma kadar aynı kütüphaneden geçiyor. Her parçanın sayıları ve hedefleri [`examples/demonstrators/`](../../../examples/demonstrators) içindeki dosyasında; hedefler, sınırları ve gerekçeleri ilk koşudan önce yazıldı ([kayıt](../../foundations/prereg/FD_V08_demonstrators.md)). Raporlardaki özet kodu dosyanınkiyle aynı olmak zorunda; bir test bunu denetliyor.

**Hiçbir parça üretilmedi ve ölçülmedi.** Aşağıdaki her sayı hesap; “başka program” sütunu bağımsız bir hesap demek, deney değil. Hiçbiri kullanıma uygunluk iddiası taşımıyor.

| Gösterim | Aşamalar | Planın işleri | Tam boy: tuttu / kaçtı / NOT VERIFIED | Küçük boy |
|:---|:---|:---|:---|:---|
| [A. Cihaz kutusu taşıyıcısı](a_equipment_support.md) | durağan, kiplere ayırma, indirgenmiş model, rastgele titreşim ve şok, yorulma, hafifletme | T01, D01, D02, D03, T07, V03 | 13 / 0 / 0 | 13 / 0 / 0 |
| [B. Kompozit kanat](b_aeroelastic_wing.md) | tabakalar, durağan hava, ıraksama, çırpınma, itme sonrası hareket, sağanak, dizilim tasarımı | L02, L06, E01–E07 | 12 / 2 / 0 | 12 / 2 / 0 |
| [C. Sandviç panel](c_sandwich_panel.md) | eğilme, bir yüzü ısıtma, frekanslar, burkulma, yüzey kırışması, sesin geçişi | L02, L05, H02, D01, T05, A04, A05 | 11 / 0 / 0 | 11 / 0 / 0 |
| [D. Diskli mil](d_rotating_component.md) | kritik hız ve dönme hareketleri, ısı iletimi, sıcak mil, diskte dönme ve ısı gerilmesi, sabit boyda gevşeme | D05, M04, H01, H02, F03 | 12 / 1 / 0 | 12 / 1 / 0 |
| [E. Cıvatalı bağlantı](e_bolted_connection.md) | sıkma, ayırma, geri bırakma, yana itme, delikte dayanma | T03, T04, M02 | 12 / 3 / 0 | 11 / 4 / 0 |
| [F. Eniyilenmiş braket](f_optimized_bracket.md) | en hafif tasarım, dış çizginin çizilmesi, hücreleri yarıya bölünen ağlarda yeniden hesap, düzeltme turları, en katı rakip | C05, C06, O03, O04, O07 | 9 / 2 / 0 | 10 / 1 / 0 |

## Kaçan hedefler (tam boy)

| Hedef | Ölçülen | Sınır | Anlamı |
|:---|:---|:---|:---|
| B3 | dengeli dizilimin eğilme–burulma bağı, özel dizilimin 0,55'i | en çok 0,5 | beklenti yanlıştı: +45 ve −45 tabakaları ayrı yüksekliklerde olduğu için dengeli dizilim de bağlıyor |
| B6 | en düşük kritik hız, bir kaba ağ takımına göre %6,4 farklı | %5 | hız ağdan henüz bağımsız değil |
| D4 | diskin geriye yatma hareketi elle formülün %8,4 altında | %5 | formül mili diskin yüzünde ankastre sayıyor; CalculiX aynı ağda dört frekansı %0,03 içinde veriyor |
| E7 | çekme kuvveti bırakılınca cıvatada %4,3 daha az ön yük kalıyor | %2 | sürtünme yolun bir kısmını tutuyor; CalculiX de aynısını söylüyor (17,17 kN, bizde 17,22 kN). Sürtünmesiz hesapta kayıp yok. Beklenti yanlıştı |
| E9 | CalculiX ile yer değiştirme farkı %5,5 (kaba ağda %4,2) | %3 | o programın yüzeyler arası teması sürtünmeyle duruyor, eski (düğüm–yüzey) teması koşuyor. Sürtünmesiz halde iyi teması koşuyor ve fark ağ inceldikçe %1,4'ten %0,8'e iniyor. Sürtünmeli halin bağımsız denetimi **açık** |
| E11 | uzaydaki modelde cıvatanın kısalması, dönel modeldekinden %5,4 az | %2 | uzaydaki hücreler beş kat uzun; aynı boydaki hücrelerle fark %1,1 |
| F4 | son tasarım en iyilik koşullarını %81 kaçırıyor | %2 | bütün sınırlar tutuyor, ama tasarım en hafifi değil; koşu yineleme sayısıyla bitti |
| F9 | parçanın en dar aralığı 0,28 mm | en az 1,0 mm | bir kesici oraya giremez. Aralığın genişliği tasarımdan istenmiyor; başka NumPy ve SciPy sürümleriyle 0,57 ile 1,65 mm arasında çıktı |

## Ne gösterdiler

- **A.** Taşıyıcının ilk tasarımı gereğinden ağır: aynı koşulları %56 daha az sacla karşılayan bir biçim var (6,4 mm ve 50 mm; ilk frekans 120 Hz). 4218 bilinmeyenin yerine 12'yle hesaplanan titreşim 2e-6 içinde aynı.
- **B.** 30 m/s'ye kadar ıraksamayan ve çırpınmayan kanat 24,5 g (dengeli 26,4 g, yarı-izotrop 37,7 g); PanelAero ile çırpınma hızı farkı %0,25.
- **C.** Katman katman çizilen panel, tek bir kirişin formülleriyle eğilmede %0,2, burkulmada %0,2, yüzey kırışmasında %0,8, seste 0,33 dB içinde.
- **D.** Kritik hız sıcakta %4,3 düşüyor; şekil değiştirme enerjisinden yapılan tahmin bunu %0,13 içinde veriyor.
- **E.** Çekme yanal kenarlardan gelince cıvatanın gerilmesi önce *azalıyor* (kaldıraç etkisi); plakalar ayrılınca çekmenin tamamını taşıyor. Yana itmede her yüz kayarken kuvvet 5,26 kN; elle hesap 5,40 kN.
- **F.** Yoğunluklar her sınırı tuttuğu hâlde çizilen ilk parça izin verilenin 2,2 katı gerilmeyle çıktı; dört düzeltme turundan sonra 0,87. Aynı alandaki en katı braket 1,84 katıyla kalıyor. Hangi turun tuttuğu yuvarlama hatalarına bağlı: öteki sürümlerle üç tur yetti ve parça %7 hafif kaldı. **Zayıf yanı:** dış çizgi biraz içeri alınınca (0,65) parça ikiye ayrılıyor; üretim payına dayanıklı tasarım istenmedi.

## Yolda kütüphanede bulunan hatalar

Beşi de düzeltildi ve kendi testini aldı: yükü sıfıra dönen sürtünmeli cıvatalı bağlantı reddediliyordu (E); 0,1 ve 0,2 sürtünmede temas çözücüsü kısır döngüye giriyordu (E); düzensiz ağda yatak, milin kendi dönmesini tutuyordu (D); rijit yüzü olan parçada taban hareketi o yüzü yerinde bırakıyor, yanlış gerilmeyi uyarısız veriyordu (A). Bu, ilk rapor 0'ı 0'la karşılaştırıp “tuttu” dediği için fark edildi; rapor artık bunu saymıyor. Beşincisi: parçadaki gerilmeyi düzelten katsayılar bir sonraki turda geri alınıyordu, bu yüzden kapanan çentik geri geliyor ve hangi turun tuttuğu şansa kalıyordu (F); artık katsayı yalnız artıyor.

Açık kalan iki eksik: şeritleri darbeyle aynı anda karşılaşmayan (ok açılı) kanatta sağanak yok; CalculiX dosyasına noktadaki kütle yazılamıyor.

## Koşmak

```powershell
python examples/demonstrators/a_equipment_support.py --reduced     # küçük boy, bir iki dakika
python examples/demonstrators/a_equipment_support.py               # tam boy
```

Rapor `runs/<ad>/report.md` dosyasına yazılır. Kurulu olmayan bir program (CalculiX, PanelAero) o aşamayı atlatır; ona dayanan hedef NOT VERIFIED olur. Buradaki tam boy raporlar Python 3.11 ve SciPy 1.12 ile üretildi.
