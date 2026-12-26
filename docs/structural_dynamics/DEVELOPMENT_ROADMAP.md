# Yol haritası

Program sekiz sprint öneriyor (A–H). Sıra korunuyor, iki değişiklikle:

1. **Başa EK paketi kondu** (DY1–DY3): kütle merkezi, asal eksenler, momentum, dönme. Programa ek olarak istendi ve WP01'in rijit cisim modları, WP05'in etkin kütlesi, WP06'nın jiroskopik terimleri bunlara dayanıyor.
2. **Sprint A'nın ilk işi bir hata onarımı** (DY4): eksik mod bulan denetim olmadan modal analiz, mod takibi ve frekans yanıtı eksik mod üzerine kurulur.

## Dilimler

Kabul ölçütleri ilk koşudan önce `docs/foundations/prereg/DY*.md` içinde sayıyla yazılır; aşağıdakiler onların özetidir.

| Dilim | İçerik | Paket | Kabul ölçütünün özü |
|:---|:---|:---|:---|
| DY1 | Kütle dağılımı: merkez, atalet, asal eksenler, gerçekleştirilebilirlik, balans; yüzey, ağ, montaj, tasarım | EK | kapalı biçimler; uzak cisimde basamak kaybı yok; türevler |
| DY2 | Dönme: serbest dönmenin kapalı çözümü, spin kararlılığı, korunumlu integratörler | EK, WP04 | eliptik fonksiyon çözümü; Montgomery açısı; momentum korunumu |
| DY3 | Esnek cismin rijit hareketi: rijit kütle matrisi, momentum, ortalama eksenler, atalet yükü dengesi; F4'ün onarımı | EK, WP01 | geometriden gelen kütle ile aynı; elastik modların momentumu sıfır |
| DY4 | Sayılmış özdeğerler: F1'in onarımı, banttaki bütün modlar, özdeğer sınırları | WP01 | hiçbir mod kaçmıyor; sayım yoğun çözümle aynı |
| DY5 | Karesel ve polinom özdeğer problemi | WP01 | yayımlanmış özdeğerler 14 basamak; geriye dönük hata makine düzeyinde |
| DY6 | Pertürbasyon: özvektör türevi, küme türevi, izdüşürücüler | WP01, WP12 | yüksek mertebe farkla; tekrarlı özdeğerde |
| DY7 | Özdeğer çözücülerinin karşılaştırması | WP01, WP14 | aynı doğrulukta süre ve bellek |
| DY8 | Ortak modal analiz: altı yönde etkin kütle, enerji, yerelleşme, gerilme, ön gerilme, kütle matrisleri | WP01 | NAFEMS FV32; kiriş ve plaka kapalı biçimi |
| DY9 | Mod kimliği: takip, kesişme ve sapma (veering), optimizasyonda izlenen mod | WP01, WP12 | sırayla takip ile sistemli karşılaştırma |
| DY10 | Sönüm modelleri: pasiflik, nedensellik, viskoelastik iç değişkenler | WP03 | iç değişkenli doğrusal sistem ile karmaşık modül aynı |
| DY11 | Frekans yanıtı: FRF ailesi, doğrudan ve modal, kesme hatasının sınırı | WP02 | sınır gerçek hatayı örter |
| DY12 | Rezonans: kutuplar, sıfırlar, banttaki en büyük yanıtın kanıtı | WP02 | ince taramayla aynı; keskin tepede kaba tarama ile fark |
| DY13 | Uyarlamalı frekans taraması | WP02 | hata kestirimi bağımsız noktalarda sınanır |
| DY14 | Rezonansa dayanıklı tasarım | WP02, WP12 | yalnız frekans yükseltmenin yetmediği örnek |
| DY15 | Zaman integrasyonu: genelleştirilmiş-α ailesi, spektral özellikler | WP04 | mertebe, sayısal sönüm eğrisi kuramla |
| DY16 | Çok eksenli rastgele titreşim: çapraz spektrum matrisi | WP05 | Lyapunov ve zaman benzetimi ile |
| DY17 | Dönen yapılar: girdap (whirl), sayım, kritik hız, yataklar, iç sönüm, uzayda dönen esnek cisim | WP06, EK | iki serbestlik dereceli rotor, gerilmeli kiriş kuramı, Bryan halkası, serbest dönen rijit cisim |
| DY18 | Genliğe bağlı titreşim: harmonik denge, dallar, Floquet; ince parçalar için tam kübik model; ani yük | WP04 | eliptik kapalı çözüm, atış yöntemi, Mathieu haritası |
| DY19 | Çok eksenli ve spektral yorulma, ömre göre tasarım | WP07 | kapalı biçimler; benzetilmiş geçmişte sayım |
| DY20 | Periyodik yapılarda dalgalar, kanıtlı bant boşluğu, hücre tasarımı | WP11, WP17 D | kapalı bağıntılar; bütün bölgede kanıt; sonlu sıra |
| DY21 | Burkulma sonrası davranış, en kötü ve rastgele kusur, en büyük yük ve türevi, taşınan yüke göre tasarım | WP09 | elastika; tam çözümle fark; doğrusal burkulmaya göre tasarımla karşılaştırma |
| RB1–RB5 | Ağın değil ortamın ve parçanın kendisi için sınırlar: bant boşluğu, doğal frekans, banttaki en büyük tepki; kritik dalga vektöründe tasarım. [Araştırma hatlarının](../../research/README.md) temeli | WP11, WP02 | her sınır kapalı biçimle, daha ince ızgarayla ve bütün fazlarda aramayla; bulunan hiçbir değer sınırın dışında değil |

## Sprintlere eşleme

| Sprint | Dilimler |
|:---|:---|
| EK | DY1–DY3 |
| A | DY4–DY9 |
| B | DY10–DY13 |
| D (lineer dinamik tasarım) | DY9'un tasarım bölümü, DY14 |
| C | DY15, DY16 |
| (E'den önce) WP06 rotor bölümü | DY17 |
| F (doğrusal olmayan titreşim) | DY18 |
| E (yorulma) | DY19 |
| G (periyodik yapılar), H (Demonstrasyon D) | DY20 |
| (WP09) kusura duyarlı tasarım | DY21 |

## Yapılmayanlar

Programın 589 maddesinin 206'sı sıfırda duruyor ([matris](CURRENT_CAPABILITY_MATRIX.md)). Aşağıdaki sıra bir öneridir: önce bugünkü sonuçları en çok değiştirebilecek olan, sonra kapsamı genişleten.

| Konu | Paket | Bugünkü durum | İlk adım |
|:---|:---|:---|:---|
| **Ölçümle karşılaştırma** | WP13, WP15 | hiçbir titreşim, ömür ya da boşluk ölçümle karşılaştırılmadı | serbest plakanın darbe deneyi (Castro, Zenodo 10.5281/zenodo.7758683): tahmin 76,6; 110,5; 143,6; 195,1; 203,2; 335,4 Hz olarak **veriye bakmadan** kaydedildi ([ED1](EXPERIMENTAL_DATA_CATALOG.md)); veri bu ortamdan indirilemedi: **NOT VERIFIED** |
| Kusurlu kabuk ve artık gerilme (Demonstrasyon C) | WP09, WP17 | düzlem kemerde ve çerçevede var (DY21); ince kabuk katı elemanla çok düğüm ister; artık gerilme yok | `NonlinearShell` için aynı üçüncü ve dördüncü türevler; ölçülmüş bir kabuk biçimi |
| Demonstrasyon A (uydu yapısı) ve B (titreşime dayanıklı braket) | WP17 | parçaları ayrı ayrı var, bir arada değil | dayanım, ilk frekans, üç eksende rastgele titreşim ve ömür aynı çalışmada |
| Bileşen mod sentezi (Craig–Bampton, Guyan) | WP14 | indirgenmiş yanıt var, alt yapı yok | sayılmış modlarla kesme hatasının sınırı |
| Özdeğer çözücülerinin karşılaştırması, büyük problemler | WP01, WP14 (DY7) | en çok birkaç on bin bilinmeyen; 100 000 ile 1 000 000 arası ölçülmedi | aynı doğrulukta LOBPCG, Jacobi–Davidson ve mevcut çözücü |
| Çatlak ilerlemesi (karışık mod, eşik, sıra etkisi) | WP08 | J integrali, yapışkan bölge ve faz alanı var; Paris yalnız sabit genlik | etkileşim integrali ve NASGRO biçimi |
| Doğrusal olmayan dinamik tasarım, enerji–momentum integratörü, temasla titreşim | WP04 | az biçimli modelde çözümleme var, tasarım yanıtı yok | harmonik dengenin eşleniği |
| Kompozit yorulması; hasarlı laminatın titreşimi; katı-kabuk elemanlar | WP07, WP10 | durağan hasar var | tabaka S–N verisi olmadan yalnız yöntem doğrulanabilir |
| Model güncelleme, algılayıcı yerleşimi | WP16 | parametre tanıma var, modal veriyle değil | Uncertis deposundaki Bayesçi güncellemeyle ortak arayüz |
| Aeroelastisite, akışkanla bağlaşık titreşim | WP06 | yok | iki serbestlik dereceli kanat kesiti; program da küçük modelle fizibilite istiyor |

## Kural

Bir dilim ancak şu üçüyle biter: ilk koşudan önce yazılmış sınırlar, ölçülmüş sonuç, güncellenmiş yetenek matrisi. Sınırı tutmayan sonuç kalır ve öyle yazılır.
