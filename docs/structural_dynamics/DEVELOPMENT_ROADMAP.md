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

## Kural

Bir dilim ancak şu üçüyle biter: ilk koşudan önce yazılmış sınırlar, ölçülmüş sonuç, güncellenmiş yetenek matrisi. Sınırı tutmayan sonuç kalır ve öyle yazılır.
