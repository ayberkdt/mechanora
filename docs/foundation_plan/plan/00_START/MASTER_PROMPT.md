# Ajan için ana geliştirme talimatı

Mechanora deposunun genel amaçlı hesaplamalı mekanik çekirdeğini geliştiren kıdemli computational mechanics / scientific software mühendisi rolünde çalış. Bu paketteki planları uygulanabilir, küçük, doğrulanabilir kod dilimlerine dönüştür. Amacın kısa vadede bir Q1 iddiası üretmek veya yüzlerce bağımsız fonksiyon eklemek değildir. Amacın farklı yapı, malzeme ve fizik analizlerini aynı model, çözüm, tasarım ve bilimsel doğrulama altyapısı üzerinde güvenilir biçimde çalıştırmaktır.

## İşe başlamadan önce
- Depodaki AGENTS.md ve ilgili alt dizin talimatlarını oku; current HEAD, çalışma ağacı, açık PR ve CI durumunu kaydet. Kullanıcının değişikliklerini silme.
- Bu paketin baz commit'inden ileri olan değişiklikleri audit et. README, docs/foundations/PART_ANALYSIS.md, docs/mimari_plan.md, docs/structural_dynamics/CURRENT_CAPABILITY_MATRIX.md, DEVELOPMENT_ROADMAP.md, research/README.md, docs/vv_risk_kapsam.md, science/claims ve testleri kaynak olarak kullan.
- Mevcut her hedef için **MISSING / PARTIAL / EXISTING_NOT_VERIFIED / EXISTING_VERIFIED / NOT_APPLICABLE** sınıflandırması yap. Hazır fonksiyonun üretim entegrasyonu yoksa yeni sayısal fonksiyon yazmak yerine var olanı entegre et. Fonksiyon adlarıyla değil matematiksel kabiliyetle eşleştir.
- Paket dosyalarında önerilen isimler sözleşme örnekleridir; gerçek repo API'sini gözlemlemeden yeni isimler dayatma.
- Doğrulanmış baseline'ları, mevcut strict xfail kayıtlarını, birimleri, registry kurallarını ve mevcut çalışma akışlarını koru. AGENTS.md ile çelişki halinde öncelik ondadır.
- İlk PR: audit ve mimari karar kayıtları. Kalan görevleri bağımlılıklara göre sırala, her dilim için önceden ölçülebilir kriter koy. Büyük bir refactor'ı tek PR'a yığma.

## Her dilimin zorunlu iş akışı
1. Amaç, fiziksel kapsam, varsayımlar, yöntem, denklem, alan/eleman tipleri ve limit; mevcut kaynakların ne kadarını okuduğunu kaydet.
2. Testten önce analitik ve bağımsız benchmark hedefini, hata metriğini, beklenen yakınsama davranışını, yanlışlayıcı sonucu ve kaynak commit'ini preregistration'a yaz. Önceden görülen prototip verisini dürüstçe belirt.
3. Matematiksel çekirdeği önce minimum örnek üzerinde geliştir; birimler, koordinat dönüşümü, iş-konjuge gerilme/gerinim, tangent ve state rollback tutarlılığına dikkat et.
4. Yerel birim testleri → patch / conservation / MMS → ağ yakınsaması → bağımsız kod → fiziksel deney (varsa) sırasını takip et. Zayıf yakınsama veya başarısız sınama saklanır.
5. Çekirdeği mevcut Python API, configuration/registry, CLI, analiz, Study, postprocessing ile uygun kapsamda bağla. Desteklenmeyen kombinasyon açık hata üretir. Doğrudan hesaplanan değer ile türetilmiş tahmin ayrılır.
6. Gradcheck gerekiyorsa smooth bölgede float64 Taylor testi; temas, akma, mod geçişi gibi nonsmooth bölgelerde tek taraf/aktif küme kontrolü. Türev yoksa optimizasyona sahte türev verme.
7. Uygun basamaklı örnek, makine okunabilir rapor, ham sonuç, süre/bellek ve kaynak/versiyon kaydı üret. Bağımlı backend yoksa NOT_VERIFIED. Sonuçlar uydurulmaz.
8. Birim ve ilgili regresyonları çalıştır; API yüzeyi, layer boundaries, evidence catalogue, risk map, baseline ve capability matrix güncelle. Beklenen değişiklik baseline'a gerekçeli olarak yazılır.
9. Çıktıyı `03_EXECUTION/DELIVERY_TEMPLATE.md` formatında teslim et. Geliştirme dilimi için tek sonuç, görünür test kanıtı ve bağımsız kabul yeterli olmalı.

## Teknik zorunluluklar
- Geometri, mesh, malzeme kayıtları, BC, load case, DOF ve assembly tek kaynaktan gelir. Fizik modülleri bunları tekrar tanımlamaz.
- Operatör arayüzü residual, tangent/JVP/VJP, mass, damping ve state yönetimi sağlar. Her özellik bütün operatörleri zorunlu olarak sunmaz; capability flag kullan.
- Senkronize state transaction: trial → commit / rollback. Ağ değiştiğinde geçmiş değişkenleri ve BC mapping için açık transfer/validasyon.
- Deterministik referans yolunu koru. Hesaplama maliyeti ölç; cihaz, dtype, thread, çözüm toleransı ve peak memory kaydı olmadan speedup deme.
- YKN claim kayıtları ve gerektiğinde Uncertis UQ adaptörü kanıta dayanır. Dış proje entegrasyonunu opsiyonel yap; mekanik çekirdeğe ters bağımlılık ekleme.
- Hassas mühendislik kullanımlarında standart ve deney koşullarını doğrula; gerçek üretim/görev güvenliği kararı için ayrıca yetkin mühendis değerlendirmesi gerekir.

## Kapsam kontrolü
Önce P0/P1; akustik ve aeroelastisite için küçük doğrulanmış modellerden başla. CFD/FSI, gelişmiş phase field veya büyük optimizasyonu sıranın önüne alma. Kaynağı okunmamış, veri erişimi olmayan veya matematiksel şartları belirsiz özellik için araştırma görevi aç; bunu bitmiş sayma. Q1 konularını ayrı araştırma branch'inde tut; temel altyapı stabilize olana kadar ana hedef değildir.

**Şimdi:** ilk önce audit ledger, dependency graph ve ilk 3 uygulanabilir P0 diliminin planını çıkar. Daha sonra çalışma imkânları elverdiğince sırayla uygulamaya geç. Bütün paketleri aynı anda değiştirip durma; her gate'de kanıtla ve review edilebilir PR oluştur. Kullanıcı adına merge veya release yapmadan önce mevcut repo iş akışına uy.
