# Sprint raporu: Sprint C (DY15, DY16), zaman alanı ve uçuş ortamı

Tarih: 2026-12-25. Ayrıntı: `docs/foundations/prereg/DY15…DY16`, standartlar: [ENVIRONMENT_STANDARDS.md](../ENVIRONMENT_STANDARDS.md).

**1. Yeni problemler:** genel ağ ve kabukta geçici yanıt (Newmark, HHT, genelleştirilmiş-α, merkezi fark), gevşeyen malzemeler zaman alanında, adım denetimi; birden çok eksende aynı anda ve birbirine bağlı rastgele titreşim, ayrı hareket eden mesnetler; von Mises gerilmesinin bir düzeyi aşma hızı; yükselip alçalan gürültü; darbe dizilerinin Gauss'tan sapması; CQC.

**2. Artan güvenilirlik:** genelleştirilmiş-α'nın ivmesi t_n'de okunduğunda birinci mertebeydi (%5,3); taşındıktan sonra %0,57 ve ikinci mertebe. Spektrum matrisi öge öge okunduğunda 50 rastgele tablonun 50'si var olamayan bir süreç veriyordu; yeni sınıf bunu kurarken önlüyor, imkânsız tabloyu frekansıyla reddediyor.

**3. Matematiksel katkı:** doğrusal geçici yanıtta dışarıda bırakılan modlar için toplam değişime dayanan sınır; von Mises aşım hızının küre üzerinde integral olarak yazılması (Rice–Belyaev formülünün özel hâli), fazlı bileşenlerle birlikte.

**4. Üretime giren:** `solvers/time_schemes`, `fem/transient`, `core/cross_spectra`, `core/stress_peaks`, `core/irregular_noise`, `fem/multi_axis_random`, `multi_axis_random` adımı.

**5. Referans hatası:** çubukta dalga 1,9e-15; enerji 7,7e-15; ODE çözücüyle mertebe 1,999; Lyapunov 6,2e-9 ve 1,1e-7; doğrudan çözüm 6,2e-14; 400 000 adımlık zaman benzetiminde kovaryans 1,1 standart hata, aşım sayıları 1,1 standart hata içinde.

**6. Başarısız testler:** 19 kontrolün 6'sı ilk koşuda. Kusurlar: ivme mertebesi (DY15), frekans–matris çiftlerinin tanınmaması (DY16). **Tutmayan sınır:** kendi adımını seçen integrasyonda %1,1 (istenen %0,5): tolerans adım başınadır, hatalar toplanır.

**7. Deneyle doğrulanan:** yok.

**8. Performans (aynı doğrulukta):** adım seçimi 533 adımda %1,1; eşit 533 adımda %23,6.

**9. Bulunan hatalar:** mevcut kodda yok. Mevcut `random_vibration` adımının "3 sigma" çarpanı bir yanlış değil ama en büyük değer de değil: örnek plakada 60 s'de yarı olasılıkla aşılmayan gerilme rms'in 4,9, 120 s'de 5,1 katı.

**10. Makale potansiyeli:** en büyük von Mises gerilmesinin kesin aşım hızıyla verilmesi; literatürde benzerleri var, karşılaştırılmadan yenilik iddiası yok.

**11. Gösterilmeyen:** doğrusal olmayan geçici yanıt; dar bantta kümelenen aşımlar için düzeltme; ivme için geçici kesme sınırı; ölçülmüş uçuş verisi.

**12. Sonraki kritik iş:** genliğe bağlı titreşim (WP04 4.2) ve yorulma (WP10).
