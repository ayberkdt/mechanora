# Kaynaklara erişim durumu

Tarih: 2026-12-24. Kayıt sayısı: 141 literatür ve veri kaynağı, 26 yazılım. Makinece okunur hâli `source_registry.json`.

**En önemli satır:** tam metni baştan sona okunmuş kaynak sayısı 0. Bu turda en çok 20 web çağrısı kullanıldı; yayıncı sayfalarının çoğu abonelik ister. Bu yüzden paketteki denklemler kaynak alıntısı değil, etiketli bilgidir: [T] burada türetildi, [R] depoda sınandı, [G] uygulamadan önce kaynağından doğrulanacak.

## Erişim düzeyleri

| Kod | Anlamı | Kayıt |
|---|---|---:|
| `full_text` | tam metin | 0 |
| `partial` | kısmen, otomatik okuyucuyla | 3 |
| `search_excerpt` | arama özeti | 53 |
| `metadata_only` | yalnız künye | 59 |
| `cited_in_repo` | depo kaydı (burada açılmadı) | 26 |

- `metadata_only`: künye, açık kaynak çözücülerin `.bib` dosyalarından alındı (MOOSE, deal.II, FEBio, TFEL, PhaseFieldX, raccoon, PETSc, comet-fenicsx). Yayının kendisi açılmadı.
- `search_excerpt`: arama sonucunda yalnız başlık ve özet satırları görüldü. Bunlara dayanan cümleler metinde [A] taşır.
- `cited_in_repo`: toporlogy'nin `references` kaydı. Depo bazılarını okumuş olabilir; bu pakette yeniden açılmadı.

## Kayıttaki dört içerik alanı

Varsayım, algoritma, uygun benchmark ve bilinen sınır alanları 3 kayıtta kaynağın kendisinden alındı. 84 kayıtta yöntem hakkındaki genel bilgi yazılı ve `[G]` ile başlıyor; kaynakta doğrulanmadan kullanılmaz. Kalan 54 kayıtta alanlar `NOT READ`: açılmamış bir yazının içeriği hakkında bir şey söylenmiyor.

## Kısmen okunanlar

- **Camanho ve diğerleri 2007** ([adres](https://ntrs.nasa.gov/citations/20070035071)): NTRS el yazması otomatik okuyucuyla açıldı: tablo 1–8, model varsayımları; tablo hataları yeniden hesaplanıp tutarlı bulundu. Bilinen sınır: 8 ve 10 mm'de +%10,5 ve +%8,5 sapma; delaminasyon modellenmiyor.
- **Kamarei ve diğerleri 2026** ([10.1016/j.cma.2025.118449](https://doi.org/10.1016/j.cma.2025.118449)): Yazar kopyası otomatik okuyucuyla açıldı (102 261 karakterin 100 000'i): dokuz problem, malzeme sabitleri, AT1 sonuçları. Bilinen sınır: AT1 yalnız uzunluk parametresi ayarlanınca tek eksende uyuyor; iki eksen, burulma, zımba ve poker çipinde kalıyor (yazarların bulgusu).
- **Yazarı görülmedi, 2026** ([adres](https://arxiv.org/abs/2607.22833)): HTML sürümü otomatik okuyucuyla açıldı: model, sabitler, problemler, sonuç sayıları. Bilinen sınır: Otomatik özette analitik, sonlu fark, başka kod ya da deney karşılaştırması görülmedi; elle doğrulanmalı.

Üçü de otomatik okuyucuyla açıldı ve makine özeti alındı. Sayıları bir karşılaştırmada kullanmadan önce asıl tablo gözle kontrol edilmeli.

## Uygulamadan önce tam metni okunacaklar

| İş | Kaynak | Neden |
|---|---|---|
| WP01-T1 | Miehe ve diğerleri 2002 | Logaritmik gerinim köprüsünün (WP01-T1) kaynağı; denklemler P03'te bağımsız türetildi. |
| WP03-T3 | Camanho ve diğerleri 2007 | İlk deneysel doğrulama seti: beş delik çapı, bütün girdiler aynı yazıda (P13). |
| WP03-T4 | Camanho ve Dávila 2002 | Değişken mod oranlı yumuşama (WP03-T4). |
| WP04-T2 | Kumar ve diğerleri 2020 | Dayanım yüzeyli model (WP04-T2). |
| WP11-T3 | de Souza Neto ve diğerleri 1996 | F-bar elemanının kaynağı (WP11-T3); denklem okunmadan uygulanmaz. |
| WP02-T3 | Chaboche 1989 | Statik toparlanma ve hız terimleri (WP02-T3). |
| WP05-T1 | Kalidindi ve diğerleri 1992 | Pekleşme yasası ve doku benchmark'ı (WP05-T1). |
| WP04-T1 | Kamarei ve diğerleri 2026 | WP04-T1 ve T2'nin sınama dizisi. |
| WP12-T4 | Chung ve Hulbert 1993 | WP12-T4. |
| WP08-T1 | Shamsaei ve diğerleri 2011 | Kritik düzlem ölçütlerini ayıran gerinim yolları. |

## Künyesi eksik kayıtlar

32 kayıtta yazar ya da başlık tam görülmedi. Makaleye alınmadan önce tamamlanmalı:

`peng_2026`, `smo_notched_2025`, `fiber_path_review_2025`, `hageman_2026`, `jia_2025_comparative`, `crax_2026`, `memory_aware_2026`, `aam_stiffness_strength_2026`, `adaptive_to_pf_2024`, `jaxfem_aniso_2026`, `llnl_cp_sensitivity_2026`, `eheim_2025`, `maw_ecm_2026`, `hyperreduction_review_2025`, `yield_buckling_multiscale_2025`, `extremal_yield_buckling_2022`, `multiscale_buckling_2023`, `lattice_stress_2025`, `multimaterial_plastic_to_2025`, `metamaterial_fatigue_2026`, `tmf_dcto_2025`, `creep_to_2026`, `koiter_to_2026`, `ambench_matto_summary`, `specimen_design_to_2026`, `oed_history_2026`, `white_voronin_2019`, `single_precision_to_2026`, `gradient_free_fracture_2024`, `ductile_gtn_to`, `delft_fracture_resistance`, `nasa_std5001b`.

DOI ya da kalıcı adresi bulunmayan 29 kayıt var; bibliyografik bilgi .bib kaynağındaki kadardır:

`simo_hughes_2006`, `armstrong_frederick_1966`, `gurson_1977`, `tvergaard_needleman_1984`, `dvorkin_bathe_1984`, `camanho_davila_2002`, `benzeggagh_kenane_1996`, `bourdin_francfort_marigo_2000`, `larsen_2024`, `peerlings_2001`, `ortiz_pandolfi_1999`, `asaro_1983`, `kalidindi_1992`, `roters_2010`, `shamsaei_fatemi_socie_2011`, `alart_curnier_1991`, `wriggers_2006`, `simo_rifai_1990`, `zienkiewicz_zhu_1992`, `becker_rannacher_2001`, `bruggi_verani_2011`, `simo_tarnow_1992`, `griewank_walther_2000`, `sigmund_2022`, `bazant_vorel_2014`, `freed_2014`, `de_souza_neto_1996`, `forest_2009`, `demmel_1999`.

## Lisans notları

- MMPDS ve CMH-17 ticari yayındır; hiçbir tablosu bu pakete alınmadı.
- NTRS'teki el yazması ve NASA standartları kamuya açık. NCAMP raporları "Distribution Statement A" taşıyor; dosyalar indirilmedi.
- AM-Bench verileri NIST açık lisansıyla yayımlanıyor; dosyalar indirilmedi, yalnız açıklama sayfaları görüldü.
- Duke deposundaki kırılma verisinin lisansı okunmadı; indirmeden önce okunacak.
- GPL ve AGPL yazılımlar (DAMASK, CalculiX, topoptlab, JAX-FEM) yalnız ayrı süreçte çalıştırılır; kodları alınmaz.
