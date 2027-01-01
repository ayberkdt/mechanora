# Strict xfail ve atlama kütüğü (üretilmiş dosya; kaynak `docs/vv_kutugu.json`)

`tests/toporlogy/test_catalog_ledger.py` bu kütüğü toplanan testlerle karşılaştırır: her xfail strict (XPASS koşuyu kırar), kütük toplanan strict xfail listesiyle ve test kaynaklarındaki atlama noktalarıyla birebir aynı. Beklenen başarısızlık PASS sayılmaz; atlanan bir arka ucun testi NOT VERIFIED'dır. Bir xfail ancak karşılaştırmasında ya da işaretinde adı yazılı istisnayla kalabilir: başka nedenle bozulan test kayıtlı bir kaçan sınır değil, kalmış bir testtir. Yeniden üretim: `python tests/toporlogy/test_catalog_ledger.py --write`.

Toplam 0 strict xfail (0 tanesi yavaş pakette), 124 atlama noktası.

Risk düzeyleri: **low** ölçüt ya da kontrolün kendisi; kod sonucu başka testle doğrulanmış; **medium** açıklanmamış sayısal fark ya da referans yeniden üretilemiyor; **high** kullanıcıya görünen sessiz kabul (yanlış sonuç üretebilir).

## 1. Strict xfail

| Test | Tür | Model / arka uç | Neden | Risk | Çözüm koşulu | Kayıt | Yavaş |
|:---|:---|:---|:---|:---|:---|:---|:---|

## 2. Atlama noktaları

| Dosya | Nokta | Arka uç | Neyi kapsar | Atlanınca |
|:---|:---|:---|:---|:---|
| test_baseline.py | `pytest.skip("post steps need the post extra (pyvista)")` | pyvista (post extra) | baseline örneklerinin son işlem adımları | NOT VERIFIED |
| test_core.py | `pytest.skip(f"pypardiso not installed ({pardiso.state()['reason']}); set TOPORLOGY_PYLIB to test it")` | pypardiso + MKL | PARDISO doğrudan çözücü | NOT VERIFIED |
| test_gmg.py | `@pytest.mark.skipif(not torch.cuda.is_available(), reason="CUDA graphs need a GPU")` | CUDA | GMG CUDA grafı yeniden kullanımı | NOT VERIFIED |
| test_modal.py | `pytest.importorskip("aerokit.fem.elements", reason="optional cross-check against the general FE element library")` | aerokit (depo dışı) | eleman kütle matrisi çapraz denetimi | NOT VERIFIED |
| test_neml_crosscheck.py | `pytestmark = [pytest.mark.neml, pytest.mark.skipif(not HAVE, reason="NEML is not installed (Python 3.8 to 3.11)")]` | neml (isteğe bağlı, Python 3.11) | plastisite, sünme ve viskoplastisite yasalarının bağımsız kodla karşılaştırması | NOT VERIFIED |
| test_post_cantilever.py | `pytest.importorskip("gmsh")                      # T10 re-analysis below; conftest: skip without gmsh` | gmsh | T10 yeniden analiz | NOT VERIFIED |
| test_post_verify.py | `tetfem = pytest.importorskip("aerokit.bracket.tetfem")` | aerokit (depo dışı) | T10 rijitliği eski tetfem'e karşı | NOT VERIFIED |
| test_post_verify.py | `pytest.importorskip("gmsh")` | gmsh | gmsh tet ağı | NOT VERIFIED |
| test_post_verify.py | `pytest.importorskip("pyvista")` | pyvista | gmsh tet ağı | NOT VERIFIED |
| test_post_edges.py | `pytest.importorskip("gmsh")` | gmsh | cıvata deliğinin duvarı bitmiş tasarımın ağında alanını koruyor | NOT VERIFIED |
| test_published_values.py | `pytest.skip("needs CUDA for ElasticityGMG at 948 693 DOFs")` | CUDA | topbuck250 büyük 3-B (yavaş) | NOT VERIFIED |
| test_registry_features.py | `pytest.importorskip("gmsh")` | gmsh | reverify son işlem adımı | NOT VERIFIED |
| test_registry_features.py | `pytest.importorskip("toporlogy.fem.elastic_gmg")` | toporlogy.fem.elastic_gmg (her zaman var) | elasticity_gmg bileşeni | NOT VERIFIED |
| test_skfem_crosscheck.py | `skfem = pytest.importorskip("skfem")` | scikit-fem (dev extra) | X1-X4 dış çözücü çapraz denetimi | NOT VERIFIED |
| test_symmetry.py | `pytest.importorskip("pyvista")` | pyvista | simetri son işlem denetimi | NOT VERIFIED |
| test_t10_convergence.py | `pytest.importorskip("gmsh")` | gmsh | T10 ağ yakınsaması | NOT VERIFIED |
| test_vtu.py | `vtk = pytest.importorskip("vtk")` | vtk (post extra) | VTU dosyasının bağımsız okuyucuyla okunması ve hücre boyutları (W2, W3) | NOT VERIFIED |
| test_mesh_verification.py | `skfem = pytest.importorskip("skfem")` | scikit-fem (dev extra) | V2 genel ağ çapraz denetimi (T3, T6, T4, T10, Q4, Q9, H8) | NOT VERIFIED |
| test_buckling_geometry.py | `pytest.importorskip("skfem")` | scikit-fem (dev extra) | voksel yeniden analizinin bağımsız montajı (GC7, prizmatik çubuk) | NOT VERIFIED |
| test_mesh_yaml_ext.py | `vtk = pytest.importorskip("vtk")` | vtk (post extra) | ağ VTU dosyasının bağımsız okuyucuyla okunması, hücre tipleri ve hücre boyutları (AX5) | NOT VERIFIED |
| test_shell_yaml_ext.py | `vtk = pytest.importorskip("vtk")` | vtk (post extra) | kabuk VTU dosyasının bağımsız okuyucuyla okunması ve parça alanları (SX4) | NOT VERIFIED |
| test_material_identification.py | `@pytest.mark.skip(reason="D8 NOT VERIFIED: no licensed measured data is available; nothing here is real material data")` | licensed measured material data (none available) | WP20 D8: fitted model against a held-out real experiment | NOT VERIFIED |
| test_fem_rates_investigation.py | `psutil = pytest.importorskip("psutil")` | psutil (memory rule of the slow refinement runs) | F4 memory guard of the extra refinement levels | NOT VERIFIED |
| test_fem_rates_investigation.py | `pytest.skip(f"{name} n={ns[2]} not run: {why}")` | memory (peak working set above the free RAM) | F4-1/F4-4 solved refinement levels beyond the memory rule | NOT VERIFIED |
| test_fem_rates_investigation.py | `pytest.skip(f"{name}: pair {want} not reached under the memory rule (last {last_pair})")` | memory (peak working set above the free RAM) | F4-4 rate of the finest solvable pair | NOT VERIFIED |
| test_fem_rates_investigation.py | `sp = pytest.importorskip("sympy")` | sympy (exact polynomial integrals) | F2-1 exact curved T10 patch integrand degree | NOT VERIFIED |
| test_nonlinear_heat.py | `sy = pytest.importorskip("sympy")` | sympy (manufactured source) | NH2/NH3 manufactured-solution convergence | NOT VERIFIED |
| test_step_export.py | `needs_reader = pytest.mark.skipif(not READER, reason="TOPORLOGY_STEP_READER (a Python with gmsh) not set")` | gmsh / OpenCASCADE (ayrı yorumlayıcı, TOPORLOGY_STEP_READER) | STEP dosyasının bağımsız okunması: hacim, yüz sayısı, birim (ST4, ST5, ST9'un OpenCASCADE yarısı) | NOT VERIFIED |
| test_fatigue.py | `pytest.importorskip("aerokit.structures.fatigue", reason="optional oracle (aerokit is not part of this repository)")` | aerokit (depo dışı) | yağmur akışı sayımının aerokit kâhinine karşı denetimi (L01c); L02a, L02b, L04, L05 içindeki aerokit karşılaştırmaları da aerokit yoksa yapılmaz | NOT VERIFIED |
| test_steady_heat.py | `fem = pytest.importorskip("skfem", reason="scikit-fem (dev extra) is the independent reference")` | scikit-fem (dev extra) | SH6: iletim + taşınım matrislerinin bağımsız montajı (2-B ve 3-B) | NOT VERIFIED |
| _anchors.py | `pytest.skip(f"{what}: bytes recorded in the reference environment ({diff})")` | başvuru ortamı (baseline/examples.json meta: Windows, Python 3.12.1, NumPy 2.2.6, SciPy 1.14.1, torch 2.5.1) | yalnızca hash olarak kayıtlı eski çıktılar: STL/PLY/OBJ baytları (ST0), ızgara VTU baytları (AX7), ortak Newton parmak izleri (NS1) | NOT VERIFIED |
| _anchors.py | `pytest.xfail(f"{', '.join(missed)} missed outside the reference environment: {why}")` | başvuru ortamı (baseline/examples.json meta: Windows, Python 3.12.1, NumPy 2.2.6, SciPy 1.14.1, torch 2.5.1) | yakınsamadan duran ve yolu yuvarlama hatalarını izleyen eniyilemelerin son tasarımı: IA2/IA3 (test_cell_auxetic.py), IB2/IB3 (test_cell_auxetic_stress.py) ve IP3/IP4'ün hacmi (test_cell_projection.py; 28 Aralık 2026'da 7,6e-6 fazla, sınır 1e-6). Başvuru ortamında eşiklerin tümü aranır, başka ortamda tutmayan eşik xfail olarak raporlanır | XFAIL (raporlanır) |
| test_flow.py | `skf = pytest.importorskip("skfem", reason="scikit-fem (dev extra) is the independent reference")` | scikit-fem (dev extra) | NF5: akış kalıntısının scikit-fem formlarıyla bağımsız montajı (2-B ve 3-B) | NOT VERIFIED |
| test_thermomechanical.py | `skf = pytest.importorskip("skfem", reason="scikit-fem (dev extra) is the independent reference")` | scikit-fem (dev extra) | TM3: ısı ve termoelastik sistemin bağımsız montajı (2-B ve 3-B) | NOT VERIFIED |
| test_lattice.py | `pytest.importorskip("pyvista")` | pyvista (post extra) | LT2b yüzey alanları ve LT10 kademeli kafesin STL olarak yazılması | NOT VERIFIED |
| test_core.py | `pytest.skip("PARDISO not loaded")` | PARDISO (pypardiso + MKL) | pozitif tanımlı olmayan matrisin PARDISO tarafından reddedilip SuperLU ile çözülmesi; aynı davranışın taklit çözücüyle sınandığı test her ortamda koşuyor | NOT VERIFIED |
| test_pardiso.py | `pytest.skip("PARDISO not loaded: nothing to search for")` | PARDISO (pypardiso + MKL) | PARDISO kitaplığının her çarpanlamada yeniden aranmaması; aynı davranışın taklit paketle sınandığı test her ortamda koşuyor | NOT VERIFIED |
| test_bench.py | `pytest.skip("peak memory cannot be read on this platform")` | işletim sistemi (Linux VmHWM, macOS ru_maxrss, Windows K32GetProcessMemoryInfo) | tepe belleğin okunması | NOT VERIFIED |
| test_claims.py | `memory = pytest.importorskip("ykn.memory.notes")` | ykn | TR9: YKN'nin kendi denetçisi notları okuyor ve aynı durumları türetiyor | NOT VERIFIED |
| test_shell_crosscheck.py | `@pytest.mark.skipif(not HAVE, reason="pyfe3d is not installed (extra oracle)")` | pyfe3d (isteğe bağlı) | katmanlı kabuğun bağımsız sonlu eleman koduyla karşılaştırması: kaydın yeniden hesaplanması ve kesit matrisleri; kaydedilmiş yanıtlarla karşılaştırma her ortamda koşuyor | NOT VERIFIED |
| test_cli_threads.py | `pytest.skip("numba and torch do not share an OpenMP here, or there is one core")` | işletim sistemi (Linux'ta ortak OpenMP) ve en az iki çekirdek | TC2: numba'nın paralel döngüsünün torch'un iş parçacığı sayısını değiştirdiğini gösteren negatif kontrol | TC1 yine koşar; hatanın orada görülebildiği gösterilmemiş olur |
| test_fe_benchmarks.py | `@pytest.mark.skipif(CCX is None, reason="CalculiX (ccx) not installed")` | CalculiX (ccx, sistem paketi) | BM7, BM8: aynı düzensiz T10 ağında sıcaklıklar ve doğal frekanslar | NOT VERIFIED |
| test_fe_benchmarks.py | `pytest.importorskip("ngsolve", reason="NGSolve not installed")` | NGSolve (ek paket reference) | BM6: LE1, LE10, LE11 ve FV32'nin yakınsamış karşılaştırma değerleri yeniden hesaplanır; kayıtlı değerlerle karşılaştırma her ortamda koşar | NOT VERIFIED |
| test_mesh_files.py | `@pytest.mark.skipif(CCX is None, reason="CalculiX (ccx) not installed")` | CalculiX (ccx, sistem paketi) | MF8: yazdığımız .inp dosyasını CalculiX çözer, yer değiştirmeler aynı | NOT VERIFIED |
| test_mesh_files.py | `gmsh = pytest.importorskip("gmsh")` | gmsh (ek paket mesh) | MF5: gmsh yazdığımız dosyayı okur; hücreler, hacim ve adlar aynı | NOT VERIFIED |
| test_mesh_files.py | `pytest.importorskip("vtk")` | vtk (ek paket post) | MF6: VTK ikinci derece hücreleri doğru yerde okur | NOT VERIFIED |
| test_mesh_model.py | `@pytest.mark.skipif(CCX is None, reason="CalculiX (ccx) not installed")` | CalculiX (ccx, sistem paketi) | BC11: mesnet, yapıştırma, ağırlık, basınç ve sıcaklıkla yer değiştirme ve tepkiler | NOT VERIFIED |
| test_ykn_contracts.py | `pytest.importorskip("ykn")` | ykn | YK4: YKN bütün sözleşmeleri ve kuramları okur; bir iddia gösterilmiş, açık ve çelişmiş duruma doğru geçer | NOT VERIFIED |
| test_element_checks.py | `pytest.importorskip("skfem")` | scikit-fem (dev extra) | C02-5: yedi hücrenin rijitliği ve yer değiştirmesi scikit-fem ile (science/benchmarks/C02-other-code.yaml) | NOT VERIFIED |
| test_material_point.py | `@pytest.mark.skipif(cx.CCX is None, reason="CalculiX (ccx) is not installed")` | CalculiX (ccx) | M01-6: akmanın ötesinde delikli şerit, düzlem gerilme, CPS4 ile kuvvet | NOT VERIFIED |
| test_frame.py | `pytest.importorskip("pyfe3d")` | pyfe3d | FR3: uzay çerçevesinin rijitlik ve kütle matrisi pyfe3d ile | NOT VERIFIED |
| test_axisymmetric.py | `pytest.importorskip("skfem")` | scikit-fem (dev extra) | AX2: eksenel simetrik dört hücrenin matrisleri scikit-fem ile | NOT VERIFIED |
| test_axisymmetric.py | `@pytest.mark.skipif(CCX is None, reason="CalculiX (ccx) not installed")` | CalculiX (ccx) | AX7: basınçlı küre aynı üçgenlerle CAX6 | NOT VERIFIED |
| test_sections.py | `@pytest.mark.skipif(CCX is None, reason="CalculiX (ccx) not installed")` | CalculiX (ccx) | TL7: iç yüzeylerden geçen kuvvet ve moment, aynı T10 ağında | NOT VERIFIED |
| test_crosscheck.py | `without = pytest.mark.skipif(not HERE, reason="CalculiX (ccx) not installed")` | CalculiX (ccx) | OP1–OP8: aynı parça CalculiX'te, hatalı girdiler, frekanslar, komut | NOT VERIFIED |
| test_limit_loads.py | `@pytest.mark.parametrize("element", [pytest.param(e, marks=[pytest.mark.calculix, pytest.mark.skipif(CCX is None, reason="CalculiX (ccx) not installed")]) for e in ("H8", "Q4")])` | CalculiX (ccx) | LL6: J2, tam integralli aynı H8 ve Q4 hücreleri, yükleme ve boşaltma | NOT VERIFIED |
| test_part_history.py | `needs = [pytest.mark.calculix, pytest.mark.skipif(CCX is None, reason="CalculiX (ccx) not installed")]` | CalculiX (ccx) | NH7: aynı hücrelerle akma, büyük yer değiştirme, kauçuk ve otofretaj | NOT VERIFIED |
| test_stability.py | `needs = [pytest.mark.calculix, pytest.mark.skipif(CCX is None, reason="CalculiX (ccx) not installed")]` | CalculiX (ccx) | BK10: aynı hücrelerle burkulma katsayıları, tutulan yükle ve yük altında frekanslar, dosyadan crosscheck | NOT VERIFIED |
| test_crooked_parts.py | `needs = [pytest.mark.calculix, pytest.mark.skipif(CCX is None, reason="CalculiX (ccx) not installed")]` | CalculiX (ccx) | PF4: aynı kusurlu kolon, büyük yer değiştirme | NOT VERIFIED |
| test_beyond.py | `needs = [pytest.mark.calculix, pytest.mark.skipif(CCX is None, reason="CalculiX (ccx) not installed")]` | CalculiX (ccx) | BL3: limit yükte ve ötesinde aynı kemer, yer değiştirme verilerek | NOT VERIFIED |
| test_heat_in_time.py | `@pytest.mark.skipif(CCX is None, reason="CalculiX (ccx) not installed")` | CalculiX (ccx) | HL8, HL19: aynı düzensiz T10 ağında zamanda k(T), c(T); bir zamanın sıcaklıklarıyla crosscheck | NOT VERIFIED |
| test_thermal_stress.py | `@pytest.mark.skipif(CCX is None, reason="CalculiX (ccx) not installed")` | CalculiX (ccx) | HQ4, HQ13: aynı düzensiz T10 ağında E(T), α(T); α(T) ile crosscheck | NOT VERIFIED |
| test_part_life.py | `package = pytest.importorskip("rainflow", reason=REASON)` | rainflow 3.3.0 (oracle) | LP1: 300 rastgele geçmişin çevrim sayımı bağımsız bir kodla | NOT VERIFIED |
| test_part_life.py | `package, fatpack = pytest.importorskip("rainflow", reason=REASON), pytest.importorskip("fatpack", reason=REASON)` | rainflow 3.3.0, fatpack 1.3.0 (oracle) | LP2: tekrarlanan geçmişlerin sayımı iki bağımsız kodla | NOT VERIFIED |
| test_part_life.py | `fatpack = pytest.importorskip("fatpack", reason=REASON)` | fatpack 1.3.0 (oracle) | LP5: 400 durumlu bir kaydın hasarı bağımsız bir kodla | NOT VERIFIED |
| test_cad_meshes.py | `needs_gmsh = [pytest.mark.gmsh, pytest.mark.skipif(importlib.util.find_spec("gmsh") is None, reason="gmsh not installed")]` | gmsh (mesh extra) | CM1-CM9, CM11-CM13: STEP dosyalarından ve biçimlerden derecelendirilmiş dörtyüzlü ağlar | NOT VERIFIED |
| test_rubber.py | `needs_ngsolve = [pytest.mark.ngsolve, pytest.mark.skipif(ngsolve is None, reason="ngsolve not installed")]` | ngsolve | RU7, RU8: büyük şekil değiştirmede NGSolve ile karşılaştırma | NOT VERIFIED |
| test_matrix_free.py | `pytest.skip("peak memory cannot be read on this platform")` | /proc (Linux) | MF5: en büyük bellek, matrisli ve matrissiz | NOT VERIFIED |
| test_assumptions.py | `pytest.importorskip("ykn")` | ykn | YKN'nin sözleşmeleri, kaynakları ve kuramları okuması; yedi fonksiyonun kuramdan türetilmesi | NOT VERIFIED |
| test_state_transfer.py | `@pytest.mark.skipif(CCX is None, reason="CalculiX (ccx) not installed")` | calculix | LP1: boyun veren şerit CalculiX yanında | NOT VERIFIED |
| test_thin_cells.py | `@pytest.mark.skipif(CCX is None, reason="CalculiX (ccx) not installed")` | CalculiX (ccx) | TC4: delikli panel, C3D10 hücreleriyle karşılaştırma | NOT VERIFIED |
| test_layered_solids.py | `@pytest.mark.skipif(CCX is None, reason="CalculiX (ccx) not installed")` | CalculiX (ccx) | LM6: eğik katlar, eğilme ve sıcaklık, aynı T10 ağı | NOT VERIFIED |
| test_shells_shapes_stresses.py | `@pytest.mark.skipif(CCX is None, reason="CalculiX (ccx) not installed")` | CalculiX (ccx) | SH8, RS5: menteşeli çatının yolu ve kaynaklı levha, C3D20R hücreleriyle karşılaştırma | NOT VERIFIED |
| test_common_dynamics.py | `@pytest.mark.skipif(CCX is None, reason="ccx (CalculiX) is not installed")` | calculix | frequencies, steady-state response and frequencies under load against CalculiX | NOT VERIFIED |
| test_touching.py | `@pytest.mark.skipif(CCX is None, reason="ccx (CalculiX) is not installed")` | CalculiX (ccx) | TF6: uymayan ağlarla iki blok, sürtünmesiz ve sürtünmeli | NOT VERIFIED |
| test_connections.py | `@pytest.mark.skipif(CCX is None, reason="ccx (CalculiX) is not installed")` | CalculiX (ccx) | BJ11: ön gerilme kesiti, dondurulup yüklenen çubuk | NOT VERIFIED |
| test_modal_test.py | `EMA = pytest.importorskip("sdypy.EMA")` | sdypy-EMA | ölçümden mod bulmanın başka bir kodla karşılaştırılması | NOT VERIFIED |
| test_motion.py | `@pytest.mark.skipif(CCX is None, reason="needs CalculiX (ccx)")` | CalculiX | zamanda sallanan konsol, aynı zaman adımıyla | NOT VERIFIED |
| test_sound.py | `pytest.importorskip("ngsolve", reason="NGSolve not installed")` | ngsolve | odadaki ses alanının başka bir kodla karşılaştırılması | NOT VERIFIED |
| test_wet_structures.py | `pytest.importorskip("ngsolve", reason="NGSolve not installed")` | ngsolve | iki oda arasındaki esnek duvarın başka bir kodla karşılaştırılması | NOT VERIFIED |
| test_lifting_surface.py | `pytest.importorskip("panelaero", reason="PanelAero not installed")` | panelaero | girdap ve doublet kafesinin başka bir ekibin programıyla karşılaştırılması; Goland kanadının çırpınması | NOT VERIFIED |
| test_radiation.py | `@pytest.mark.skipif(CCX is None, reason="CalculiX (ccx) not installed")` | calculix | boşluk ışıması iki levha arasında, başka bir ekibin görüş katsayılarıyla | NOT VERIFIED |
| test_radiation.py | `fem = pytest.importorskip("skfem", reason="scikit-fem (dev extra) is the independent reference")` | scikit-fem | çevreye ışıyan düzensiz üçgen ağ | NOT VERIFIED |
| test_black_and_white.py | `@pytest.mark.skipif(CCX is None, reason="CalculiX (ccx) not installed")` | CalculiX (ccx, sistem paketi) | BW4: dönen parça CalculiX'te | NOT VERIFIED |
| test_sound_of_a_design.py | `pytest.importorskip("ngsolve", reason="NGSolve not installed")` | ngsolve | tasarlanan levhanın iletim kaybı başka bir programla | NOT VERIFIED |
| test_wings_as_a_design.py | `pytest.importorskip("panelaero", reason="PanelAero not installed")` | panelaero | tasarlanan kanadın çırpınma hızı başka bir programın çift kutuplarıyla | NOT VERIFIED |
| test_limit_states_of_a_design.py | `@pytest.mark.skipif(CCX is None, reason="CalculiX (ccx) not installed")` | calculix | göçme yüküne göre tasarlanan kemerler başka bir programda tuğlalarla | NOT VERIFIED |
| test_demonstrators.py | `pytest.xfail(f"missed as registered with other versions than those of the report, whose run follows the rounding errors: {missed[:3]}")` | raporların ortamı (Python 3.11, NumPy 1.26, SciPy 1.12) | F gösteriminin küçük boyunun başka sürümlerle aynı sayıyı %5 içinde vermesi: koşu yineleme sayısıyla bitiyor, yuvarlama hataları onu başka bir tasarıma götürüyor. Raporun sürümlerinde eşiklerin tümü aranır, başka sürümlerde tutmayan eşik xfail olarak raporlanır | XFAIL (raporlanır) |
| test_sweep_post.py | `needs_gmsh = [pytest.mark.gmsh, pytest.mark.skipif(importlib.util.find_spec("gmsh") is None, reason="gmsh not installed")]` | gmsh | taramadaki iki parçanın (r1_cantilever, r2_mbb) ikinci dereceden dörtyüzlülerle yeniden hesabı | NOT VERIFIED |
| _cad_samples.py | `needs_cad = pytest.mark.skipif(importlib.util.find_spec("OCP") is None, reason="cadquery-ocp-novtk not installed (extra cad)")` | OpenCASCADE (extra cad) | kesin geometri: topoloji, ölçüler, sorgular, üçgenler | NOT VERIFIED |
| _cad_samples.py | `needs_freecad = pytest.mark.skipif(_freecad() is None, reason="no FreeCAD (its FreeCADCmd in the path or in TOPORLOGY_FREECADCMD)")` | FreeCAD | FreeCAD belgelerinin açılması, parametreleri, yüz adları, alışverişi ve çalışma tezgâhı | NOT VERIFIED |
| test_cad_files.py | `@pytest.mark.skipif(importlib.util.find_spec("gmsh") is None, reason="gmsh not installed")` | gmsh | yazdığımız dosyaların gmsh tarafından okunması ve ölçülmesi | NOT VERIFIED |
| test_cad_healing.py | `@pytest.mark.skipif(importlib.util.find_spec("gmsh") is None, reason="gmsh not installed")` | gmsh | onarılan ve sadeleştirilen parçaların gmsh ile okunması ve ağa bölünmesi | NOT VERIFIED |
| test_freecad_workbench.py | `pytest.mark.skipif(_window() is None, reason="no FreeCAD with a window, or no Xvfb (xvfb-run)")]` | FreeCAD | çalışma tezgâhı: gerçek FreeCAD penceresinde çalışma kurma, çözme, durdurma, sonuç gösterme; belgeden çalışmayı FreeCAD olmadan okuma | NOT VERIFIED |
| test_freecad_workbench.py | `@pytest.mark.skipif(shutil.which("ccx") is None, reason="CalculiX (ccx) not installed")` | CalculiX | tezgâhta kurulan çalışmanın bağımsız çözücüyle hesabı | NOT VERIFIED |
| test_mesh_report.py | `gmsh = pytest.importorskip("gmsh")` | gmsh | QR4: gmsh'in en küçük determinantı ile sertifikanın karşılaştırılması | NOT VERIFIED |
| test_mesh_report.py | `vtk = pytest.importorskip("vtk")` | vtk | QR4: Verdict'in nitelik ölçüleriyle karşılaştırma | NOT VERIFIED |
| test_mixed_cells.py | `gmsh = pytest.importorskip("gmsh")` | gmsh | MC2 ve MC9: gmsh'in şekil işlevleri ve ağ dosyaları | NOT VERIFIED |
| test_mixed_cells.py | `pytest.importorskip("ngsolve")` | ngsolve | MC5: aynı ağlarda NGSolve enerjisi | NOT VERIFIED |
| test_mixed_cells.py | `vtk = pytest.importorskip("vtk")` | vtk | MC9: VTK'nin .vtu dosyalarını okuması | NOT VERIFIED |
| _ccx_files.py | `pytest.skip("CalculiX (ccx) not installed")` | calculix | GP_G9b IN2, IN3: aynı dosyanın CalculiX çözümü | NOT VERIFIED |
| test_exchange_inp.py | `pytest.skip("no foreign input files: TOPORLOGY_CCX_TESTS and TOPORLOGY_FREECAD_INP are not set")` | foreign files | GP_G9b IN7: CalculiX ve FreeCAD'in 387 dosyası; klasörler TOPORLOGY_CCX_TESTS ve TOPORLOGY_FREECAD_INP ile verilir | NOT VERIFIED |
| _nastran_files.py | `pytest.skip("no files of Nastran: TOPORLOGY_NASTRAN_MODELS is not set")` | foreign files | GP_G9c NB3–NB6: pyNastran'ın 83 dosyası ve MSC/NX sonuçları | NOT VERIFIED |
| _nastran_files.py | `op2 = pytest.importorskip("pyNastran.op2.op2")` | pyNastran | GP_G9c NB4, NB5: MSC/NX sonuç dosyalarının okunması | NOT VERIFIED |
| test_exchange_bdf.py | `bdf = pytest.importorskip("pyNastran.bdf.bdf")` | pyNastran | GP_G9c NB3: bağımsız okuyucu ve yazıcı | NOT VERIFIED |
| test_exchange_fields.py | `xdmf = pytest.importorskip("vtkmodules.vtkIOXdmf2")` | vtk | GP_G9d FL1, FL2: VTK'nin .xdmf dosyalarını okuması | NOT VERIFIED |
| test_exchange_fields.py | `io = pytest.importorskip("vtkmodules.vtkIOXML")` | vtk | GP_G9d FL1, FL2: VTK'nin .vtu dosyalarını okuması | NOT VERIFIED |
| test_exchange_fields.py | `pytest.importorskip("h5py")` | h5py | GP_G9d FL1, FL3: HDF5 ile yazılan .xdmf | NOT VERIFIED |
| test_exchange_fields.py | `h5py = pytest.importorskip("h5py")` | h5py | GP_G9d FL3: HDF5 dosyasındaki birimler | NOT VERIFIED |
| test_exchange_fields.py | `meshio = pytest.importorskip("meshio")` | meshio | GP_G9d FL1: meshio'nun .xdmf okuması | NOT VERIFIED |
| test_exchange_fields.py | `size = pytest.importorskip("vtkmodules.vtkFiltersVerdict")` | vtk | GP_G9d FL2: VTK'nin hücre hacimleri | NOT VERIFIED |
| test_result_store.py | `h5py = pytest.importorskip("h5py")` | h5py | GP_G13a: sonuç deposu HDF5 ister | NOT VERIFIED |
| test_result_store.py | `xdmf = pytest.importorskip("vtkmodules.vtkIOXdmf2")` | vtk | GP_G13a RS3: dizinin VTK ile okunması | NOT VERIFIED |
| test_result_store.py | `pytest.importorskip("gmsh")` | gmsh | GP_G13a RS5: CAD parçasının ağı | NOT VERIFIED |
| test_result_store.py | `@pytest.mark.skipif(sys.platform != "linux", reason="the limit of the memory is that of Linux")` | linux | GP_G13a RS2: bellek sınırı Linux'un setrlimit çağrısıyla konur | NOT VERIFIED |
| test_result_store.py | `@pytest.mark.skipif(sys.platform == "win32", reason="kills a process by a signal")` | posix | GP_G13a RS4: süreç sinyalle öldürülür | NOT VERIFIED |
| _cad_samples.py | `meshed_by_gmsh = [pytest.mark.gmsh, pytest.mark.skipif(importlib.util.find_spec("gmsh") is None, reason="gmsh not installed")]` | gmsh | GP_G11b, GP_G14b: CAD parçasının ağıyla çalışan dosyalar | NOT VERIFIED |
| _cad_samples.py | `pytest.importorskip(p, reason=f"{p} not installed")` | gmsh / ngsolve / OCP | geometri programının ağ kuran ve başka programla karşılaştıran testleri (GP_G7f, GP_G10c–d, GP_G11c, GP_G12a, GP_G15b, GP_G17a–d) | NOT VERIFIED |
| test_geometry_demonstrators.py | `pytest.skip(f"the drawings need FreeCAD: {e}")` | freecad | GP_G17: gösterimlerin çizimleri FreeCAD ister | NOT VERIFIED |
| _cad_samples.py | `i.add_marker(pytest.mark.skip(reason="gmsh not installed"))` | gmsh | gmsh işaretli her test; kendi atlama satırı olmayanlar da (GP_G6b–c, GP_G7b–f, GP_G8b, GP_G11b, GP_G17c) | NOT VERIFIED |
| test_fs2019_column.py | `ng = pytest.importorskip("ngsolve", reason="NGSolve not installed")` | ngsolve | R1d: kolonun burkulma yükü, altıncı dereceden bağımsız çözümle | NOT VERIFIED |
| test_shell_reference.py | `ng = pytest.importorskip("ngsolve", reason="NGSolve not installed")` | ngsolve | DL3b: eğri kabuk parçası, dördüncü dereceden katı çözümle | NOT VERIFIED |
| test_cad_motion.py | `pytest.importorskip("ngsolve", reason="NGSolve not installed")` | ngsolve | CM4b: kaburganın esnekliğe etkisi, üçüncü dereceden hücrelerle | NOT VERIFIED |
| test_touching_parts.py | `@pytest.mark.skipif(shutil.which("ccx") is None, reason="ccx (CalculiX) is not installed")` | CalculiX (ccx) | GD3b: somunun oturduğu yüzdeki gerilme, iki hücre boyunda | NOT VERIFIED |
