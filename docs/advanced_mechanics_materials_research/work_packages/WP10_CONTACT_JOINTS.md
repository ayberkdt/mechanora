# WP10 — Temas mekaniği ve yapısal bağlantılar

**Kanıt etiketleri.** [K] kaynak okundu, hangi bölümü olduğu yazılı · [R] depoda uygulanmış ve test edilmiş · [T] bu paketin prototipinde ölçüldü ya da burada türetildi · [G] genel bilgi; uygulamadan önce kaynağından doğrulanacak · [A] yalnız özet ya da arama sonucu görüldü. P01–P21 prototipleri `prototypes/`, iş kimlikleri `schemas/research_tasks.json` içindedir.

**Karar.** Temasta tek büyük eksik eşleşmeyen ağ. Onu dual mortar ile kapatıyoruz; ceza yöntemi, Nitsche ve sonlu kayma alınmıyor. Cıvata tarafında kod hazır, ama standart formüllerle FE'nin farkı hiç ölçülmedi; T3 bunu yapar. Temaslı tasarım P2'de: etkin küme değişince türev iki değerlidir.

## 1. Problemin tanımı

Braket, panel ve basınçlı kap birbirine cıvata, insert ve yapıştırıcıyla bağlanır. Yükün nereden geçtiğini temas belirler. Bugün temas yalnız düğümleri birebir eşleşen düz arayüzde çözülüyor; gerçek bir montajda iki parça ayrı ağlanır.

## 2. Depodaki karşılığı

| Kimlik | Yetenek | Sınıf | Kod, test, belge | Not |
|---|---|:---:|---|---|
| C110 | Düğümden düğüme temas, 2-B Coulomb sürtünmesi | 4 | `fem/mesh/contact.py:solve_contact`<br>`fem/mesh/contact.py:solve_friction`<br>+1<br>`test_contact.py`<br>+1<br>`prereg/ASM_Z13_contact.md`<br>+1 | Eşleşen düz arayüz, küçük yer değiştirme, doğrusal gövde. |
| C111 | Ön yüklü cıvata: rijitlik, ön yük aralığı, emniyet payları, desen | 3, 6 | `core/bolted_joint.py:BoltedJoint`<br>`core/bolted_joint.py:bolt_margins`<br>+1<br>`test_bolted_joint.py`<br>`prereg/TMD_T7_bolted_joint.md` | NASA-STD-5020B Bölüm 4.4'e kadar okundu; diş sıyrılması, levye etkisi ve yorulma yok. |
| C112 | Eşleşmeyen ağda temas, sonlu kayma, 3-B sürtünme, temaslı tasarım | 7 | — | — |

Sınıflar: 1 uygulanmış ve doğrulanmış; 2 uygulanmış, doğrulaması eksik; 3 yalnız malzeme noktası ya da bölge hesabı; 4 sonlu eleman analizi var, optimizasyon bağı yok; 5 optimizasyonda var, kapsamı sınırlı; 6 deneysel ya da endüstriyel doğrulama yok; 7 yok. Bütün referanslar `02_CURRENT_CAPABILITY_MATRIX.md` içinde.

Denetim sonucu [R]:

- `solve_contact`: sürtünmesiz, küçük yer değiştirme, etkin küme; tümleyicilik tam sağlanıyor.
- `solve_friction`: 2-B Coulomb, artımlı.
- `bolted_joint`: rijitlik (frustum), ön yük aralığı, akma, kopma, ayrılma, birleşik yük, kayma payı, desen dağılımı. NASA-STD-5020B Bölüm 4.4'e kadar okunmuş; kayma payı depoda türetilmiş, standardın A.10 eki okunmamış.
- Yok: diş sıyrılması, levye etkisi (prying), ezilme, net kesit, pull-through, bağlantı yorulması, yapıştırıcı.

**Standardın durumu** (24 Aralık 2026): NASA-STD-5020, sürüm B, değişiklik 0, etkin [A]. Kapsamı, NASA uzay uçuş donanımındaki dişli bağlantıların tasarım ve analiz gerekleridir; B sürümü 6 Ağustos 2021'de onaylandı, 114 sayfa. standards.nasa.gov'daki bir dosya adı 5 Ocak 2025'te yeniden doğrulandığını gösteriyor. Perçin, kaynak ve yapıştırma kapsamda değildir. Standart bir gerek listesidir; FE çözümünün yerine geçen doğrulama değildir ve öyle sunulmaz.

## 3. Eksik olan yetenek

1. Eşleşmeyen ağda yüzey–yüzey temas.
2. 3-B Coulomb sürtünmesi.
3. Ön yüklü cıvatanın FE modeli ve standart formülle fark raporu.
4. Yapıştırıcı: kohezif arayüz var, malzeme kartı yok.
5. Temaslı tasarım için geçerli türev.

## 4. Matematiksel temel

$$g_n\ge0,\quad p_n\ge0,\quad g_np_n=0;\qquad \lVert t_t\rVert\le\mu p_n,\ \ \dot g_t=\dot\gamma\,\frac{t_t}{\lVert t_t\rVert},\ \ \dot\gamma\big(\lVert t_t\rVert-\mu p_n\big)=0$$

**Mortar bağ.** Zayıf boşluk $\tilde g_j=\int_{\Gamma}\Phi_j\,(x^{(2)}-x^{(1)})\cdot n\,d\Gamma$. Dual taban $\int\Phi_jN_k=\delta_{jk}\int N_k$ olduğundan bağ matrisi köşegenleşir ve çarpanlar yerel elenir. Kazancı: doğrusal sistem pozitif tanımlı kalır, mevcut Cholesky kullanılır.

**Etkin küme, yarı düzgün Newton:** $C_j=\tilde\lambda_j-\max(0,\tilde\lambda_j-c\,\tilde g_j)=0$. $c$ yalnız yakınsama hızını etkiler, çözümü değil. Ceza parametresinden farkı budur.

**Cıvata.** Dış yükün cıvataya düşen payı $\Delta P_b=n\phi P$, $\phi=k_b/(k_b+k_c)$; ayrılma $P_{sep}=P_i/(1-n\phi)$ [R]. $n$, yükün kavrama boyunca nerede girdiğidir. Formülde varsayılır, FE'de ölçülür.

**Denetimler:** kuvvet dengesi $\sum p_nA=F$, en büyük boşluk ihlali, en küçük basınç, $\sum|g_np_n|$, sürtünme işi ≥ 0. Enerji dengesi: sürtünmesiz temasta temas kuvvetinin işi sıfırdır ($p_n\dot g_n=0$); sürtünmede dış iş − elastik enerji − $\sum\lVert t_t\rVert\,|\Delta g_t|$ sıfıra gitmelidir. Hepsi sonuç nesnesinde.

## 5. Literatür araştırması

| Kaynak | Başlık | Erişim | Bu pakete katkısı | Bağlantı |
|---|---|---|---|---|
| Alart ve Curnier 1991 | A mixed formulation for frictional contact problems prone to Newton like solution methods | yalnız künye | Etkin küme ile Newton'un birleşik biçimi. | — |
| Yang ve diğerleri 2005 | Two dimensional mortar contact methods for large deformation frictional sliding | yalnız künye | Mortar temas (WP10-T1). | [10.1002/nme.1222](https://doi.org/10.1002/nme.1222) |
| Wriggers 2006 | Computational contact mechanics | yalnız künye | Yama testi ve Hertz karşılaştırmaları. | — |
| Frederiksen ve diğerleri 2025 | Improved third medium formulation for 3D topology optimization with contact | yalnız künye | Temaslı tasarımda etkin küme yerine üçüncü ortam. | [10.1016/j.cma.2024.117595](https://doi.org/10.1016/j.cma.2024.117595) |
| NASA 2021 | Requirements for Threaded Fastening Systems in Spaceflight Hardware | depo kaydı (burada açılmadı) | Depoda Bölüm 4.4'e kadar okunmuş. 24 Aralık 2026'da standards.nasa.gov'da sürüm B, değişiklik 0, etkin. | [adres](https://standards.nasa.gov/standard/nasa/nasa-std-5020) |

Erişim: yalnız künye — 4; depo kaydı (burada açılmadı) — 1. Hiçbir kaynağın tam metni baştan sona okunmadı; denklemler etiketleriyle verilmiştir.

## 6. Alternatif yöntemlerin karşılaştırması

| Yöntem | Yama testi | Parametre | Sistem | Karar |
|---|---|---|---|---|
| Düğüm–düğüm | geçer, yalnız eşleşen ağ | yok | SPD | var |
| Düğüm–yüzey | geçmez | — | — | alınmaz |
| Ceza | yaklaşık | ε: rijitlik ve koşul sayısı | SPD, kötü koşullu | alınmaz |
| Lagrange çarpanı (standart mortar) | geçer | yok | eyer noktası | dual varken gereksiz |
| **Dual mortar + etkin küme** | geçer | c (sonucu değiştirmez) | SPD | **seçildi** |
| Artırılmış Lagrange | geçer | ε, dış döngü | SPD | sürtünmede yedek |
| Nitsche | geçer | γ, eleman boyuna bağlı | simetrik değil | alınmaz; doğrusal olmayan malzemede akı teğeti ister |
| Üçüncü ortam | — | ortam rijitliği | düzgün | yalnız tasarımda (T4) |

Düzenlileştirilmiş Coulomb yasası da alınmaz: yapışma bölgesinde sahte kayma üretir. Öz temas, yapışmalı temas ve sonlu kayma, talep eden bir demonstratör olmadığı için alınmıyor.

**Temaslı tasarım problemleri**

| Problem | Formülasyon | Karar |
|---|---|---|
| Temaslı esnek mekanizma | üçüncü ortam | T4 |
| Temas basıncının tasarımı | basınç alanının p-normu | T4'ün ikinci yanıtı |
| Çok parçalı montaj, yük aktarımı | parçalar ayrı ağ, mortar bağ; cıvata kuvveti yanıt | T1 ve T3'ten sonra |
| Temas kaynaklı gerilme kısıtı | kenarda tekil; dışlanan bölge ya da ortalama | WP11-T2 |
| Cıvata yeri ve sayısı | yer sürekli, sayı ayrık | tarama; tasarım değişkeni değil |
| Boşluğa bağlı rijitlik | başlangıç boşluğu parametre | kapanmada kırık (P09); etiketle |

## 7. Önerilen algoritma

1. Temas arama: kapsayan kutular + KD-ağacı; küçük kaymada bir kez.
2. Parça bölütleme (segmentation): 2-B'de aralık kesişimi, 3-B'de poligon kırpma ve üçgenleme.
3. Dual taban ve mortar matrisleri D (köşegen), M.
4. Etkin küme döngüsü; küme tekrarlıyorsa en kötü tek düğüm değiştirilir ve döngü raporlanır.
5. **Cıvata:** ön yük, gövdeyi kesen yüzeyde verilen kuvvet (pretension section); sonra kesit kilitlenir, dış yük uygulanır.

## 8. Pseudocode

```text
mortar_contact(problem, slave, master, loads):
    pairs ← search(slave, master);  D, M ← segment_integration(pairs)
    P ← D⁻¹ M;  A ← {j : gap_j ≤ 0}
    repeat
        eliminate slave normal dofs of A:  u_s·n = P u_m·n − g0
        solve K̂ û = f̂  (SPD);  λ ← D⁻¹ (f − K u)_s
        A_new ← {j ∈ A : λ_j > 0} ∪ {j ∉ A : g_j < 0}
        if A_new = A: return u, λ, checks
        if A_new seen before: change the single worst entry; count += 1
    until limit → raise ContactNotConverged (last sets attached)
```

## 9. Modül ve API taslağı

```python
# fem/mesh/mortar.py (yeni)
def mortar_operator(slave: FacetSet, master: FacetSet, dim: int) -> MortarOperator: ...    # D, M, normals, g0
# fem/mesh/contact.py (genişletme)
def solve_contact(problem, f, bc, pairs: NodePairs | MortarOperator, ...) -> ContactResult: ...
# fem/mesh/pretension.py (yeni)
class PretensionSection: ...
def compare_with_standard(joint: BoltedJoint, fe: ContactResult) -> JointComparison: ...   # φ, n, P_sep, fark
```

## 10. Veri tipleri

`MortarOperator`: D (ns,), M seyrek (ns, nm), normaller (ns, d), başlangıç boşluğu (ns,). `ContactResult` bugünkü alanlarıyla kalır; `cycles` (küme tekrar sayısı) eklenir.

## 11. Differentiability

P09 [T]: boşluk kapanırken kompliyansın kuvvete göre türevi soldan −2,5e-7, sağdan −5,0e-7. Kapanma noktasında iki tek yanlı türev var, tek türev yok. Kurallar:

- Etkin küme sabitken türev düzgündür; adjoint, elenmiş sistemin adjointidir.
- Küme sınırında (|λ| ve |g| ikisi de toleransın altında) düğüm sayısı raporlanır; sıfır değilse türev "tek yanlı" etiketi alır (WP15-T4).
- Tasarımda düzgün yol: üçüncü ortam. Bedeli, boşlukta yapay rijitlik; büyüklüğü ayrıca ölçülür.
- Kayma–yapışma geçişi aynı kırığı teğet yönde üretir ve yola bağlıdır; adjoint geçmiş ister (WP15-T1).

## 12. Sayısal riskler

- Kenar düğümlerinde dual taban negatif olabilir; ikinci mertebe yüzeyde taban dönüşümü gerekir. İlk sürüm yalnız doğrusal yüzey.
- Slave yüz daha kaba seçilirse iç içe geçme görünür; seçim kuralı yazılır ve iki yönlü sınanır.
- Sürtünmede artım yönü: yük adımı yarıya indiğinde kayma bölgesi değişiyorsa sonuç yakınsamamıştır.
- Ön yük kesitinde eleman gerilmesinin ortalaması alınırsa uç etkisi ön yükü kaydırır; kesit kuvveti doğrudan bağ çarpanından okunur.

## 13. Parametre ve birim gereksinimleri

μ (—, yüzey ve yağlama ile birlikte), ön yük (N) ve saçılımı, tork katsayısı K (—), cıvata çekme alanı (m²), yapıştırıcı G_Ic, G_IIc (N/m) ve dayanımı (Pa). μ için tek sayı verilmez; standardın istediği en düşük değer kullanılır ve kaynağı yazılır.

## 14. Doğrulama problemleri

- Eşleşmeyen iki blokta düzgün basınç (yama testi).
- Hertz: silindir ve küre; basınç ve temas yarıçapı.
- Cattaneo–Mindlin: kısmi kayma halkası.
- Tek cıvatalı bindirme: φ ve n'in FE karşılığı; ayrılma yükü.

| Kimlik | Problem | Karşılaştırılan | Referans | Eşiğin dayanağı | Durum |
|---|---|---|---|---|---|
| B09 | Hertz teması | en büyük basınç, temas yarıçapı | Hertz 1882 (depo kaydı) | %2 | planlı |
| B10 | Sürtünmeli kayma | kayma gecikmesi şeridi, yapışma sınırı | depodaki kayma gecikmesi çözümü | mevcut eşikler | depoda |

## 15. Beklenen yakınsama davranışı

Temas kenarında gerilme tekilliği zayıf: yer değiştirmede h^1,5 civarı, basınçta h^0,5–1. Hertz yarıçapı eleman boyu kadar basamaklı yakınsar; bu yüzden kuvvet ve en büyük basınç birlikte raporlanır.

## 16. Performans beklentisi ve ölçümü

Etkin kümenin dış iterasyon sayısı bugünkü kodda kaydedilmiyor; ilk iş onu yazmak. Her iterasyonda yeniden çarpanlama var; küme az değişiyorsa düşük mertebe güncelleme sonraki adımdır. Ölçüm: dış iterasyon, çarpanlama sayısı, arama süresi ayrı ayrı.

## 17. Bağımlılıklar

Tribol ya da başka bir temas kitaplığı bağımlılık olmaz; sonuç karşılaştırması MFEM ya da CalculiX ile. Başka paketlerden beklenen: WP11-T2 (Genel ağda fizik operatörü), WP15-T4 (Olay kuralı). Bu paketin açtığı işler: WP07-T5, WP18-T2.

## 18. Aşamalı uygulama planı

| İş | İçerik | Boyut (benzer iş: kod/test/test sayısı) | Önce | Grup | Puan | Kilometre taşı |
|---|---|---|---|:---:|---:|:---:|
| WP10-T1 | Eşleşmeyen ağlarda yüzey-yüzey temas (küçük kayma, dual mortar) | L (Z13 temas + sürtünme (333/583/15)) | WP11-T2 | P1 | 3.31 | M5 |
| WP10-T3 | Ön yüklü cıvatanın FE modeli ve 5020B formülleriyle karşılaştırma | M (T7 cıvata (339/215/9)) | WP10-T1 | P1 | 3.67 | M5 |
| WP10-T2 | Üç boyutta Coulomb sürtünmesi | M (Z13b sürtünme dilimi) | WP10-T1 | P2 | 2.81 | M5 |
| WP10-T4 | Temas içeren tasarımda türev: etkin küme adjointi ve üçüncü ortam | L (açık araştırma + Z13) | WP10-T1, WP15-T4 | P2 | 2.73 | M5 |

Boyut, depoda bitmiş benzer bir dilimin satır sayısıyla verilir; takvim süresi verilmez.

## 19. Kabul ölçütleri

- **WP10-T1** — yama testi eşleşmeyen ağda ≤ 1e-10; Hertz basıncı ≤ %2; tümleyicilik ve kuvvet dengesi ≤ 1e-10.
- **WP10-T2** — tam kayma ve tam yapışma sınırları; Cattaneo–Mindlin halkası ≤ %5.
- **WP10-T3** — bağlantı rijitliği farkı ve ayrılma yükü raporlanır; standart, FE yerine geçen doğrulama olarak sunulmaz.
- **WP10-T4** — kapanma noktasında iki tek yanlı türev ayrı doğrulanır; yayımlanmış üçüncü ortam örneği.

## 20. Mimariye uyum

Mevcut `solve_contact` çağrıları değişmez; `NodePairs` yerine `MortarOperator` verilebilir. Cıvata denetimi (`bolt_check`) son tasarımın tepkilerini kullanmaya devam eder; FE cıvatası ayrı bir son analiz adımıdır.

## 21. Açık bilimsel sorular

- Yük giriş çarpanı n, topoloji optimizasyonu flanş biçimini değiştirirken sabit alınabilir mi? Değilse standart formülle yapılan denetim tasarımla birlikte kayar.
- Üçüncü ortamın yapay rijitliği, temas basıncı kısıtında ne kadar sapma getirir?

## 22. Kapsam dışı

Sonlu kayma, öz temas, büyük deformasyonlu temas; darbe; aşınma; kaynak ve perçin modeli; Nitsche ve ceza; diş geometrisinin kendisi; cıvata yorulması (veri olmadan). Bir bağlantının "5020B'ye uygun" ilan edilmesi: kod yalnız okunan maddelerin paylarını hesaplar.
