# Matematiksel temel

Her dilim kendi bölümünü ekler. Burada tanım, kabul ve sonuç durur; türetmenin ayrıntısı modülün başındaki notta, sınaması ön kayıttadır. Tensör düzeni [MATHEMATICAL_CONVENTIONS](../foundations/MATHEMATICAL_CONVENTIONS.md) ile aynıdır.

## 0. Gösterim

| Simge | Anlamı | Birim |
|:---|:---|:---|
| K, C, M, G | rijitlik, sönüm, kütle, jiroskopik matris | N/m, N·s/m, kg |
| λ | simetrik problemde ω²; karesel problemde e^{λt} üssü | 1/s², 1/s |
| φ, Φ | mod şekli, mod matrisi; ΦᵀMΦ = 1 | 1/√kg |
| R | rijit hareketler, sütunlar: üç ötelenme, üç dönme (bir noktaya göre) | 1, m |
| m, c, Σ, J | kütle, merkez, merkezî ikinci moment, atalet tensörü | kg, m, kg·m² |
| ŵ | w × (·) matrisi | |

Atalet tensörünün köşegen dışı terimleri **eksi** işaretlidir: J_xy = −∫ρ x y dV. Bazı yazılımlar çarpım ataletini artı işaretle basar; aktarırken bakılır.

## 1. Kütle dağılımı (DY1)

Temel nicelikler m = ∫ρ dV, h = ∫ρ x dV ve merkezî ikinci moment Σ = ∫ρ (x − c)(x − c)ᵀ dV, c = h/m. Atalet tensörü bunun doğrusal bir fonksiyonudur:

$$J_c=\operatorname{iz}(\Sigma)\,1-\Sigma,\qquad \Sigma=\tfrac12\operatorname{iz}(J_c)\,1-J_c .$$

Depoda J değil **Σ saklanır**, üç nedenle: iki cismin birleşimi iptalsiz toplanır, gerçekleştirilebilirlik tek bir koşuldur, türev doğrusaldır.

**Birleştirme.** İki cisim için m = m₁ + m₂, d = c₂ − c₁,

$$c=c_1+\tfrac{m_2}{m}d,\qquad \Sigma=\Sigma_1+\Sigma_2+\tfrac{m_1m_2}{m}\,dd^{\mathsf T}.$$

Boşluk, eksi kütleli bir cisimdir. Merkez orijine göre değil birbirine göre hesaplandığı için orijinden uzak cisimde basamak kaybı olmaz; J_o − m|c|² yolu |c|²/L² kadar basamak yitirir.

**Gerçekleştirilebilirlik.** ρ ≥ 0 olan bir dağılım ancak ve ancak Σ ⪰ 0 iken vardır; bu, asal momentlerin üç üçgen eşitsizliğine denktir. Sözde atalet matrisi [[Σ + m c cᵀ, m c], [m cᵀ, m]] ⪰ 0 aynı koşulu merkezi de içererek yazar.

**Çokyüzlü.** Kapalı, dışa yönlü üçgen yüzey için her üçgen (a, b, c) seçilen bir r₀ noktasıyla işaretli bir dörtyüzlü kurar, V = det[a, b, c]/6 (r₀'a göre):

$$\int x\,dV=\tfrac V4(a+b+c),\qquad \int xx^{\mathsf T}dV=\tfrac V{20}\big(aa^{\mathsf T}+bb^{\mathsf T}+cc^{\mathsf T}+ss^{\mathsf T}\big),\quad s=a+b+c .$$

**Asal eksenler.** J a_i = J_i a_i. Eksenin yönü momentlerin aralığı kadar belirlidir; δJ belirsizliğinde

$$\sin\angle(a_i,\tilde a_i)\le \frac{2\,\lVert\delta J\rVert_2}{\min_{j\ne i}|J_i-J_j|}$$

(Davis–Kahan'ın yalnız bozulmamış aralığı kullanan biçimi). Eşit momentlerde yön yoktur, düzlem vardır; o zaman eksen değil küme bildirilir. Türev: dJ_i = a_iᵀ dJ a_i ve dA = A Ω, Ω_ij = a_iᵀ dJ a_j / (J_j − J_i).

**Balans.** a ekseni ve üzerindeki p noktası için U = ∫ρ x_⊥ dV (statik), W = ∫ρ z x_⊥ dV (kuvvet çifti), z eksen boyunca p'den ölçülür. Ω hızında dönen kuvvet Ω²U, p'ye göre momenti Ω² a × W'dir. Eksen ancak U = W = 0 iken merkezî ve asaldır; z₁ ve z₂ düzlemlerindeki iki düzeltme kütlesi bunu her zaman sağlar.

## 2. Dönme ve momentum (DY2)

Cisim eksenlerinde Π = Jω; Π̇ = Π × ω + τ, Ṙ = R ω̂. Tork yoksa uzaydaki RΠ ve enerji ½ Π·J⁻¹Π korunur.

**Kapalı çözüm.** J₁ < J₂ < J₃ ve H² > 2TJ₂ için (öteki durumda 1 ile 3 yer değiştirir)

$$\omega_1=\sqrt{\tfrac{2TJ_3-H^2}{J_1(J_3-J_1)}}\,\mathrm{cn}\,\tau,\quad \omega_2=\mp\sqrt{\tfrac{2TJ_3-H^2}{J_2(J_3-J_2)}}\,\mathrm{sn}\,\tau,\quad \omega_3=\sqrt{\tfrac{H^2-2TJ_1}{J_3(J_3-J_1)}}\,\mathrm{dn}\,\tau,$$

$$\tau=t\sqrt{\tfrac{(J_3-J_2)(H^2-2TJ_1)}{J_1J_2J_3}},\qquad k^2=\tfrac{(J_2-J_1)(2TJ_3-H^2)}{(J_3-J_2)(H^2-2TJ_1)}.$$

Yönelim de kapalıdır: H çevresindeki dönme φ(t) = Ht/J₃ + (H/λ)(1/J₁ − 1/J₃) Π(n; am τ | k²), n = −J₃(J₂ − J₁)/(J₁(J₃ − J₂)). Ortanca eksenin yakınında 1 − k² sıfıra gider ve k² içinde basamaklarını yitirir; bu yüzden 1 − k² doğrudan durumdan hesaplanır.

**Kararlılık.** i ekseni çevresinde Ω ile dönüşün küçük sapmaları s² = −Ω²(J_i − J_j)(J_i − J_k)/(J_jJ_k) ile büyür ya da salınır: en büyük ve en küçük eksen salınımlı, ortanca eksen üstel. İç sönüm enerjiyi düşürür, momentumu düşürmez; verilen H'de en küçük enerji H²/2J₃ olduğundan **yalnız en büyük eksen** kararlı kalır.

**Montgomery açısı.** Bir polhod periyodu T sonra cisim, H çevresinde ΔΘ = 2ET/H − Λ kadar dönmüş olur; Λ, Π̂'nin birim kürede çevrelediği katı açıdır. Bu, yönelimin integratörden bağımsız sınamasıdır.

## 3. Esnek cismin rijit hareketi (DY3)

R(x) sütunları e_j ve e_j × (x_a − o) olan düğüm hareketleri. Rijit hareketler eleman uzayının içinde olduğu için tutarlı kütleyle

$$R^{\mathsf T}MR=\begin{bmatrix}m1&-m\hat r\\ m\hat r&J_o\end{bmatrix},\quad r=c-o$$

geometrinin kütle özellikleridir, yaklaşık değil **tam** olarak. Toplanmış (lumped) kütlede m ve çoğu elemanda c doğrudur, J_o değildir.

**Momentum.** (P, L_o) = R(x)ᵀMv, R şekil değiştirmiş konumda. Mod φ'nin taşıdığı momentum R ᵀMφ katılım çarpanıdır; serbest cismin elastik modlarında sıfırdır.

**Ortalama eksenler (Tisserand).** v = R ξ + v_e, ξ = (RᵀMR)⁻¹RᵀMv; v_e'nin momentumu yoktur ve kinetik enerji ½ξᵀ(RᵀMR)ξ + ½v_eᵀMv_e diye ayrılır. Sonlu harekette ağırlıklı kutupsal ayrışım aynı işi görür.

**Atalet yükü dengesi (inertia relief).** Serbest cisme etkiyen f, rijit ivme α = (RᵀMR)⁻¹Rᵀf verir; kalan f − MRα kendi içinde dengededir ve K u = f − MRα, RᵀMu = 0 tek çözümlüdür.

**Dönen eksenler ve momentum.** Büyük harekette Q, ∫ρ (x − c)(X − C)ᵀ dV'nin kutupsal ayrışımındaki dönmedir (Eckart koşulu ∫ρ Q(X − C) × (x − c) dV = 0). Q, ortalama açısal hızın integrali değildir: biçimini kapalı bir çevrimde değiştiren cisim, açısal momentumu hep sıfırken dönmüş olabilir. `test_dt4b` bunun sayısal örneğidir (−0,2706 rad).

**Serbest cismin tasarım türevi.** [[K, MR], [RᵀM, 0]] (u, α) = (f, 0) sistemi simetriktir; herhangi bir yanıtın eşlenik çözümü (λ, β) aynı sistemin başka yükle çözümüdür ve dJ = −λᵀdK u − λᵀdM(Rα) − (Rβ)ᵀdM u. Merkezin, atalet tensörünün ve ivmenin türevi ayrıca gerekmez; RᵀMu = 0 koşulu onları içerir. Uyumluluk için λ = u, β = α olduğundan ek çözüm yoktur.

## 4. Özdeğerleri saymak ve sınırlamak (DY4)

**Sayım.** M ≻ 0 için K − σM'nin eksi özdeğer sayısı, λ < σ olan özdeğerlerin sayısıdır (Sylvester). LDLᵀ bunu verir; band için iki sayımın farkı alınır.

**Sönümlenmiş ikinci geçiş.** Bulunan Φ'ye M-dik altuzayda en küçük özdeğer yeniden aranır. λ_k'dan küçük bir değer çıkarsa bir kopya kaçmıştır. Bu, rastgele başlangıç vektörünün o yönde bileşeni olduğu (olasılığı 1) varsayımına dayanan bir denetimdir, kanıt değildir; kanıt sayımdır.

**Sınırlar.** r = Kφ − θMφ, φᵀMφ = 1 için en az bir λ, |λ − θ| ≤ ‖r‖_{M⁻¹} içindedir. θ'nın çevresinde (a, b) aralığında başka özdeğer olmadığı sayımla biliniyorsa Kato–Temple: θ − ‖r‖²/(b − θ) ≤ λ ≤ θ + ‖r‖²/(θ − a), ve açı için sin∠ ≤ ‖r‖/min(b − θ, θ − a).

## 5. Karesel problem (DY5)

Q(λ)x = (λ²M + λC + K)x = 0, yᴴQ(λ) = 0. Matrisler gerçek ama simetrik olmayabilir, M ve K tekil olabilir.

$$\eta=\frac{\lVert Q(\lambda)x\rVert}{(|\lambda|^2\lVert M\rVert+|\lambda|\lVert C\rVert+\lVert K\rVert)\lVert x\rVert},\qquad \kappa=\frac{(|\lambda|^2\lVert M\rVert+|\lambda|\lVert C\rVert+\lVert K\rVert)\lVert x\rVert\lVert y\rVert}{|\lambda|\,|y^{\mathsf H}(2\lambda M+C)x|}.$$

İleri hata en çok η·κ kadardır. Doğrusallaştırma [[C, −1], [K, 0]] + λ[[M, 0], [0, 1]]; ölçek λ = γμ, γ = √(‖K‖/‖M‖), δ = 2/(‖K‖ + γ‖C‖). Tekil M'nin her sıfır yönü sonsuz, tekil K'nınki sıfır bir özdeğerdir; QZ'den önce ayrılırlar, yoksa çift ve bozuk oldukları için √ε hatayla dönerler.

Sönümlü mod: λ = −ζω_n ± iω_n√(1 − ζ²), ω_n = |λ|, ζ = −Re λ/|λ|.

## 6. Özdeğer ve özaltuzay türevi (DY6)

Basit λ: λ′ = φᵀ(K′ − λM′)φ. Özvektör için

$$\begin{bmatrix}K-\lambda M&-M\varphi\\-\varphi^{\mathsf T}M&0\end{bmatrix}\begin{Bmatrix}\varphi'\\ \lambda'\end{Bmatrix}=\begin{Bmatrix}-(K'-\lambda M')\varphi\\ \tfrac12\varphi^{\mathsf T}M'\varphi\end{Bmatrix}$$

λ basit olduğu sürece tekil değildir. m katlı kümede tek tek vektörlerin türevi yoktur; ΦᵀK′Φ − λΦᵀM′Φ'nin özdeğerleri **yönlü** türevlerdir, kümenin izdüşürücüsü P = ΦΦᵀM ise küme dışındaki aralık açık kaldıkça düzgündür.

## 7. Sönüm (DY10)

Doğrusal bir malzeme e^{st} gerinimine E·g(s)·e^{st} gerilmesiyle yanıt verir; g(iω) = (E′ + iE″)/E. Prony dizisi için g(s) = (M∞ + Σ M_i sτ_i/(1 + sτ_i))/E: frekans ve zaman aynı sayılardan çıkar.

**Pasiflik.** Hiçbir gerinim geçmişi verilenden çok iş geri vermez ⇔ g(s)/s pozitif gerçel ⇔ Im g(iω) ≥ 0 (ω > 0). M_i ≥ 0 yeterlidir. Negatif terimli bir uydurmada F(u) = Σ M_iτ_i/(1 + e^{2u}τ_i²), u = ln ω, sıfırları bir aralıkta |F(a)| + |F(b)| > L(b − a) ile dışlanır.

**Nedensellik.** E″ tek başına E′'yi belirler:

$$E'(\omega)-E'(0)=\frac{2\omega^2}{\pi}\,\mathrm{P}\!\!\int_0^\infty\frac{E''(x)}{x(\omega^2-x^2)}\,dx .$$

Kayıp katsayısı sabitse rijitlik her frekansta aynı kalamaz; g(s) = (s/ω₀)^{2γ}/cos πγ, γ = atan(η)/π. Yapısal sönümlü (1 + iη) salınıcı darbeden önce hareket eder: −½ Im (1 − iη)^{−1/2} ≈ −η/4, sonraki genliğin birimiyle.

**İç değişkenler.** K_m = L_mL_mᵀ ile her dal kendi bilinmeyenini alır; üç matris de simetrik ve yarı pozitif belirlidir, bu yüzden bütün kutuplar sol yarı düzlemdedir.

## 8. Frekans yanıtı ve kesme hatası (DY11)

T(s) = s²M + sC + Σ_m g_m(s)K_m, H(ω) = CᵀT(iω)⁻¹B. Bütün yapıda tek g varsa ν_i = λ_i + μ, ẑ = μ + (ω² − iωα)/g ile

$$H=\sum_{i\le k}\frac{c_ib_i}{g\lambda_i-\omega^2+i\omega\alpha}+\frac1g\sum_{j<q}\hat z^{\,j}\,C^{\mathsf T}(A^{-1}M)^jR_B+e,\qquad |e|\le\frac{|\hat z|^q}{|g|}\max_{\nu\ge N}\frac{\nu}{|\nu-\hat z|}\sqrt{\sum_{i>k}\frac{c_i^2}{\nu_i^2}}\sqrt{\sum_{i>k}\frac{b_i^2}{\nu_i^{2q}}} .$$

N sayımla bulunur (altında tam k mod vardır); iki toplam düzeltme vektörlerinin kütlesidir. Sınır ayrık yapı içindir, ağ hatasını kapsamaz.

**Çevrim boyunca en büyük değer.** y = Re(x e^{iωt}) için max yᵀVy = ½(xᴴVx + |xᵀVx|).

## 9. Rezonans, kutup, sıfır ve kanıtlı tepe (DY12)

Bir rezonansın üç frekansı vardır: √λ (sönümsüz), Im s (sönümlü serbest titreşim), yanıtın en büyük olduğu frekans. Salınıcıda ω, ω√(1 − ζ²) ve yer değiştirme için ω√(1 − 2ζ²), hız için ω, ivme için ω/√(1 − 2ζ²).

**Kutup.** T(s)x = 0, xᵀT′(s)x = 1; kutbun paydası (cᵀx)(xᵀb)/(iω − s). Eşit kutuplarda vektörler x_iᵀT′x_j = δ_ij olacak biçimde seçilir. **Sıfır.** cᵀT(s)⁻¹b = 0 ⇔ [[T(s), b], [cᵀ, 0]] tekil. Kuvvet ve gözlem aynı yerdeyse sıfırlar, o yerin tutulduğu yapının doğal frekanslarıdır.

**Bantta en büyük değer.** Bir aralıkta f(m + δ) = f₀ + f₁δ + r, |δ| ≤ h, |r| ≤ R. Toplam, çarpım ve tersleme bu biçimi korur:

$$R_{1/f}=\frac1{|f_0|}\Big(\frac{R_f}{|f_0|}+\frac{U^2}{1-U}\Big),\qquad U=\frac{|f_1|h+R_f}{|f_0|}<1 .$$

‖f₀ + f₁δ‖ δ'da dışbükeydir, en büyüğü uçtadır; R eklenince aralığın tamamı için üst sınır olur. Dallan-sınırla ile en büyük değer [alt, üst] arasında bulunur, dışarıda bırakılan modların sınırı içindedir.

**Yarı güç genişliği.** y = (ω₂² − ω₁²)/(ω₂² + ω₁²): yapısal sönümde η = y, viskoz sönümde ζ = sin(½ arctan y); ikisi de tek rezonans için kesindir.

## 10. İndirgenmiş frekans yanıtı ve hatasının sınırı (DY13)

V gerçek bir taban, H̃ = CᵀV(VᵀT(iω)V)⁻¹VᵀB. T simetrik olduğundan hata **tam olarak** iki kalıntının çarpımıdır: H − H̃ = r_cᵀT⁻¹r_b. Pasif sönümde D(ω) = Im T(iω) ≻ 0 ve |uᴴT u| ≥ uᴴD u, ayrıca D(ω) ⪰ β(ω)D(ω_c), β = min_m Im g_m(iω)/Im g_m(iω_c); buradan

$$|H-\tilde H|\le\frac{\lVert r_c\rVert_{D^{-1}}\lVert r_b\rVert_{D^{-1}}}{\beta(\omega)} .$$

Sınır, rezonanslar arasında yaklaşık Q kadar kötümserdir; iki kalıntı da taban büyüdükçe üstel düştüğü için bunun bedeli bir iki çözümdür. Hiç sönümü olmayan bir parça varsa D tekildir ve sınır **yoktur**; o durumda yalnız kestirim verilir ve adı kestirimdir.

## 11. Frekans bandı için tasarım yanıtları (DY14)

v(ω, x) yanıtının banttaki yerel maksimumları v_i(x) = v(ω_i(x), x). Zarf teoremiyle dv_i/dx = ∂v/∂x |_{ω_i}; ω_i'nin türevi gerekmez. Ama ω_i'nin **yeri** Q kat daha iyi bilinmelidir: sabit frekansta ∂|H|/∂k rezonansın yanında tepedekinden Q kat büyüktür. Yer, dv/dω = 0 kökünden bulunur.

Türev, herhangi sayıda frekans için küçük bir matrisle toplanır: u ≈ Vy_b, λ ≈ Vy_c ise

$$\sum_q s_q\lambda_q^{\mathsf T}(dT_q)u_q=\sum_{ij}P_{ij}\,v_i^{\mathsf T}(dA)v_j=\sum_j\sigma_j\,(Vz_j)^{\mathsf T}(dA)(Vz_j),\qquad \tfrac12(P+P^{\mathsf T})=Z\sigma Z^{\mathsf T}.$$

Değerin hatası kalıntıların çarpımı, türevin hatası toplamı mertebesindedir; bu yüzden küçük model istenen türev doğruluğunun karesine kadar kurulur.

**Yasak bant.** 1 − min_i |λ_i − λ_c|/λ_d ≤ 0. Kareli biçim bandın ortasında türevsizdir ve denemede tasarımı bozdu.

## 12. Zaman alanı (DY15)

Genelleştirilmiş-α ailesinde hareket denklemi adımın içinde bir noktada yazılır; ikinci mertebe γ = ½ − α_m + α_f, koşulsuz kararlılık α_m ≤ α_f ≤ ½ ve β ≥ ¼ + ½(α_f − α_m). Çok hızlı titreşimden bir adımda ρ kadarı kalır. **a_n, t_n − (α_f − α_m)Δt anına aittir**; t_n'de okunursa birinci mertebedir, modül onu t_n'ye taşır.

**Gevşeyen malzeme.** Yer değiştirme adım içinde doğruysa q_i¹ = e^{−x}q_i⁰ + g_i(1 − e^{−x})/x (u₁ − u₀), x = Δt/τ_i, tamdır. Her malzeme ve gevşeme süresi için yapının vektörü boyunda tek bir vektör yeter.

**Dışarıda bırakılan modların hatası.** Birim basamakta viskoz sönümlü salınıcının statik yanıtından uzaklığı o yanıtı hiç aşmaz; her yük basamakların toplamı olduğundan

$$|c^{\mathsf T}e(t)|\le\sqrt{\sum_{i>k}\frac{c_i^2}{\lambda_i}}\sqrt{\sum_{i>k}\frac{b_i^2}{\lambda_i}}\;\big(|p(0)|+\mathrm{TV}(p)\big).$$

**Açık yöntem.** Köşegen kütlede Δt < 2/ω_max; ω²_max ≤ en büyük eleman özdeğeri ve ≤ |D^{−½}KD^{−½}| satır toplamı. İki uçlu çubukta Δt = h/c ile düğüm değerleri d'Alembert çözümüne tam eşittir.

## 13. Birlikte hareket eden rastgele girdiler (DY16)

**Fiziksel matris.** m girdinin tek yanlı spektrum matrisi S(f) her frekansta Hermit ve pozitif yarı tanımlı olmalıdır; yoksa girdilerin bir bileşimi negatif güç taşır. Tablo öge öge okunursa bu iki satır arasında bozulur (denenen 50 rastgele tablonun 50'sinde). Burada

$$S=D^{1/2}CD^{1/2},\qquad C(f)=(1-s)C_j+sC_{j+1},$$

D köşegen öz spektrumlar (log-log doğrular), C karmaşık koherans. Köşegeni bir olan iki PSD matrisin ağırlıklı ortalaması yine öyledir; verilen frekanslarda denetim yeter.

**Yanıt.** u = Σ şekil × koordinat; koordinatların ∫(iω)^a Q S Qᴴ(−iω)^b df matrisleri durağan her şeyi taşır. Dışarıda bırakılan modlar için |E_pj(ω)| sınırı varsa Minkowski ile

$$|\sigma_p-\tilde\sigma_p|\le\Big(\int\big(\textstyle\sum_j|E_{pj}|\sqrt{S_{jj}}\big)^2df\Big)^{1/2}.$$

**Ayrı hareket eden mesnetler.** R_j: j. mesnedin birim hareketine yapının gecikmesiz cevabı, K_ff R_f = −K_fs R_s. R gerilme taşır ve koordinatı −x/ω²'dir; spektrumun başladığı frekansın altı bilinmez.

**von Mises gerilmesinin düzey aşımı.** z = Wσ, σ_v = |z|, z = Σ^{1/2}w, w ∈ ℝ^r standart normal, w = ρd:

$$P(\sigma_v>s)=\big\langle Q(\tfrac r2,\tfrac{s^2}{2d^{\mathsf T}\Sigma d})\big\rangle_d,\qquad
\nu(s)=\int_{|d|=1}\frac{e^{-\rho^2/2}\rho^{r-1}}{(2\pi)^{r/2}\sqrt{d^{\mathsf T}\Sigma d}}\;E\big[(n\cdot\dot z)^+\,\big|\,z=sn\big]dS,\quad \rho=\frac{s}{\sqrt{d^{\mathsf T}\Sigma d}} .$$

İkisi de kesindir (r ≤ 5 boyutlu küre üzerinde integral). ż'nin koşullu ortalaması E[ż zᵀ]Σ⁻¹z sıfır değildir: farklı fazlı modlarda gerilme noktası döner. **En büyük değer kestirimdir**: P(maks ≤ s) ≈ F e^{−νT/F}; bağımsız aşım varsayar, dar bantta güvenli tarafta kalır.

**Yükselip alçalan düzey.** Beyaz gürültü × parça parça doğrusal I(t): E[ξ_iξ̄_j] = ½(PS₀Pᵀ)_ij∫e^{(s_i+s̄_j)(t−τ)}I dτ kapalı biçimdedir; zaman adımı yoktur.

**Darbeler.** Rastgele anlarda n darbe/zaman: κ₄/κ₂² = (E[Y⁴]/E[Y²]²)∫h⁴/(n(∫h²)²) ≈ 1,5ζω/n × büyüklüklerin basıklığı. 1/(ζω) süresine çok darbe düşüyorsa yanıt Gauss'a yakındır.

**Hız ve gerilme.** Tek modda titreşen çubukta σ_max = ρc v_max, dikdörtgen kesitli kirişte √3ρc v_max; boydan bağımsız. Şok spektrumunu hız olarak çizmenin nedeni budur.

## 14. Dönen yapılar (DY17)

Ω sabit hızıyla dönen eksen takımında, m düğümler arası skaler kütle ve J = [e]× ile şekil fonksiyonları için **tam** denklem:

$$M\ddot u+(C+2\Omega\,m\otimes J)\dot u+\big(K+\Omega^2K_\sigma+\Omega^2\,m\otimes J^2\big)u=-\Omega^2(m\otimes J^2)X .$$

K_σ, birim hızın statik gerilmesinden gelir. Rijit hareketler bu mertebede tam çıkar: K_σ(θ×X) = θ×f olduğundan eksen çevresinde dönmek λ = 0, çözümün tamamını eğmek λ = ±iΩ verir.

**Uzayda serbest cisim.** Kararlı dönme yalnız kütle merkezinden geçen asal eksen çevresinde vardır (yükün bileşkesi Ω²m x_⊥ ve momenti −ω×Jω sıfır olmalı). Nütasyon λ = ±iΩ√((C−A)(C−B)/(AB)). İç kayıpla birinci mertebede

$$\delta\lambda=\frac{(T_0r)^{\mathsf H}K^{+}(T_0r)}{(1+i\omega_n\beta)\;r^{\mathsf H}(2i\omega_nM+2\Omega G)r},\qquad T_0=\lambda^2M+2\lambda\Omega G+\Omega^2(K_\sigma+S).$$

Paydanın işareti dönme ekseni en büyük momente aitse artı, en küçüğe aitse eksidir: enerji kaybeden cisim ikinci durumda **ayrılır**. Modülün özdeğeri bu ifadeyle 4e-6'ya kadar aynı.

**Sayım.** C = 0 ve K_T ≻ 0 iken T(iω) = K_T − ω²M + iωG Hermit'tir ve her x için xᴴT(iω)x, ω > 0'da bir kez sıfırdan geçer; ω'nın altındaki frekans sayısı T(iω)'nın negatif özdeğer sayısıdır. Gerçel hâli iki kat boyutlu simetrik matristir.

**Kritik hız.** Dengesizlik dönen takımda durur; kritik hız (K + Ω²(K_σ + S))φ = 0 burkulma biçiminde özdeğer problemidir, diyagram taramak gerekmez.

**Yatak.** Sabit takımda k = k₀1 + k₁J + (p S₁ + q S₂); dönen takımda ilk ikisi sabit, sonuncusu e^{±2iΩt} ile döner. Sönüm c dönen takımda ΩcJ yan kuvvetini de verir. Yatak yönlere göre farklıysa Floquet üsleri Hill yöntemiyle bulunur.

**İçten sönümlü mil.** Eşik hız Ω* = ω₀(1 + c_dış/(βk)); üstünde ileri dönme (forward whirl) büyür.

**Halka.** n dalgalı iki ilerleyen dalga 4nΩ/(n²+1) kadar ayrılır (Bryan); titreşimli jiroskobun ilkesi.

## 15. Genliğe bağlı titreşim (DY18)

**Küçük model tam polinomdur.** Green–Lagrange gerinimi ve doğrusal malzeme (St. Venant–Kirchhoff) ile u = Vq için gerinim y(q) = (q_i, q_iq_j) içinde doğrusaldır; enerji ½yᵀGy, G = ∫PᵀDP bir kez hesaplanır. Katsayı uydurulmaz: kuvvet ve rijitlik ağınkilerle 1e-15'e kadar aynıdır.

**Hangi şekiller.** İnce parça eğilirken düzleminde ikinci mertebe bir hareket yapar. Bu hareket statikten gelir: −K⁻¹f₂(v_i, v_j). Yalnız eğilme modlarıyla kurulan model ankastre kirişte sertleşmeyi 2,3–2,8 kat fazla verir; türevlerle fark %0,4.

**Harmonik denge.** q = a₀ + Σ_{k≤H}(a_k cos kτ + b_k sin kτ); kuvvet N > (p+1)H noktada hesaplanır, p dereceli polinomda ilk H harmoniğe katlanma olmaz. Kalan tek hata kuvvetin H'den yüksek harmonikleridir ve çözümle birlikte verilir.

**Dal.** Bilinmeyen (z, ω); adım teğet boyunca, büyüklüğe göre ölçülür. dω/ds = 0 katlanmadır (genlik sıçraması). Korunumlu sistemde yalnız kosinüslerle yazılan serbest hareketler bir parametreli ailedir (doğrusal olmayan normal mod).

**Kararlılık.** δq̈M + (C+f_v)δq̇ + (K+f_q)δq = 0; monodromi matrisinin özdeğerleri birim çember içindeyse kararlıdır. +1'den çıkış katlanma, −1'den çıkış periyot ikilenmesi, karmaşık çift ikinci frekanstır. Altıncı mertebe Gauss sıralaması, sönümsüz hareketin çarpanlarını çember üzerinde tutar.

**Ani yük.** Tek serbestlikte sınır: W(q*) = p q*, W′(q*) = p. Çok serbestlikte hareket zamanda izlenir; bulunan sınır izlenen süreye aittir.

## 16. Çok eksenli ve spektral yorulma (DY19)

**Genlik.** Bir düzlemde kesme gerilmesinin ucu kapalı bir eğri çizer; genlik o eğriyi içine alan en küçük çemberin yarıçapıdır (en uzun kirişin yarısı değil: %13'e kadar az). Deviatör için beş boyutta en küçük küre.

**Ölçütler** (f çekme, t burulma dayanım genliği): Findley τ_a + kσ_n,max, k/√(1+k²) = 2t/f − 1; Crossland √J₂,a + (3t/f − √3)p_max; Dang Van: elastik yerleşimden sonra kalan gerilme −(küre merkezi), sonra her an için Tresca kesmesi + 3(t/f − ½)p.

**Rastgele gerilme.** s = aᵀσ düzlemdeki bileşen; momentleri λ_j = aᵀΛ_j a, Λ_j = ∫f^j Re S_σ df (j = 0, 1, 2, 4). Bin düzlem bin küçük çarpımdır. Hasar tek boyutlu süreç formülleriyle hesaplanır; geniş bant formülleri **uydurmadır** ve iki tepeli spektrumda az hasar verir.

**Ömür için tasarım.** Blok b: genlik s_b, n_b çevrim. Miner toplamı D = Σ n_b/N_b = I^k, I = (Σ (n_b/N₀)(s_b/σ_N)^k)^{1/k}. I gerilme/gerilmedir, yükle birinci dereceden büyür; I ≤ 1 ile D ≤ 1 aynı şeydir. Yağmur akışı sayımının türevi iki çevrim birleştiğinde sıçrar; bu yüzden tasarım içinde bloklar kullanılır.

## 17. Periyodik yapılarda dalgalar (DY20)

**Bloch koşulu.** u(x + L_j) = e^{iφ_j}u(x), φ_j = k·L_j. Karşılıklı yüzlerin düğümleri aynı bilinmeyenlerdir (faz farkıyla), u = T(φ)p; Hermit özdeğer problemi T^HKT p = ω²T^HMT p. ω(φ) her fazda 2π periyotludur, ω(−φ) = ω(φ).

**Sayım.** K(φ) − sM(φ) = LDL^H'nin negatif pivot sayısı s'nin altındaki bant sayısıdır. Blok Lanczos yinelenen özdeğerlerin kopyalarını bulur, sayım bunu denetler.

**Hız sınırı.** Fazı bir düğüm alanı X ile bütün düğümlere yaymak bantları değiştirmez (X bir örgü vektörü boyunca bir artar). Türev o zaman eleman toplamıdır: ∂λ/∂φ = Σ u_e^H i[K_e − ω²M_e, X_e]u_e. Her terim ρ(i[K_e − ω²M_e, X_e]; K_e/ω + ωM_e) ile sınırlanır, parantezlerin toplamı 2ω'dır. X serbesttir; fazı dalgaların yavaş olduğu yere koymak sınırı küçültür.

**Bütün dalgalar için boşluk.** φ₀ çevresinde N(δ) = K(φ₀+δ) − sM(φ₀+δ):

* ω_n² < s: N(δ) n bilinen dalga üzerinde negatif. Birinci mertebe kısım δ'da doğrusal küçük matristir; en büyük özdeğeri dışbükeydir, kutunun köşesinde en büyüktür.
* ω_{n+1}² > s: N(δ) bu n dalgaya M-dik her şeyde pozitif (max–min). Bilinen üst dalgalarda birinci mertebe tamdır; bilinmeyenlerde alt sınır sayımdan gelir; aralarındaki bağ N′x'in bilinmeyen kısmıdır, M⁻¹ normuyla hesaplanır; kareye tamamlama ile düşülür.
* Kalan ikinci mertebedir: ½[Δ,[Δ,N_e]], K_e/w + wM_e'ye karşı.

Geçmeyen kutu bölünür. Kenar boyunca yürüyüş (Γ X M Γ) bir resimdir, kanıt değildir.

**Sönen dalgalar.** ω verilince bilinmeyen μ = e^{iφ}: iç düğümler yok edilir, bir yüzün boyutunda μ²P + μQ + R karesel problemi kalır. Kayıpsızda μ ile 1/μ̄ çift gelir. |μ| = 1 bantların dalgalarıdır; ln|μ|, sonlu bir yapıya eklenen bir hücrenin getirdiğidir.

**Etkin kütle.** Sınırı tek parça hareket eden hücrede kuvvet/ivme: M(ω) = ΣM + ω²L_jL_j^T/(ω_j² − ω²). İç rezonansın hemen üstünde negatiftir.

**Tasarım.** a = (Σω^p)^{1/p} alt bantlar, b = (Σω^{−p})^{−1/p} üst bantlar, değer 2(b − a)/(b + a): örneklenen boşluğun altındadır, bantların kesişmesinde de türevlenebilir.

## 18. Burkulma sonrası ve kusur (DY21)

**Kritik durum.** λ_c, W″(u₀(λ)) teğetinin en küçük özdeğerinin sıfır olduğu yüktür; u₀ burkulma öncesi eğilmeyi de içerir. Denge denklemi orada tekildir; durum iki yandan alınır, yalnız modların dışındaki kısım çözülür. φᵀf ≠ 0 ise nokta çatallanma değil limit noktasıdır.

**Küçük enerji.** Kritik modlar φ_i ve yükün kendisi (u′ = du₀/dλ) yönlerdir. Geri kalan her şey kendi dengesinden gelir: w_ij = −W″⁺W‴[·,·]. Dördüncü dereceye kadar tamdır:

½(μ_iδ_ij + Δλ C_ij + κ_ij λ/λ_c)ξ_iξ_j + ⅙A ξ³ + 1/24 B ξ⁴ + (Δλξ³ ve Δλ²ξ² terimleri) − (Δλh_i + γ_i)ξ_i, B = 3·sim(∫N_ij D N_kl + W‴[·,·]·w), N_ij = sim(∇φ_iᵀ∇φ_j).

Türevler integral olarak yazılır (enerji dördüncü derece polinomdur), fark alınmaz. Tek modda λ/λ_c = 1 + aξ + bξ²; a ≠ 0 iken b'ye Δλ'lı terimler de girer, atılırsa b yanlış çıkar (bir denemede %3).

**Kusur.** Gerilmesiz sapma ψ: gerinim E(u+ψ) − E(ψ). İki sayı kümesi yeter: γ_i = p_iᵀψ yapıyı moda iter ve yükü γ^{1/2} (a ≠ 0) ya da γ^{2/3} (a = 0) kadar düşürür; κ_ij = q_ijᵀψ kritik yükün kendisini değiştirir. κ atılırsa rastgele biçimlerde hata on kat büyür (ölçüldü).

**En kötü biçim.** ψᵀWψ ≤ ε² altında küçük ε için ψ ∝ W⁻¹p. Bu ilk burkulma modu **değildir**; yalnız W gerinim enerjisi olursa odur. Aynı büyüklükte (karesel ortalama) ilk mod yükün %4,8'ini, en kötü biçim %10,4'ünü götürüyor.

**En büyük yük ve türevi.** Yol, kendi teğeti boyunca izlenir: [K −f; cᵀ 0]; dλ/ds = 0 limit noktasıdır. Orada φ = du/ds, Kφ = 0 ve iç kuvvetteki her değişim için dλ = φᵀdr/φᵀf. Eşlenik çözüm gerekmez: eleman genişliklerine ve biçime göre türev aynı vektörden çıkar. En kötü biçimde (tekse) tasarım türevi, biçim sabit tutularak alınır (Danskin).

**Sınır.** Bulunan, yolun ilk en büyük yüküdür; başka bir dalın daha aşağıda olup olmadığı ayrı sorudur. Malzeme elastik, yük ölü yük.

## 19. Ağın değil, ortamın kendisi için sınırlar (RB1, RB2, RB3)

İspatların tamamı `research/01_certified_band_gaps/THEORY.md` içindedir; burada yalnız fikir ve gösterim var.

**Sayım teoremi.** Her pikselde Z_T(Λu) ≤ a_T(u,u) − s b_T(u,u) sağlayan bir form bulunursa (Λu: içteki ve kenarlardaki birinci derece momentler), s'nin altındaki özdeğer sayısı ΣZ_T'nin negatif özdeğer sayısını geçemez. Uyumlu elemanlar aynı sayıyı alttan verir. İki sayı eşitse aradaki bantta parçanın doğal frekansı yoktur (`PixelStructure.clear`).

**Form.** Rijitlik tümleyen enerjidir (kenarlara bakan koniler üzerinde kübik gerilme alanları), kütleye momentlerin görmediği kısım için k₀ sabiti girer. k₀ kitaptan alınmaz: pikselin benzer parçalara bölünmesinden, elemanın kendisinden çıkar. Düzgün dalgada hata h⁴, köşelerde daha düşük mertebedir (E3).

**Bütün dalgalar.** Kutu sınaması 17. bölümdekiyle aynı yapıdadır; enerjinin ikinci mertebe kısmı atılmaz, faz bir matris ailesiyle taşınır. %1 toleransta DY20 sınamasının sekizde biri kadar çözüm ister.

**Tasarım.** Kritik dalga vektörü her tasarımda yeniden aranır; en küçük boşluğun türevi, alındığı fazdaki türevdir (Danskin). `bounds: true` ile değer ağın değil ortamın sınırıdır.

## 20. Parçanın bir banttaki en büyük tepkisi (RB4, RB5)

İspatlar: `research/02_certified_peaks/THEORY.md`.

**İki çözüm.** Sönümsüz iş G(s) = Σf_j²/(λ_j − s), s = ω². İki kalem (uyumlu ve sınırlayan) s'nin altında aynı sayıda frekans sayıyorsa G(s) ikisinin verdiği değerlerin arasındadır; rezonansların üstünde de. Kanıt, a − sb formuna −τf² eklenince işaret değiştiren tek özdeğeri sayar.

**Banttan parçaya.** Sönümlü tepki H = Σ(f_j²/λ_j)h(1/λ_j; s). Ağırlıklar bilinmez; bilinen, negatif olmadıkları, λ_j'lerin yeri ve birkaç noktada G'dir. Bu koşullar altında H'nin alabileceği en büyük değer bir doğrusal programdır. Program sertifikalıdır: çözücü yanlış katsayı verse de sınır doğru kalır. Mod kesme, frekans örnekleme ve ağ hatası ayrı ayrı değil, birlikte sınırlanır.

**Modülün saçılması.** H(ω; σ) = H(ω/√σ; 1)/σ. Modülü σ kadar değişen yapının en kötü tepkisi, anma yapısının daha geniş bir banttaki tepkisidir (`scattered_peak`, `part_peak`).

**Sınır.** Bütün modlarda aynı kayıp faktörü ya da sönüm oranı; piksel üzerinde sabit yük; bir noktanın değil bir yüzeyin ortalama hareketi.
