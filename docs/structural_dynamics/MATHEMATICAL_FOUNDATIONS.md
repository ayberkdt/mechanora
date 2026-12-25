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
