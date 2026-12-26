# Theory: a band gap of a periodic medium, proven for all wave vectors

Derived on 26 December 2026 for this line; the statements are proven here, what is only measured is said to be so. Code: `src/toporlogy/fem/pixel_medium.py` (sections 1–4), `src/toporlogy/solvers/phase_cover.py` (sections 5–7), `src/toporlogy/optimization/band_gap.py` (section 8). What was known before: [PRIOR_ART.md](PRIOR_ART.md).

## 1. Setting

A cell Y = {Σξ_jL_j, 0 ≤ ξ_j < 1} in d = 2, 3 dimensions is divided into equal parallelepipeds T ("pixels"). In each the modulus E_T and the density ρ_T are constant, both positive, or T is a hole; the elasticity is E_T C with one tensor C. Ω is the union of the solid pixels. For phases φ ∈ [−π, π]^d let V_φ be the fields that have finite energy in every solid pixel, equal traces on common sides and u(x + L_j) = e^{iφ_j}u(x),

    a(u, v) = Σ_T ∫_T ε(u)* : E_T C : ε(v),        b(u, v) = Σ_T ∫_T ρ_T u*·v .

V_φ is compactly embedded in L²(Ω), a finite union of parallelepipeds, corner contacts included. So there are eigenvalues 0 ≤ λ₁(φ) ≤ λ₂(φ) ≤ …, ω_j = √λ_j, given by the min–max principle. A **gap** above band n is an interval (α, β) with ω_n(φ) < α and ω_{n+1}(φ) > β for every φ. Scalar waves (antiplane shear, sound, light polarised along the rods) are the same with ∇u for ε(u).

N(φ; s) is the number of j with λ_j(φ) < s; n₋(Z) the number of negative eigenvalues of a Hermitian matrix.

## 2. Counting from one pixel at a time

Let Λ_T u be finitely many linear functionals of a field on T, among them some that depend only on its trace on a side; those of a side are to be the same from both pixels that share it. The values of all pixels of a cell, with the phases, form a vector û = Λu.

**Theorem 1.** Let s > 0 and let Z_T be Hermitian forms with

    Z_T(Λ_T u) ≤ a_T(u, u) − s b_T(u, u)      for every u of finite energy on T.                                   (1)

Then N(φ; s) ≤ n₋(Z(φ)) for every φ, Z(φ) = Σ_T Z_T assembled with the phases.

*Proof.* Let U be the span of the eigenfields with λ_j(φ) < s. For u ∈ U, u ≠ 0: Z(φ)(û) = Σ_T Z_T(Λ_T u) ≤ a(u, u) − s b(u, u) < 0. In particular û ≠ 0, as Z(φ)(0) = 0; so u ↦ û is injective on U and Z(φ) is negative definite on a space of dimension N(φ; s). ∎

If Z_T were the exact minimum of the right side for given moments, this would be the count of Wittrick and Williams for a dynamic stiffness. The theorem needs only an inequality, and no condition on the size of the pixels or the contrast; both show up in the question whether (1) can be had with a good Z_T.

## 3. A form that satisfies (1)

Unit element: T of volume one, E = ρ = 1. P is the orthogonal projection of L²(T) onto the fields of degree one; Λu consists of the moments of u against the polynomials of degree one in T and on every side, in bases that are orthonormal in the mean.

**Stiffness.** Let Σ_h be the symmetric fields τ that are cubic on each cone from the centre of T to a side, have equal tractions on both sides of the faces between the cones, tractions of degree one on the sides of T and a divergence of degree one. ‖τ‖*² = ∫τ : C⁻¹ : τ. By the theorem of Gauss ∫τ : ε(u) = ℓ_τ(Λu) depends on the moments only. Put K(û) = max over τ ∈ Σ_h of 2ℓ_τ(û) − ‖τ‖*².

**Lemma 1.** K(Λu) ≤ a(u, u). For any field ũ, min over τ ∈ Σ_h of ‖σ(ũ) − τ‖*² = a(ũ, ũ) − K(Λũ), taken at the τ of the maximum.

*Proof.* 2∫τ : ε(u) − ‖τ‖*² ≤ ∫ε(u) : C : ε(u) pointwise. And ‖σ(ũ) − τ‖*² = a(ũ, ũ) − 2∫ε(ũ) : τ + ‖τ‖*². ∎

**What the moments do not see.** Let k₀ be a number with ‖w‖² ≤ k₀ a(w, w) for all w with Λw = 0 (section 4).

**Theorem 2.** Let 0 ≤ s < 1/k₀, η = sk₀, and let R be any linear map that gives for every û a field ũ = Rû of finite energy with Λũ = û. Then (1) holds on the unit element for

    Z(û) = K(û) − s { |û_T|² + 2/(1 − η) · [ ‖ũ − Pũ‖² + k₀ (a(ũ, ũ) − K(û)) ] },                              (2)

û_T the moments inside T.

*Proof.* Let u be given, û = Λu, w = u − ũ, so that Λw = 0. Take the τ of Lemma 1 for ũ. Because tractions and divergence of τ have degree one, ∫τ : ε(w) = 0; because Pw = 0, b(ũ, w) = ∫(ũ − Pũ)·w. With G = a(ũ, ũ) − K(û) and N = ‖ũ − Pũ‖² the mixed terms are bounded by

    |a(ũ, w) − s b(ũ, w)| = |∫(σ(ũ) − τ) : ε(w) − s∫(ũ − Pũ)·w| ≤ (G^½ + s k₀^½ N^½) a(w, w)^½,

and a(w, w) − s b(w, w) ≥ (1 − η) a(w, w). Minimising over a(w, w)^½,

    a(u, u) − s b(u, u) ≥ a(ũ, ũ) − s b(ũ, ũ) − (G^½ + s k₀^½ N^½)²/(1 − η).

Now b(ũ, ũ) = |û_T|² + N, (x + y)² ≤ (1 + η)x² + (1 + 1/η)y² and s²k₀ = ηs give the lower bound K + G − s|û_T|² − sN − (1 + η)/(1 − η) · (G + sN), which is (2). ∎

Three remarks. (i) The result does not depend on how good ũ is as far as K is concerned: for s = 0 it is K, whatever R. (ii) G and N are of higher order for smooth fields: K is exact for fields whose strains are linear, so that (2) loses terms of fourth order relative to λ. The first form tried here, Z = (1 − sk₁)K − s|û_T|², which belongs to the postprocessed bounds λ_h/(1 + k₁λ_h) of the literature, loses second order. (iii) R is chosen among tensor polynomials (degree 4 in the plane, 3 in space) so that the bracket is smallest for every û at once; this is one small linear problem.

**Scaling.** For a pixel of volume h^d the energy is E h^{d−2} times and the mass ρh^d times that of the unit element of the same shape, so that (1) holds with

    K_T = E h^{d−2} K,    M_T = ρ h^d { |û_T|² + 2/(1 − η_T) [N + k₀G] },    η_T = s k₀ h² ρ/E,    Z_T = K_T − sM_T .   (3)

M_T grows with s. With η_T taken at some s̄ the forms K_T − sM_T satisfy (1) for all s ≤ s̄ at once. With Theorem 1 this gives

**Corollary.** Let λ_{h,j}(φ) be the eigenvalues of the pencil (K_h(φ), M_h(φ)) assembled from (3) with η_T(s̄) < 1. Then λ_j(φ) ≥ min(λ_{h,j}(φ), s̄) for all j and φ, on every grid, for every contrast, with holes, with stiff or floating pieces.

From above, λ_j(φ) ≤ the j-th value of any conforming space (Rayleigh–Ritz); here tensor polynomials of degree two on every pixel.

## 4. The constants, from the element itself

Let k₁ be the smallest number with ‖u − Pu‖² ≤ k₁a(u, u) for all u on the unit element (finite by Korn's inequality, as the fields of degree one contain the rigid motions). Cut T into m^d translates T_i of T/m. P_i, Λ_i, K_i belong to the parts.

**Lemma 2.** Let μ be the least value of Σ_iK_i(x_i)/‖x_T − Px_T‖² over all moments x of the parts (x_T: the piecewise linear field of the inner ones). Then k₁ ≤ 1/(μ(1 − m⁻²)).

*Proof.* On T_i the field Pu has degree one, so ‖u − Pu‖²_{T_i} = ‖P_iu − Pu‖²_{T_i} + ‖u − P_iu‖²_{T_i}, and by similarity the last term is at most k₁m⁻²a_{T_i}(u, u). Summing, ‖u − Pu‖² ≤ (1/μ)ΣK_i(Λ_iu) + k₁m⁻²a(u, u) ≤ (1/μ + k₁m⁻²)a(u, u). Take the supremum over u. ∎

**Lemma 3.** Let ν be the least value of Σ_iK_i(x_i)/‖x_T‖² over the x whose moments on the whole of T, inside and on the sides, vanish. Then k₀ ≤ 1/ν + k₁/m².

*Proof.* The same split for w with Λw = 0; the moments of the whole are linear combinations of those of the parts, because polynomials of degree one restrict to such. ∎

A finite penalty instead of the constraint only makes ν smaller. The argument needs a body that is cut into similar bodies: parallelepipeds and triangles are, and with triangles the theory extends to unstructured grids, at one pair of constants per shape. Values (upper bounds; plane stress, ν = 0.3, square: k₀ = 0.0446, k₁ = 0.151; cube, ν = 0.3: 0.117, 0.359) are 4 to 8 % above the constants of a fine conforming space in the plane, 60 % in space (test MB2).

## 5. Phases as a small change

The pencil is now any family K(φ) = Σ_eT_e(φ)ᴴK_eT_e(φ), M(φ) likewise, T_e = diag(e^{is·φ}). Fix φ⁰. To every group of unknowns β (a node with its components; the moments on a side; those in a pixel) let symmetric matrices J_{β,1}, …, J_{β,d} be given. U(δ) = ⊕_β exp(iΣδ_jJ_{β,j}) is unitary and T_e(φ⁰ + δ)U(δ) = T_e(φ⁰)e^{iΔ_e}, Δ_e = Σδ_j(J_{β,j} + s_j)_β; a multiple of the identity can be taken out of every Δ_e. So the pencil at φ⁰ + δ has the eigenvalues of the one with the element matrices e^{−iΔ}K_ee^{iΔ}, e^{−iΔ}M_ee^{iΔ} at φ⁰. *Nothing is assumed about the J.* They are chosen as follows: X_j is a function that grows by one over L_j and is periodic otherwise, and J_{β,j} is the multiplication by X_j, compressed to the polynomials whose moments form β. On a side, where X = X_c + X_t t, |t| ≤ ½, it is ((X_c, X_t/√12), (X_t/√12, X_c)) on mean and slope. A diagonal J, which forgets the coupling, is allowed and costs a factor 1.6 in the constant of first order and 2.9 in that of second order for the bounding element.

For N_e = K_e − sM_e, y ∈ ℂ^{nl}, y_τ = e^{iτΔ}y, Taylor's formula gives

    yᴴe^{−iΔ}N_ee^{iΔ}y = yᴴN_ey + yᴴ i[N_e, Δ]y + 2∫₀¹(1 − τ) y_τᴴQ_e(Δ)y_τ dτ,    Q_e(Δ) = ΔN_eΔ − ½(N_eΔ² + Δ²N_e).   (4)

In the continuum the second-order term is Σδ_jδ_k∫(∇X_j⊗u) : C : (∇X_k⊗u) ≥ 0: shifting the wave vector adds an energy. What is left of this for the element matrices is one number: E_e = K_e/w + wM_e with w > 0, and μ ≥ 0 such that Σ_{jk}z_jᴴQ_{jk}z_k ≥ −μΣz_jᴴE_ez_j for all z_j, Q_{jk} the polarisation of Q_e. Hence

    Q_e(Δ) ⪰ −μ|δ|²E_e,        and δ ↦ xᴴ(Q_e(Δ) + μ|δ|²E_e)x is convex.                                                    (5)

Further constants, for a box B = {|δ_j| ≤ h_j}: |yᴴi[N_e, Δ]y| ≤ c_N yᴴE_ey, |yᴴi[E_e, Δ]y| ≤ c_E yᴴE_ey, |yᴴi[Q_e(Δ), Δ]y| ≤ c₃ yᴴE_ey for Δ from B. The first two are norms of a linear function of δ and are taken at the corners. By Gronwall y_τᴴE_ey_τ ≤ g yᴴE_ey, g = e^{c_E}. For the moments of a uniform medium with an even phase c_N is the largest wave speed times |h| (1.4826 where 1.4825 is the limit for plane stress).

## 6. Two tests of a box

‖x‖² = xᴴE x, E = K/w + wM at φ⁰.

**Theorem 3 (below).** Let X₁ have n columns, X₁ᴴMX₁ = 1, X₁ᴴKX₁ = Θ₁ at φ⁰. G_j = X₁ᴴ i[N, J_j]X₁, S(δ) = X₁ᴴQ(Δ)X₁ (sums over the elements). If

    λ_max( Θ₁ − s + Σδ_jG_j + S(δ) + (μ|h|² + c₃g/3)(Θ₁/w + w) ) < 0      at the corners of B,

then λ_n(φ⁰ + δ) < s for all δ ∈ B.

*Proof.* For x = X₁c formula (4) and ‖Q(y_τ) − Q(y)‖ ≤ τc₃g‖x‖², 2∫(1 − τ)τ dτ = 1/3, bound the form of the pencil at φ⁰ + δ by that of the matrix above, with μ|δ|² ≤ μ|h|². With the term μ|δ|²(Θ₁/w + w) the matrix is convex in δ by (5), its largest eigenvalue is a convex function, and that is largest at a corner. So the form is negative definite on an n-dimensional space. ∎

**Theorem 4 (above).** Let X have q > n columns, XᴴMX = 1, XᴴKX = Θ diagonal, R = KX − MXΘ, θ_q < t, and let K − tM + rE have at most q negative eigenvalues, r ≥ 0. Put

    η = (1 + r/w)²Σ_i‖R_i‖²_{E⁻¹}/(t − θ_i − r(θ_i/w + w)) + r,      κ = [w(t − s) − η(w² + s)]/(w² + t) − c_N − μ|h|²g,

X₂ the last q − n columns, G_j = X₂ᴴ i[N, J_j]X₂, Z_j = i[N, J_j]X₂ − MX(Xᴴ i[N, J_j]X₂), ρ² = Σ‖R_i‖²_{E⁻¹} over these columns. If κ > 0 and for some ϑ > 0

    λ_min( Θ₂ − s + Σδ_jG_j − (1 + ϑ)/κ · Σδ_jδ_kZ_jᴴE⁻¹Z_k − (1 + 1/ϑ)ρ²(1 + μ|h|²g/w)²/κ − μ|h|²g(Θ₂/w + w) ) > 0

at the corners of B, then λ_{n+1}(φ⁰ + δ) > s for all δ ∈ B.

*Proof.* It is enough that the form of N(φ⁰ + δ) is positive on {x : X₁ᴴMx = 0}, a space of codimension n; its vectors are x = X₂c + z with XᴴMz = 0.

*What is known of z.* Let A = K − tM + rE. On the span of X and z, A has at most q negative eigenvalues; XᴴAX = Θ − t + r(Θ/w + w) =: −D is negative definite of order q, and XᴴAz = (1 + r/w)Rᴴz because XᴴMz = 0. So the Schur complement zᴴAz + (1 + r/w)²zᴴRD⁻¹Rᴴz is not negative, whence zᴴKz ≥ t zᴴMz − η‖z‖². Among all pairs (zᴴKz, zᴴMz) with this property and given ‖z‖, zᴴ(K − sM)z is least where equality holds: it is at least [w(t − s) − η(w² + s)]/(w² + t) · ‖z‖².

*The change with δ.* In (4) the term of first order is at least −c_N‖z‖² on z; on X₂c it is Σδ_jcᴴG_jc; mixed it is 2Re Σδ_jcᴴZ_jᴴz, where the part of i[N, J_j]X₂ along MX drops out. The term of second order of the whole x is at least −μ|h|²g‖x‖² by (5), and ‖x‖² = cᴴ(Θ₂/w + w)c + ‖z‖² + 2Re cᴴR₂ᴴz/w. The remaining mixed term is 2Re cᴴR₂ᴴz, at most 2ρ|c|‖z‖. Altogether

    form ≥ cᴴ[Θ₂ − s + ΣδG − μ|h|²g(Θ₂/w + w)]c − 2(‖ΣδZc‖_{E⁻¹} + ρ(1 + μ|h|²g/w)|c|)‖z‖ + κ‖z‖²,

minimise over ‖z‖ and use (x + y)² ≤ (1 + ϑ)x² + (1 + 1/ϑ)y². The matrix is affine minus a positive quadratic form in δ, so its least eigenvalue is concave and least at a corner. ∎

The number q is confirmed by the signs of the pivots of a factorisation LDLᴴ of K − tM (Sylvester); r covers the error of that factorisation. A wave missed by the iteration makes the count larger than q and the box is not accepted.

## 7. All phases

Boxes that pass are kept, others are halved. ω(−φ) = ω(φ), and ω(gφ) = ω(φ) for every signed permutation g of the axes that maps the medium onto itself up to a translation, preserves the metric of the lattice and the law of the material; one box of each orbit is enough. That the images of the boxes fill the zone is checked in integers.

**Theorem 5.** Let a cover prove λ^c_n(φ) < α² for a conforming pencil and another λ_{h,n+1}(φ) > β² for the bounding pencil with s̄ ≥ β². If α < β, no wave of the medium of any direction has a frequency in [α, β].

*Proof.* λ_n ≤ λ^c_n < α², and λ_{n+1} ≥ min(λ_{h,n+1}, s̄) ≥ β² with λ_{h,n+1} > β². ∎

**Cost.** Two things limit a box. Far from an extremum κ > 0 asks for c_N < w(t − s)/(w² + t) ≈ √t − √s: a wave above the q known ones must not be able to come down to √s at the largest wave speed. This gives about (2πc_max√d/(√t − √s))^d/|group| boxes, whatever the tolerance; in space, where the waves lie dense, it is the larger part of the cost. Near an extremum the loss of the tests is of second order in h, with constants that are not those of the band; as long as they are of the same size, the boxes there shrink with the square root of the tolerance and so does the region where they have to be small. Their number then grows only with the depth of the division if the extremum is a point, and like tol^−½ where it is a flat ridge. Measured: 83, 105, 124 problems for 0.5, 0.1, 0.02 % of ω (E2) and 92, 128, 171, 249 for 4, 2, 1, 0.5 % (E1). A test that only knows a slope needs boxes of size proportional to the tolerance.

## 8. Design

Let γ(x; φ, ψ) be the relative gap between the upper bound of ω_n at φ and the lower bound of ω_{n+1} at ψ for the design x. The gap of the medium is at least the minimum of γ over φ and ψ, a semi-infinite max–min problem. By Danskin's theorem its derivative, where the minimisers are unique, is that at the minimisers; the eigenvalues have the derivatives

    ∂λ/∂E_T = xᴴK̂x h^{d−2} + λρh^d · 2η/((1 − η)²E) · xᴴR̂x,       ∂λ/∂ρ_T = −λh^d ( |x_T|² + 2/(1 − η)² · xᴴR̂x ),

R̂ the bracket of (2). The phases are looked for anew for every design (a grid, then ascent along the slopes): a heuristic, so that the value during the design is a bound of the gap *at these phases*. The proof of section 7 closes that at the end; its mesh error is the one the design was made with, not a new one.

## 9. What is not proven

* That the bounds converge, and at which rate. Orders 3.9 to 4.2 are measured for uniform media; with corners of stiff inclusions less.
* Rounding. The count carries a bound of its error; the element matrices have a relative room of 1e-10; the projected matrices and constants have none but the margin 1e-9. The margins of the boxes are 1e-5 to 1e-2. Interval arithmetic would close this: every step is a factorisation, a product or an eigenvalue problem of a small matrix.
* Anything about media with curved boundaries, damping, large amplitudes or finite size.
