# Theory: the largest response of a part in a band of frequencies

Derived on 26 December 2026 for this line. Notation and Theorems 1 to 5: [../01_certified_band_gaps/THEORY.md](../01_certified_band_gaps/THEORY.md). Code: `src/toporlogy/fem/pixel_structure.py`, `src/toporlogy/fem/pixel_response.py`, `src/toporlogy/solvers/moment_bounds.py`; the scatter also in `src/toporlogy/fem/resonance.py`. No search of the literature was made for the statements of this file (the allowance of the day was used up); what is said about relatives is from memory and has to be checked.

## 1. The question

Ω is a union of solid pixels in a box, V the fields of finite energy on Ω that vanish on the held sides, a and b as in section 1 there, f a load: f(v) = Σ_T∫_T F_T·v + Σ_S∫_S t_S·v, constant in a pixel and on a side (a moving base is F = −ρ × its acceleration). 0 < λ₁ ≤ λ₂ ≤ … are the squares of the natural frequencies, φ_j the modes with b(φ_j, φ_j) = 1, f_j = f(φ_j). Without damping the work of the load on the motion it causes is

    G(s) = f(u_s) = Σ_j f_j²/(λ_j − s),        a(u_s, v) − s b(u_s, v) = f(v) for all v ∈ V.

N(s) is the number of λ_j below s.

A mesh gives another G, with other poles; near a resonance the two have nothing in common. The question is what can be said about the part itself.

## 2. Two solutions enclose the response, also above resonances

Λu are the moments of u of section 2 there, without those of held sides; f(u) = f̂ᵀΛu, because f is constant in pixels and on sides. Let Z_s = Σ_TZ_T be a form on the moments with (1), A_s the matrix of a − sb on a space V_c ⊂ V of conforming elements, f_c the load on it.

**Theorem 6.** Let s ≥ 0 be no eigenvalue, Z_s and A_s regular, n₋(Z_s) = n₋(A_s) = N(s). Then f_cᵀA_s⁻¹f_c ≤ G(s) ≤ f̂ᵀZ_s⁻¹f̂.

*Proof.* For τ ∈ ℝ let N(s; τ) be the largest dimension of a subspace of V on which q_τ(u) = a(u, u) − s b(u, u) − τf(u)² is negative definite. For a regular symmetric matrix A, det(A − τff ᵀ) = det A·(1 − τfᵀA⁻¹f), so that as τ moves away from 0 one eigenvalue changes its sign, once, at τ = 1/(fᵀA⁻¹f), if this has the sign of τ:

    n₋(A − τffᵀ) = n₋(A) + [τ > 0 and τ·fᵀA⁻¹f > 1] − [τ < 0 and τ·fᵀA⁻¹f > 1].                                       (6)

The same holds for q_τ and G(s): on V the form a − sb + cb is coercive for large c and V is compactly embedded in L², so that q_τ has finitely many negative directions, and V = span(u_s) ⊕ ker f is orthogonal for all q_τ if G(s) ≠ 0, with q_τ(u_s) = G(1 − τG); for G(s) = 0 no eigenvalue of q_τ passes 0.
Because (1) holds and f(u)² = (f̂ᵀΛu)², Theorem 1 applies to q_τ with the form Z_s − τf̂f̂ᵀ: N(s; τ) ≤ n₋(Z_s − τf̂f̂ᵀ). And n₋(A_s − τf_cf_cᵀ) ≤ N(s; τ), as V_c ⊂ V.
Suppose G > Ĝ = f̂ᵀZ_s⁻¹f̂. Take g ≠ 0 between them and τ = 1/g. If g > 0: τG > 1, so N(s; τ) = N + 1, while τĜ < 1, so n₋(Z_s − τf̂f̂ᵀ) = N, a contradiction. If g < 0: τG < 1, so N(s; τ) = N, while τĜ > 1, so n₋(Z_s − τf̂f̂ᵀ) = N − 1, a contradiction. The other inequality is the same with the roles exchanged. ∎

For s = 0 this is the pair of principles of the least potential and complementary energy. For s > λ₁ neither side is a minimum over anything, and the bounds hold because the counts agree. That they agree is known from the enclosures of the λ_j: for s between the upper bound of λ_N and the lower bound of λ_{N+1}, N ≤ n₋(A_s) ≤ N(s) ≤ n₋(Z_s) ≤ N.

For several loads the matrices FᵀA⁻¹F are ordered in the same sense, cᵀ(·)c for every c, as every combination is a load.

## 3. From points to a whole band

With damping, H(s) = Σ_j(f_j²/λ_j)h(1/λ_j; s), h(t; s) = 1/(1 + iη − st) for a loss factor η, 1/(1 − st + 2iζ√(st)) for a ratio ζ. Let ν be the measure with the weights f_j²/λ_j ≥ 0 at t_j = 1/λ_j. Known: supp ν ⊂ S = ∪_j[1/u_j, 1/l_j] ∪ [0, 1/l_{J+1}] from l_j ≤ λ_j ≤ u_j, and L_k ≤ ∫dν/(1 − x_kt) = G(x_k) ≤ U_k from Theorem 6 at points x_k with 1/x_k ∉ S, x₀ = 0 among them.

**Theorem 7.** If Σ_kc_k/(1 − x_kt) ≥ g(t) on S, then ∫g dν ≤ Σ_k max(c_kL_k, c_kU_k).  *Proof.* Integrate. ∎

The best c is the solution of a semi-infinite linear programme. It is solved with a few conditions, and those that are violated most are added until none is left on a fine grid. Then D(t) = Σc_k/(1 − x_kt) − g(t) is bounded from below cell by cell: a function lies above its chord on a cell of width w by at least −w²/8 · max D″, the first part of D″ is monotone on a cell term by term, and −g″ is bounded by hand; max over s of functions with this property has it too. What is missing is added to c₀, whose function is one; it costs that much of the static response, so that the grid has to be fine if the bound of a weak mode is to be sharp. So the bound is right for whatever c the solver returns.

**Corollary (a piece of the band).** For s₁ ≤ s ≤ s₂ take g_θ(t) = max over s of Re(e^{iθ}h(t; s)). The bounds b_θ of ∫g_θ dν in 16 directions put H(s), for all s of the piece at once, in the polygon {x : Re(e^{iθ}x) ≤ b_θ}. Its farthest point bounds |H| from above, its nearest one from below. With sⁿᐟ² (velocity, acceleration) as a factor the same holds.

**At a resonance.** Let p eigenvalues lie in a group [l, u] inside the band, and let W be a lower bound of their weight Σf_j²/λ_j (Theorem 7 with −1 on the group and 0 elsewhere). One of them has at least W/p. At s = λ_j all terms of Im H have the same sign and that of the mode itself is (f_j²/λ_j)/η, or /(2ζ). So the largest |H| in the band is at least W/(pη). This does not need to know where in [l, u] the peak is.

**A second load.** For the work H_fp of p on the motion under f the weights f_jp_j/λ_j have both signs; 4τH_fp = H_{f+τp} − H_{f−τp} gives polygons, and |H_fp|² ≤ ∫|h|dν_f · ∫|h|dν_p (Cauchy and Schwarz), with equality if one mode counts.

## 4. A modulus that scatters

If the modulus is σ times the nominal one everywhere, H(ω; σ) = H(ω/√σ; 1)/σ for loss factors and ratios that do not depend on the frequency. With ω′ = ω/√σ, ωⁿ|H(ω; σ)| = σ^{n/2−1}ω′ⁿ|H(ω′; 1)|. For fixed ω′ and n ≤ 2 the smallest σ with ω₋ ≤ ω′√σ ≤ ω₊ is the worst: σ₋ for ω′ ≥ ω₋/√σ₋, else (ω₋/ω′)². Hence

    max over σ and ω  =  max{ σ₋^{n/2−1} · max over [ω₋, ω₊]/√σ₋ of ω′ⁿ|H|,    ω₋^{n−2} · max over [ω₋/√σ₊, ω₋/√σ₋] of ω′²|H| }.

## 5. What it costs, and what limits it

Two real factorisations a point, 11 to 43 points for a band with one to three resonances, and some hundred small linear programmes. The distance of the bounds of G is of fourth order in the size of the pixels for smooth motions, of a lower one with corners. Near a resonance the error of λ_j is divided by the distance: with points at a distance of d and an error δ of λ_j about δ/d of the weight is lost. No quantity grows with 1/η, because the damped response is never computed on a mesh.

## 6. What is not proven, and what is missing

* Rounding, as in the first line: margins of 1e-9, no interval arithmetic.
* Damping that differs between materials or depends on the frequency. For a passive damping of any kind |H| ≤ G below the first resonance, as |fᵀ(A + iB)⁻¹f| ≤ fᵀA⁻¹f for A > 0, B ≥ 0; above it the measure ν does not describe the response any more. For lossy bodies at a fixed frequency there are minimum principles (Milton, Seppecher, Bouchitté, around 2009; from memory), which might take the place of Theorem 6.
* Derivatives of the bounds for a design. At a unique solution of the programme they are Σc_k∂G_k plus a term for the moving parts S (envelope theorem). Not done.
* Sharp bounds for modes that are hardly excited. What the two solutions leave open, U − L, may belong to any mode: a weight below (U − L) times the relative distance of the point to the resonance cannot be excluded, and at the resonance it counts 1/η times (measured in P1: 0.31 proven, 0.10 on fine meshes).
* The motion at a point of the surface. The work of a load on a patch is what is bounded; with patches that shrink the bounds go apart.
