# Model side of the AF link: why a = 1, and what it is not (2026-12-08)

## 1. The bath's own AF correlation cannot be the glue (computed, `boson_W.txt`)
The critical boson's static AF weight is W_b = D(Q, 0) = 1/M2. Along the coupling scans at 13 K, the mass lock
M2 = r0 γ T with γ ∝ G² gives:
- W_b = 235 → 20 for G² = 2 → 36 (ξ = 0), and 129 → 18 for G² = 3 → 36 (ξ = 0.7a): W_b ∝ (G²)^−0.9.
- A static glue made from it, ∝ G²·W_b, therefore scales as (G²)^≈0.1, i.e. a ≈ 0.1. That is close to independent
  sectors, which give the anti-Yuan trend.
- So the critical mode's AF correlations get weaker as the bath gets stronger (stronger damping means a larger thermal
  mass). The glue has to be a separate, non-critical AF correlation. This is the same conclusion as the ξ_L-pairing
  saturation, reached by a different route.

## 2. A local-moment two-sector model gives a = 1 from one assumption
H = H_band + Σ_r δJ_K(r) ψ†σψ(r)·S_r + J Σ_⟨ij⟩ S_i·S_j, with local-moment density n_m(p) and random Kondo couplings
δJ_K (zero mean, variance δJ_K²). This is the random Kondo/Yukawa construction of Sachdev's review (arXiv:2508.20164).
- **Bath (large-N, random coupling).** The electrons scatter off moment fluctuations. The Yukawa variance seen by the
  electrons is G² ∝ δJ_K² n_m, which gives the T-linear rate and a coupling-free Q (normal state as in the saddles).
- **Glue (large-N Sp(N), bond channel).** J pairs the singlet-forming moments, and the electrons inherit the d-wave
  bond pairing through the uniform part of the Kondo coupling. To leading order the static d-wave attraction is
  V ∝ J·n_m, the density of singlet bonds.
- **Link.** If δJ_K and J do not depend on doping, both scale with n_m(p), so V ∝ G², which is a = 1.
- **Doping.** n_m falls on overdoping (moments are screened or delocalized), so A₁, the glue and Tc all fall, and the
  ratio W/A₁ stays constant.

## 3. Status
- Shown numerically (earlier runs): with a = 1 and LSCO's J, Tc ≈ 13.5 K at LSCO's A₁, rising with A₁ (p ≈ 0.3-0.46).
- Argued, not computed: V ∝ J n_m at large N. A self-consistent Sp(N) mean-field over the moments, with the Kondo
  hybridization fixed, is the next solve. It would turn "∝" into a number and check whether the uniform-Kondo transfer
  of pairing to the electrons adds its own n_m dependence (which would move a away from 1).
- Prediction for experiment: W(p)/A₁(p) is constant across overdoped LSCO, where W is the low-energy local spin weight.
