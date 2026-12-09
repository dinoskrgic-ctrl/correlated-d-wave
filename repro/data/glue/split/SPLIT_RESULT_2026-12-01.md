# Coupling random dynamically, correlated statically (2026-12-01)

Files: `split.py`, `analyze_split.py` → `split_results.txt`; 175 new saddles (ξ_s = 0, 0.7, 1.5, 3, 6a × G² = 2-36).

## Model
- Ω ≠ 0 channel: local random coupling (YSYK), unchanged.
- Ω = 0 (static, thermal) channel: correlated over ξ_s, in both Σ and the gap. Boson damping unchanged.
- O_x/O_y separable share c = 0.6 (and c = 0 as a control).
- Check: ξ_s = 0 reproduces the earlier ladder exactly (λ_d = 0.6 × 1.651 at 13 K).
- A₁ proxy: Fermi-surface single-particle Γ/T at 13 K, scaled to the transport A₁ with the ξ_s = 0 ratio (0.88).
- Anisotropy: antinode/node of −Im Σ(iπT), a single-particle proxy for the ADMR ratio.

## Results
| ξ_s | antinode/node | Tc at A₁ ≈ 6 (K) | local p: low A₁ → high A₁ |
|---|---|---|---|
| 0 | 1.00 | 11.3 | 2.2, 0.96, 0.32, −0.13 |
| 0.7a | 1.16-1.32 | 24.2 | 2.1, 0.89, 0.31, −0.15 |
| 1.5a | 1.9-4.0 | ≈ 25 | 2.2, 1.16, 0.53, 0.01 |
| 3a | 2.5-8.3 | ≈ 22 | 2.5, 1.42, 0.69, 0.11 |
| 6a | 2.8-12 | ≈ 22 | 2.7, 1.54, 0.73, 0.13 |

- With c = 0 there is no d-wave Tc at any ξ_s. Static correlation alone does not pair.
- **Static correlation raises Tc** (×2 at 0.7a) but **does not fix the shape.** The saturation stays, and the turnover
  moves only slightly. The static (π,π) thermal scattering becomes d-pairing, but it also grows with coupling.
- **ADMR cuts it off fast.** ξ_s = 0.7a stays within ADMR (1.16-1.32 against 1.32 ± 0.23). ξ_s ≥ 1.5a gives
  hot-spot anisotropy of 2-12, which is excluded.
- At ξ_s = 0.7a, 11 K at LSCO's A₁ needs a smaller O-bond share (c ≈ 0.4 by scaling, not run), but the curve shape is
  the same as for ξ_s = 0.

## Reading
Making the static fluctuations long-range correlated turns them from pair breakers into partial pair formers. That
raises Tc, but it cannot stop the turnover. The turnover is set by the overall growth of thermal scattering with λ,
and as ξ_s grows the price is antinodal anisotropy that ADMR forbids. Within ADMR-allowed ξ_s, Tc(A₁) keeps the same
universal shape: local p ≈ 0.3-0.9 around LSCO and a peak at A₁ ≈ 2× LSCO.
Caveats: the anisotropy is a single-particle proxy (ADMR needs the Boltzmann profile); Q was not recomputed for the
split kernel; large-N Eliashberg.
