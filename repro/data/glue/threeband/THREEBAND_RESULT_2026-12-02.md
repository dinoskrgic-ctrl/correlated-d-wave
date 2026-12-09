# Three-band check of "flavor-protected" O_x/O_y pairing (2026-12-02)

Files: `band3.py` (Emery band), `ysyk3.py` (large-N Eliashberg with orbital-resolved local random couplings),
`analyze3.py` → `threeband_results.txt`, `oxygen_rich_tc.txt`, raw `r_*.jsonl`, `d0_*.jsonl`. 152 saddles.

## Model
- Emery band: t_pp = 0.5 t_pd, Δ = 2.5 t_pd (main) and Δ = 0 (oxygen-rich bound); p = 0.24.
- Energies in units of the lowest band's t_eff, mapped to 160 meV as in the one-band runs.
- Same critical boson, J and mass lock (r0 = 0.45) as the PRB.
- Random local couplings, all spin-like: Cu density (the one-band YSYK analogue); the O_x-O_y bond; or a mix with share
  c on the O bond.
- Gap: local B1g amplitude Φ_Ox = −Φ_Oy, against A1g; with an on-site O repulsion U_p (instantaneous).

## Validation
- Cu-only coupling: isotropic Planckian rate (Γ/T = 7.8 at G² = 12, vs A₁ = 7.3 in the one-band model) and exactly
  zero d-wave.
- The O_x-O_y bond coupling selects d over s (s is repulsive in every run).

## Results
| Band (O share at FS) | Coupling | Γ/T at 13 K | λ_d at 13 K | antinode/node | Tc (U_p = 0 / ≈ 2 eV) |
|---|---|---|---|---|---|
| Δ = 2.5 (25% O) | c = 0.6 | 1.5-22 | 0.03-0.11 | 1.03 | none |
| Δ = 2.5 | O bond only | 1.0-15 | 0.15-0.54 | 0.82-0.85 | < 0.5 K |
| Δ = 0 (54% O) | c = 0.6 | 2.2-18 | 0.25-0.58 | 0.99-1.00 | none |
| Δ = 0 | O bond only | 2.1-17 | 0.46-0.93 | 0.84-0.96 | 0.4-7.7 K / 0.2-4.0 K (extrapolated) |

One-band projection, for comparison: c = 0.6 gives λ_d = 0.99 at 13 K and Tc ≈ 11 K at the same rate.

## What this means
1. **The one-band projection overestimated the pairing by roughly 3-10×.** It treated the Fermi-surface states as
   100% oxygen. In the three-band model they carry 25-54% O weight. The O-bond vertex enters the pairing as the square
   of that weight, while the Cu part of the coupling still adds scattering and pair breaking.
2. Even in the most favourable case (O-rich band, all random coupling on O bonds, no U_p), Tc ≲ 2-8 K. That is
   extrapolated and below 11 K. It still saturates with coupling.
3. With all the coupling on O bonds, the rate becomes node-heavy (antinode/node 0.82-0.96). ADMR sees the opposite
   (1.32 ± 0.23).
4. An on-site O repulsion of about 2 eV roughly halves Tc.

**Verdict:** as the main d-wave glue, flavor-protected O_x/O_y pairing does not survive an explicit three-band
treatment with uncorrelated orbitals. The one-band c ≈ 0.55 result was an artifact of the projection.

**Remaining loophole:** strong Cu correlations (U_d, Zhang-Rice). There the doped holes are O-dominated and the
quasiparticle O weight could approach 1. The Δ = 0 run (54% O) is the closest proxy available here, and it still falls
short. A correlated (slave-boson or DMFT) three-band treatment would be needed to close this.

## Caveats
- Large-N Eliashberg; the ladder stops at 13 K, so Tc below that is extrapolated.
- U_p is treated as an instantaneous term with no pseudopotential renormalization.
- Single-particle anisotropy proxy; Q not computed for the three-band runs.
