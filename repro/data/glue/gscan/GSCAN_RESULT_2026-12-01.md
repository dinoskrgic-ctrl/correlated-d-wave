# Option 1: vary the coupling, not the mass (2026-12-01)

Files: `gscan.py` (new critical-point saddles + O_x/O_y eigenvalue), `analyze_gscan.py` → `gscan_results.txt`,
`gscan.png`, raw `scan_*.jsonl`, `q_gscan.jsonl` (unchanged `q_xi.py`), saddles `G*_R.npz`.

## Setup
- 9 new critical-point ladders (δ = 0, ℓ = 1, ξ = 0, J = t, r0 = 0.45, n = 0.80; the PRB constants and mass lock) at
  G² = 2, 3, 4.5, 6, 9, 12, 18, 24, 36. T = 0.04 → 0.005t (74 → 9 K).
- Check: the new driver reproduces the existing G² = 12 ladder (λ_d at every T to all printed digits).
- On these saddles λ_d(c) = c·λ_d(1) exactly, so one run gives every c.

## Results
| G² | λ (13 K) | A₁ | Q (13 K) | Tc at c = 0.5 / 0.574 / 0.7 / 1 (K) |
|---|---|---|---|---|
| 2 | 0.71 | 1.2 | 12.1 | 0.5x / 1.1x / 2.8x / 11.2 |
| 3 | 1.00 | 1.8 | 12.0 | 1.5x / 2.8x / 6.3x / 19.8 |
| 4.5 | 1.41 | 2.8 | 11.9 | 3.1x / 5.4x / 10.8 / 29.6 |
| 6 | 1.79 | 3.7 | 11.8 | 4.4x / 7.3x / 14.0 / 36.6 |
| 9 | 2.50 | 5.5 | 11.7 | 6.1x / 9.7 / 17.9 / 45.6 |
| 12 | 3.17 | 7.3 | 11.5 | 6.9x / 11.0 / 20.0 / 50.5 |
| 18 | 4.41 | 11.1 | 11.3 | 7.5x / 11.8 / 21.5 / 55.1 |
| 24 | 5.56 | 14.9 | 11.2 | 7.5x / 11.8 / 21.5 / 56.3 |
| 36 | 7.67 | 22.2 | 11.0 | 6.9x / 11.0 / 20.3 / 55.1 |

(x = extrapolated below 9 K.) A₁ ∝ λ^1.22.

1. **Q stays put.** It moves only from 12.1 to 11.0 while the coupling changes 18× and A₁ changes 18×. This is an
   independent check of the Q paper's central claim (the coupling enters only through a logarithm). It is also a
   prediction: if the coupling is what changes on overdoping, the measured Q should stay roughly constant across
   p ≈ 0.21-0.26.
2. **Tc now falls with A₁.** Unlike detuning, weaker coupling takes Tc to zero together with the T-linear slope.
   Qualitatively that is Yuan's behaviour.
3. **But it is not a clean power law.** The local exponent d ln Tc / d ln A₁ runs from about 1.4 at weak coupling
   down to 0 at strong coupling, where Tc saturates. At c = 1, a fit over the whole scan gives p = 0.52, but that is an
   average over the curvature, not a law. At the c that gives 11 K near LSCO's A₁ ≈ 5.4 (c ≈ 0.57-0.6), the local
   exponent between A₁ ≈ 2 and 5.5 is about 0.8-1.1, and those Tc are extrapolated below 9 K. Yuan's 0.5 is not
   reproduced.
4. **The Allen-Dynes √λ idea fails for this bath.** At strong coupling Tc saturates (λ⁰), it does not grow as λ^0.5.
   The critical bath's pair breaking grows as fast as its attraction. That matches the known saturation of Tc in
   Yukawa-SYK at strong coupling.

## Reading
- Changing the coupling is the right kind of knob: Tc and A₁ vanish together, and Q stays constant (testable).
- The shape is wrong: Tc(A₁) saturates in exactly the strong-coupling window where LSCO sits (A₁ ≈ 5), and it is too
  steep below that. A Yuan-like 0.5 would need Tc still growing at A₁ ≈ 5-20. In this model the pair breaking stops that.
- Where LSCO sits: A₁ ≈ 5.4 corresponds to G² ≈ 9. There Tc = 11 K needs c ≈ 0.6, consistent with the δ scan.

## Caveats
- Large-N Eliashberg; Nd-LSCO band; Tc below 9 K extrapolated. Q here is at δ = 0 (11-12). The Q-allowed δ = 0.01-0.02
  gives 8.8-9.9 (O_x/O_y note).
- λ is the q_xi mass-enhancement value at 13 K (it includes the log). It is not the optical plateau λ of v13.
- Yuan's A₁ is a sheet-resistance slope in electron-doped LCCO films; only the exponent is compared.
