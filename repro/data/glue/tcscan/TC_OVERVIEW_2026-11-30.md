# Tc overview over every correlated-YSYK saddle, with Q as the benchmark (2026-11-30)

Figure: `tc_overview.png`. Tables: `analyze_tier1.txt` (all 136 configurations), `admr_narrow.txt`, `configs.json`, `yuan.json`.
Scripts: `run_q.sh` (unchanged `q_xi.py` on all 958 saddles), `analyze.py`, `plot.py`; narrow-term test with the unchanged
`admr_glue.py`. Status: Q done for the 9-19 K saddles (438 of 958). The 26-74 K saddles are still running; they refine
A₁ but change no conclusion below.

Checks: Tc reproduces the PRB tables (ℓ = 0.5, ξ = 0.7: 11.3 vs 11.2 K; ℓ = 1, ξ = 1: 10.7 vs 10.6 K; QCP family
l1x1 at δ = 0.09: 9.69 vs 9.69 K). The narrow-term slope at ℓ = 0.5 reproduces tc_prediction (5.64 vs 5.6).

**Update 23:05 (all 958 saddles done, `analyze_full.txt`).** The Q, anisotropy and narrow-term cuts and every Tc are
unchanged: the same survivors at ≈ 4 K. Adding the 26 K point to the A₁ fit (9-26 K instead of 9-19 K) changes the
exponents: p = 0.69 (ℓ = 0), 0.66 (ℓ = 0.5), 0.90 (ℓ = 1, ξ = 0.7a), 0.60 (ℓ = 1, ξ = a), all ± 0.03-0.13. **The
exponent depends on the fit window, so "close to Yuan's 0.5" should be read as "0.5-0.9, window-dependent".** The
directly solved, near-critical exponents stay flat (0.09-0.17). The table below is the 9-19 K version.

## 1. Yuan test: Tc against the T-linear slope A₁ when the bath is tuned away from criticality
Detuning δ (bare boson mass) stands in for overdoping: A₁ and Tc both fall.

| Family | p in Tc ∝ A₁^p, all δ | p, directly solved Tc only (≥ 9 K) | Q at 13 K, δ = 0 → 0.09 |
|---|---|---|---|
| ℓ = 0 (uniform) | 0.64 ± 0.03 | 0.51 (9 pts) | 3.5 → 3.7 |
| ℓ = 0.5, ξ = 0.7a | 0.57 ± 0.05 | 0.16 (6 pts) | 7.0 → 5.3 |
| ℓ = 1, ξ = 0.7a | 0.66 ± 0.06 | none (all extrapolated) | 12.8 → 6.9 |
| ℓ = 1, ξ = a | 0.50 ± 0.05 | 0.08 (6 pts) | 11.8 → 6.9 |
| Yuan et al. 2022 (LCCO films) | ≈ 0.5 | | |

- **Over the full detuning range the model gives p = 0.50-0.66, the same size as Yuan's 0.5.** This came out with
  nothing tuned to it.
- **But the agreement comes from the extrapolated tail (Tc < 9 K).** Where Tc is solved directly, near the critical
  point, the strange-metal families have nearly flat Tc (p ≈ 0.1-0.2) while A₁ falls threefold. Saddles below 9 K
  (T = 0.002-0.004t) would settle whether the 0.5 is real. That is the one new computation this needs.
- **Q works as a doping ruler.** Q falls fast with detuning, from 11.8 to 6.9 by δ = 0.09. The measured 9.4-9.8 pins
  the sample to δ ≲ 0.02-0.04, i.e. to the critical point, consistent with p = 0.24 ≈ p*.

## 2. Q and ADMR as reality checks on every near-critical configuration (δ ≤ 0.04)
Three cuts, applied in turn:
1. Q at 13 K in 8.0-11.2 (9.4-9.8 ± 1.4): 30 configurations, Tc 1.6-15.7 K.
2. Random-part antinode/node in 1.09-1.55 (ADMR 1.32 ± 0.23): 8 configurations remain, Tc 4.0-11.2 K. Two reach
   11 K: (r0 = 0.15, ℓ = 0.5, ξ = 0.7a) at 11.2 K, and (n = 0.90, ℓ = 0.5, ξ = 0.7a) at 11.1 K.
3. ADMR narrow-term slope (data −0.01 ± 0.20):
   - every ℓ < 1 survivor fails: 1.65 (n = 0.90), 1.9-2.3 (ℓ = 0.75), 5.6 (ℓ = 0.5);
   - r0 = 0.15 fails worst: the hot-spot rate dominates and the two-term fit breaks down (slope +127);
   - only ℓ = 1 passes (0.26).

**Survivors: only the all-random bath, ℓ = 1, ξ_L ≈ 0.7a, at δ = 0.01-0.04, with Tc ≈ 4.0 K (extrapolated).** This
holds across every coupling, filling, r0, ℓ and ξ_L that was run. Every route to 11 K in the saddle set breaks one
ADMR test: either uniform glue (the narrow term) or a long ξ_L (the anisotropy).

## 3. What this means for the glue
- The full scan upgrades the earlier statement from "a few hand-picked points" to "the entire saddle set". Within
  this model, the data-consistent normal state gives Tc ≈ 4 K.
- The shortfall is in d-wave eigenvalue, about 0.65 versus 1 at 13 K. Closing it needs a d-wave attraction that adds
  no T-growing antinodal rate. That is the same conclusion as before, now without loopholes inside the saddle set.
- The Yuan-like exponent emerging from the model is encouraging for "scattering and pairing share an origin". It is
  not yet evidence, because it rests on extrapolated Tc.

## 4. Caveats
- Q is evaluated at 13 K; the measured B comes from 2-10 K. The model's Q drifts by a few % per decade.
- The n = 0.90 point is compared with the measured Q computed on the n = 0.80 band. A fair test needs the measured Q
  on the n = 0.90 band.
- r0 = 0.15 is below the 0.26-0.67 window that R_opt requires for a random local bath (BATH_PINPOINT §1).
- A₁ is the rate slope in band-mass units (k_B/ħ), from Γ = A₁T + A₂T² over 9-19 K, with no ρ₀ because the model is
  clean. Yuan's A₁ is a sheet-resistance slope. Only the exponent is compared.
- Large-N Eliashberg and Boltzmann transport; Nd-LSCO band and Tc0 = 20.2 K. The narrow-term test was run on the 7
  configurations that passed cuts 1-2. ℓ = 1 is taken as passing on the basis of the δ = 0.02 run (0.26) and
  tc_prediction (0.13-0.27).
