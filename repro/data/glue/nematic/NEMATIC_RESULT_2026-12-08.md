# Retest of an earlier rejected candidate: isotropic random bath + small-q B1g nematic share (2026-12-08)

Inputs: the 65 nematic saddles and their existing per-saddle results (`knob_survey/boson_test/*.zip`, unpacked here).
ADMR: `r2_joint2.py`, model M2p (fixed T-linear amplitude, the model's own angular profile), published Nd-LSCO
data. Profiles for ℓ between 0.75 and 1 are linear interpolations of the saddle profiles (ξ_L = 0.65a).

| ℓ (random share) | AN/N | ADMR χ² | Q (13 K) | narrow-term slope (data −0.01 ± 0.20) | d-wave Tc |
|---|---|---|---|---|---|
| 1.0 | 1.20 | 1.053 M | 9.58 | +0.13 | 2.6 K (extrapolated) |
| 0.95 | 1.62 | 1.122 M | ≈ 8.6* | ≈ +0.46* | ≈ 5 K* |
| 0.9 | 2.14 | 1.259 M | ≈ 7.6* | ≈ +0.79* | ≈ 7 K* |
| 0.85 | 2.79 | 1.461 M | ≈ 6.6* | ≈ +1.1* | ≈ 9 K* |
| 0.8 | 3.63 | 1.723 M | ≈ 6.4* | ≈ +1.5* | ≈ 12 K* |
| 0.75 | 4.75 | - | 5.62 | +1.79 | 14.8 K |
| reference: cos²2φ form | 1.2-1.4 | 0.995 M | | | |
| reference: isotropic | 1.00 | 1.126 M | | | |

\* Linear interpolation between the ℓ = 0.75 and ℓ = 1 grid points.

## Verdict
- **Excluded.** Every nematic share above about 5% makes the ADMR angular fit worse, and the χ² rises steeply. The profile
  is not cos²-like: the uniform nematic part is sharply antinodal (it is the narrow term, and it grows with T).
- **The intended mechanism does operate.** The forward static fluctuations don't break pairs, so Tc does rise with the
  nematic share (2.6 → 14.8 K). But 11 K needs ℓ ≈ 0.8. There, AN/N ≈ 3.6, the narrow-term slope ≈ 1.5 (7σ),
  Q ≈ 6.4 (2.3σ low) and the ADMR χ² is +0.7 M worse than isotropic.
- ADMR's preferred cos² shape is a broad, gentle anisotropy. The nematic share's anisotropy is narrow and steep, so it
  is the wrong kind of cos²-like.

## Status of all candidates after the shape tests
- **Fits ADMR's shape:** only the correlated AF random profile (ξ_L ≈ 0.7a), a broad monotonic rise. It still gets η > 1
  and Tc ≈ 4 K.
- **Now excluded by shape:** the loop pattern and the nematic share.
- **Still the only route to 11 K without breaking ADMR:** a pairing sector that adds no T-dependent antinodal rate, the
  two-sector model with LSCO's J ≈ 110-140 meV. Its doping link (a ≈ 1) and η remain open.
