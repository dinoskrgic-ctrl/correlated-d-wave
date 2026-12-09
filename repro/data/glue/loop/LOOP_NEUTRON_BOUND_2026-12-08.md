# Neutron bound on a slow random loop-current (orbital-moment) bath, LSCO x = 0.22 (2026-12-08)

Script: `scripts/hide_orb.py`. It is identical to `hide.py` (detailed balance, instrument removed, all ~520 runs)
except that the hidden slow component (arctan(ω/0.45T), the transport shape) carries an orbital form factor
Φ(Q) = [2J₁(QR)/(QR)]², normalised at the first-zone (½,½) |Q|. R = 1.35, 1.9, 2.7 Å spans O-O loops up to the Cu₄ plaquette.
Check: R = 0 reproduces `cl/hide.txt` exactly. Outputs: `reduced_x022/cl_orb/`.

## Physical fit: one amplitude for all energies, with the plateau fixing the ω/T shape
Share of the 26 K first-zone sample level, on top of the fast tanh continuum:

| R | share at 3.25 meV | 2σ upper |
|---|---|---|
| 1.35 Å | −0.073 ± 0.038 | < 0.003 |
| 1.9 Å | +0.024 ± 0.033 | 0.09 |
| 2.7 Å | +0.046 ± 0.018 | 0.08 (2.5σ hint) |

When the amplitude is left free per energy, the shares change sign from negative at 2-3 meV to positive at 4-6 meV. That
is not a physical (positive, ω/T-shaped) component. It is the strongly Q-structured form factor absorbing shape
residuals, so the large per-energy Δχ² does not count as a detection.

## Reading
- A slow, randomly patterned orbital-moment bath is at most about 8-9% of the low-T sample level at 2-6 meV (2σ),
  for every loop size. For plaquette-size loops there is a 2.5σ hint at about 5%.
- This does not exclude the loop bath. Orbital moments of about 0.05-0.1 μ_B (the size reported for q = 0 loop order)
  give cross sections of order (0.1/0.5)² ≈ 4% or less of a Cu-spin-scale signal. So the bath is allowed to be
  this dark.
- Testable: polarized neutrons (orbital versus nuclear separation), or more statistics at |Q| < 2 Å⁻¹ where Φ is
  largest, would turn the 2.7 Å hint into a detection or a firm bound.
