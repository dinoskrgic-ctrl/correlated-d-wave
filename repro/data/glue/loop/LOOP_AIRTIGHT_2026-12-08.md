# Testing the random loop-current bath against existing data only (2026-12-08)

Files (this folder): `q_computed.txt`, `admr_M2p_*.txt`, `prof_loop*.json`, `profile_convergence.txt`. On the drive:
`reduced_x022/cl_orb/plain_orb_R*.txt`, `scripts/fit_orb.py`.

## 1. Q, computed rather than estimated: passes
- Method: Q ∝ transport slope / mass log, where the mass log is −d(Z−1)/d ln T on the Fermi surface (9-26 K).
  Calibrated on the on-site YSYK vertex (Q = 11.54 from the full q_xi calculation).
- Loop bath: **Q = 10.1-11.5** for α = 57-63° and G² = 6-12. The data give 9.4-9.8 ± 1.4, so it agrees within 1σ.
- The earlier shortcut "Q ≈ 11.5·w, η = w" (7.5-8.9) was wrong. The forward weighting lowers the mass log as well as
  the transport slope. So η is not settled by this vertex: the computed effective b is 1.0-1.15.

## 2. Neutrons, all three energy reps with an orbital channel: no slow loop component
- Detailed-balance fit (16 meV): a slow orbital component is ≤ 8-9% (2σ). The 2.5σ hint at R = 2.7 Å prefers slow
  shapes only weakly (K/σ 2.4-2.5 for r = 0.26-0.45, against 1.9 for 0.67).
- Plain fit, all reps (instrument not removed):
  - 16 and 6.8 meV: the orbital-shaped channel is +2.5 to +6.7σ, but it grows toward fast relaxation (largest at
    r = 2.2). That is the known fast continuum, or a low-angle instrument background, taking the Q-shape. It is not a
    transport-shaped bath.
  - 3.8 meV, the lowest |Q| where the orbital form factor is largest, and closest to the knee: negative
    (−0.4 to −2.7σ).
- **There is no evidence for a slow random loop-moment component.** That is consistent with the bath being dark, and
  equally with it being absent.

## 3. ADMR with the loop bath's own rate profile: fails
- Method: `r2_joint2.py`, model M2p, fixed amplitude, applied to the published Nd-LSCO data (14 curves,
  2544 points).

| profile | AN/N | χ² |
|---|---|---|
| cos²2φ form, A = 0.2-0.4 | 1.2-1.4 | 0.995-1.001 M |
| correlated AF, ξ_L = 0.7a | 1.38 | 1.050 M |
| isotropic | 1.00 | 1.126 M |
| loop α = 63° | 1.11 | 1.173 M |
| loop α = 60° | 1.21 | 1.220 M |
| loop α = 57° | 1.31 | 1.265 M |

- The loop profiles fit worse than isotropic, by Δχ² = +47k to +140k (≈ 120-360 scaled units at χ²/dof ≈ 390).
- **Why:** the loop rate is non-monotonic around the Fermi surface. It peaks near |cos 2φ| ≈ 0.6, dips at 0.8-0.9,
  and rises again at the antinode. ADMR wants a monotonic rise toward the antinode, which the AF profile and the
  cos² form both have.
- The shape is converged in the k-mesh and the smearing, and it is present at every α from 0 to 65°. It belongs to the
  plaquette-current vertex on this Fermi surface, so changing α cannot fix it.
- Quoting only AN/N hid this. AN/N matched, the angular shape does not.

## Verdict
The random loop-current bath, in the one-band form tested (plaquette and diagonal bond currents), is **excluded by
the published ADMR angular shape**, even though its AN/N, Q and Tc looked right.

What remains open:
- A three-band loop pattern (O-Cu-O loops) has a different form factor and could give a monotonic profile. It would
  need to be built and tested the same way.
- The lesson for any candidate: test the full ADMR angular profile, not just AN/N. Among everything tried so far, the
  correlated AF random profile fits ADMR best, but it gives η > 1 and Tc ≈ 4 K.
