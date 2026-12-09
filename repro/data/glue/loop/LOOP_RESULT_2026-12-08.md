# Random loop-current bath: one bath for transport and d-wave pairing? (2026-12-08)

Files: `loop_ysyk.py` (one band, Nd-LSCO; random TR-odd plaquette-current Yukawa vertex; PRB boson dynamics and mass
lock), `sign_check.txt`, `loop_results.txt`, `loop_alpha_fine.txt`, raw `a*.jsonl`. About 300 saddles.

## Vertex
O_r = cos α · J_circ + sin α · J_diag (bond currents on a plaquette), random A_r between cells.

## Exact facts (`sign_check.txt`)
- For the TR-odd vertex, W_pp = −W to machine precision.
- The bath is therefore a pure pair breaker for s-wave (−1.00), like magnetic impurities. In the d-wave channel its
  pairing-to-scattering ratio is +0.97 (α = 0), +0.93 (30°), +0.76 (57°), 0 (90°).
- That is the largest d-wave ratio of any random-coupling bath tested in this project: on-site 0, O_x/O_y ≈ 0.4-0.7,
  correlated AF below 1 and saturating.

## Self-consistent saddles, 13 K
- A₁ = transport slope = 0.88 · w · Γ_sp/T. η = w. Q estimated as 11.5·w (the local isotropic bath has Q = 11.5, b = 1).
- Tc is from the bath alone, with no AF glue.

| α | AN/N | η = w | Q (est.) | Tc at A₁ ≈ 4.5-5.5 |
|---|---|---|---|---|
| 0 | 2.04 | 1.00 | 11.5 | > 70 K |
| 50 | 1.46-1.49 | 0.82-0.84 | 9.5-9.7 | ≈ 60 K |
| 57 | 1.25-1.30 | 0.74-0.75 | 8.5-8.7 | 34 K |
| 59 | 1.19-1.24 | 0.71-0.73 | 8.2-8.3 | 26 K |
| 61 | 1.13-1.18 | 0.68-0.70 | 7.9-8.0 | 18-19 K |
| 63 | 1.07-1.12 | 0.65 | 7.5 | 13 K |
| 65 | 1.01-1.06 | 0.62 | 7.1 | ≈ 5-9 K (extrapolated) |
| **data** | **1.33 ± 0.23** | **0.70-0.81** | **9.4-9.8 ± 1.4** | **11 K** |

## Reading
- **One bath, one angle, no glue parameter:** at α ≈ 60-62°, all four numbers sit within about 1-1.5σ.
  - AN/N ≈ 1.15-1.2.
  - η ≈ 0.67-0.70: lower edge of 0.70-0.81.
  - Q ≈ 7.7-8.2: about 1-1.5σ low.
  - Tc ≈ 15-19 K: about 1.5× too high.

  No earlier candidate came this close. Tc is exponentially sensitive to α, so it is the least robust of the four.
- **The tension runs one way.** Lowering Tc to 11 K (α ≈ 63°) also pushes AN/N, η and Q low. Adding the AF glue
  raises Tc further (α = 57°, J = 85 meV: 46 K). So in this model the loop bath should carry essentially all the
  pairing, with no extra glue.
- **Tc(A₁) at fixed α** is still nearly flat near LSCO's A₁ (local p ≈ 0-0.3), with the same saturation as before.
  Doping dependence still needs the bath weight itself to fade on overdoping (a ≈ 1 type link).

## Prior art and open checks
- d-wave pairing from loop-current fluctuations: Aji, Shekhter & Varma, PRB 81, 064515 (2010), clean and with Varma's
  conformal dynamics. Not checked in full. The random-coupling YSYK version, constrained by Q, η and ADMR, has not been
  found in the literature checked so far; a full literature search is still needed.
- Whether loop-current order exists in cuprates is disputed (q = 0 polarized neutrons, Bourges-Sidis; others don't see it).
- **Neutron check (possible with the existing LSCO data):** a random orbital-moment pattern scatters magnetically with an orbital form
  factor that falls fast in |Q|. The detailed-balance fits could bound it the way the Cu F² channel was bounded. That
  is the next test of whether such a bath is present in the LSCO neutron data (see `LOOP_NEUTRON_BOUND_2026-12-08.md`).
- Q is estimated here from w, not computed with the log; the gap ladder stops at 9 K.
