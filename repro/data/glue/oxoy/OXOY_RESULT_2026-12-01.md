# O_x/O_y pairing kernel on the existing saddles (2026-12-01)

Script `oxoy_gap.py` (kernel + re-solve), `analyze_oxoy.py` → `oxoy_results.txt`, raw `l*.jsonl`.

## Model
Random Yukawa coupling between O_x and O_y (inter-orbital, spin-like vertex as in the PRB), a share c of the random
coupling; the rest is the PRB's on-site random coupling. Projected on the band: |g(k,k′)|² = g′²[1 − c·u_k u_k′], with
u_k = (cos ky − cos kx)/(2 − cos kx − cos ky) and ⟨u²⟩_FS = 0.66-0.73.
- Row sums are unchanged, so the normal state is exactly the saddle's: Q, rate, ADMR and the C/T log are untouched.
- Only the d-wave gap kernel gains + c T g′² u_k Σ D_loc ⟨u |G|² Φ⟩.
- The saddles store Σ at only 4 Matsubara points, so each normal state was re-solved at its saved boson mass. It
  reproduces the saved Σ to ≤ 5×10⁻⁵ relative.
- Tc uses the PRB's λ_d = 1 method. Directly solved down to 9 K; below that, extrapolated (x). "74.1" means
  λ_d ≥ 1 already at the top of the ladder (T = 0.04t), so Tc ≥ 74 K.

## Result 1: at the critical point, one parameter gives 11 K and passes every normal-state test
On-site random normal state (ℓ = 1, ξ = 0; isotropic, no uniform glue):

| δ | Q (13 K) | A₁ | Tc at c = 0.5 / 0.57 / 0.7 / 1 (K) | c for 11 K |
|---|---|---|---|---|
| 0 | 11.5 | 7.3 | 6.9x / 10.7 / 20.0 / 50.5 | 0.574 |
| 0.01 | 9.9 | 5.6 | 7.7x / 11.6 / 20.9 / 51.4 | 0.560 |
| 0.02 | 8.8 | 4.6 | 8.2x / 12.2 / 21.6 / 52.2 | 0.550 |

- At the Q-allowed detunings (δ = 0.01-0.02), **Tc = 11 K needs c = 0.55-0.56**: about half of the random coupling on
  O-O bonds. Nothing else is fitted.
- ADMR: the narrow term is flat (no uniform glue). Antinode/node is 1.00 against 1.32 ± 0.23, a 1.4σ difference.
- Correlated families (ξ = 0.7a, a) overshoot: Tc = 14 K already at c = 0.25 and ≥ 74 K at c = 1. With ξ_L > 0, only a
  small O-bond share is needed.

## Result 2: Tc does not track A₁; the Yuan test fails
Along the detuning (A₁ falls from 7.3 to 0.02, deep into the Fermi liquid), Tc at fixed c stays flat or even rises:
p = 0.00-0.02 (on-site), 0.04-0.17 (correlated), against Yuan's ≈ 0.5. At c = 0.57, Tc = 9.4-15.7 K everywhere, even
where the T-linear rate has gone.

Reason: a q-integrated (local) kernel pairs through D_loc, which integrates the boson over its whole bandwidth. D_loc
depends on the mass only logarithmically. Meanwhile the pair breaking falls as the critical scattering goes away. The
attraction therefore behaves like a fixed-strength BCS glue, not like something set by the critical fluctuations.

## Reading
- **For p ≈ p\*:** one bath with an O-bond share c ≈ 0.55 gives Q, isotropic T-linear transport, a flat ADMR narrow
  term, a neutron-dark bath and Tc = 11 K. That closes the glue gap at the critical point with one parameter.
- **As a theory of the dome:** it fails. It keeps Tc where A₁ → 0. For Tc ∝ A₁^0.5, the pairing must come from the
  critical, low-energy part of the bath, whose weight vanishes with detuning. This kernel does not select that part.
- **Next idea to test** (not done): weight the separable kernel by the critical part of the spectrum, D(q, ω) − D at a
  reference mass. Equivalently, use a coupling whose O-bond share comes from the same fluctuating field that produces
  the T-linear rate.

## Caveats
- The O-orbital projection is a one-band approximation, and c is phenomenological. ρ (the x-y correlation) is set to 0;
  ρ ≠ 0 adds an anisotropic rate.
- Detuning stands in for doping; real overdoping also changes the filling and band.
- Large-N Eliashberg; Nd-LSCO band; Tc0 scale as in the PRB.
