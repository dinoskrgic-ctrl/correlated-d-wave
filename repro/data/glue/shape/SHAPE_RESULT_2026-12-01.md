# What sets the shape of Tc(A₁)? Narrow boson, critical weighting, and a diagnosis (2026-12-01)

Files: `shape.py` (new critical-point ladders, three pairing variants, boson stiffness J), `q_xi_J.py` (unchanged
`q_xi.py` except that J is read from the saddle), `analyze_shape.py` → `shape_results.txt`, `shape.png`.
Runs: J = t, 0.5t, 0.25t × G² = 2-36 at the critical point; detuning δ = 0-2 at J = t, G² = 12. 219 new saddles.
Check: J = t, G² = 12 reproduces the existing ladder exactly.

## Three pairing variants (normal state identical in all three)
- **plain:** the O_x/O_y kernel, as before.
- **crit:** only the critical part of the boson pairs, D_loc(M) − D_loc(M + J).
- **nostatic (diagnostic, not a model):** the static (Ω = 0, thermal) part of the boson is made non-pair-breaking for
  d-wave. Its pairing weight is raised to cancel its pair breaking.

## Findings
1. **The cause of the saturation is the static thermal fluctuations.** With them made harmless, Tc keeps rising with
   coupling: Tc ∝ A₁^1.0-1.5 from 16 K to beyond 74 K, with no turnover. In the real kernel they act as pair breakers,
   because a local random coupling scatters them over large angles, between regions of opposite d-wave sign. Static
   pair breaking grows ∝ λ ln(1/M_T), alongside A₁ ∝ λ, and eventually wins.
2. **Narrowing the boson does not change the shape.** With c set by Tc = 11 K at LSCO's A₁ = 5.4 (c = 0.60, 0.62,
   0.65 for J = t, 0.5t, 0.25t), the three Tc(A₁) curves collapse onto one. So Tc is a function of A₁ alone in this
   class, whatever the boson's bandwidth and coupling. The curve:
   - local exponent ≈ 0.5 at LSCO's A₁ (0.41-0.68 either side), which is Yuan's value at the right place;
   - steeper below (≈ 1-2 at A₁ ≈ 1-3);
   - a maximum of ≈ 14 K at A₁ ≈ 11-15 (about 2-3× LSCO's);
   - falling above that.

   Q stays 10.8-12.1 on every ladder, so narrowing is allowed by Q; it just doesn't help.
3. **Critical-spectrum weighting tracks criticality but is too weak.** Tc falls from 5.6 K to 0 as the boson is
   detuned (A₁ 7.3 → 0.02), the right behaviour, unlike the plain kernel, which rises to 16 K. But even at the
   maximum physical c = 1 it gives only ≈ 5-6 K at LSCO's A₁. It also saturates in coupling, for the same static
   reason.

## What is going on (synthesis)
In this whole class, one feature does two jobs. **Random coupling breaks momentum conservation.** That is what makes the
T-linear rate isotropic and Planckian, and what makes Q coupling-free. It also makes the thermal (static) critical
fluctuations scatter across the Fermi surface and break d-wave pairs. The more strongly the bath couples, the larger
A₁ and the larger that static pair breaking. Tc therefore rises with A₁ only until the static term wins, near
A₁ ≈ 2× LSCO.

So "make the shape right" has a precise meaning: the static, thermal part of the critical fluctuations must scatter
within same-sign regions of the d-wave gap (forward, or d-preserving), while the dynamic part stays random and
isotropic. Possible ways, none tested:
- a random coupling whose correlation length grows for the slow (static) modes, so randomness is short-ranged
  dynamically and long-ranged statically;
- a q ≈ 0 critical field whose static fluctuations couple mostly through momentum-conserving (uniform) vertices, with
  the random coupling carrying the dynamics;
- Lederer-type nematic pairing, where small-q static fluctuations are known to be harmless to d-wave.

Each must still pass ADMR (isotropic T-linear rate, flat narrow term) and Q.

## Caveats
- The diagnostic variant is a what-if used to identify the mechanism, not a physical model.
- Large-N Eliashberg; Nd-LSCO band; c is phenomenological (O-bond share); Tc below 9 K extrapolated; Tc above 74 K
  not resolved (the ladder starts at 0.04t).
- "crit" uses an ad hoc reference mass M + J for the non-critical background.
