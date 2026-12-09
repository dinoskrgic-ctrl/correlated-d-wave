# Two-sector model: Yukawa-SYK transport bath + static large-N d-wave J (2026-12-08)

Files: `twosector.py`, `analyze_ts.py` → `twosector_results.txt`; 203 re-solved saddles (Σ reproduced to ≤ 3×10⁻⁵).

## Model
- The normal state is the saddle, unchanged: the transport bath, with Q and ADMR as before.
- The glue is a static d-wave attraction −V f_k f_k′ (f = cos kx − cos ky). This is the large-N bond-singlet channel of
  superexchange, J = 8V/3, with t = 160 meV. It adds no scattering and no log in C/T.

## Results
1. **J needed for Tc = 11 K at LSCO's A₁ (≈ 5.4):**
   - on-site random bath (ξ = 0): V = 0.73 t → J ≈ 310 meV, about 2.4× LSCO's J ≈ 130 meV;
   - ADMR-compatible correlated bath (ξ = 0.7a, Q-allowed δ = 0.02): V ≈ 0.33 t → **J ≈ 140 meV**, essentially
     LSCO's J (interpolated between V = 0.25, which gives 8.6 K, and V = 0.5, which gives 18.0 K).
   The large-N mapping V ↔ J is order-of-magnitude: Gutzwiller and RVB factors can change it by about 2×.
2. **Tc(A₁) goes the wrong way.** At fixed J the bath is a pure pair breaker, so Tc falls as A₁ rises:
   70 K at A₁ = 1.2, 10 K at 5.5, and below 1 K by A₁ = 11 (local p from −0.7 to −8). Along detuning, Tc rises as the bath
   weakens: 4.8 K → 59 K (ξ = 0), 18 K → 33 K (ξ = 0.7a, V = 0.5). That is anti-Yuan.
3. **η:** a static J carries no log, so η stays at the bath's 0.93-0.99 and misses the measured 0.70-0.81.

## Reading
- **Magnitude: success.** With the ADMR-compatible bath, the J that gives 11 K is LSCO's own superexchange. Within
  large-N accuracy, two sectors reproduce Q, ADMR and Tc together with no free glue parameter.
- **Trend: failure, and informative.** Independent sectors predict Tc anti-correlated with A₁, the opposite of Yuan and
  of the overdoped phenomenology, where Tc and A₁ vanish together. For the two-sector picture to work, the glue must
  weaken on overdoping at least as fast as the bath. This is a constraint on how the sectors are linked (for example
  J̄ and δJ from one random exchange, or the glue being the antiferromagnetic spin channel whose weight falls with Tc,
  as Wakimoto saw), not something the model supplies.
- **η** still needs a log-carrying second sector. A static J doesn't do it.

## Caveats
- Large-N Eliashberg; the band renormalization from J's Hartree-Fock (bond) term is ignored; Tc below 9 K is
  extrapolated.
- Holding J fixed along detuning and coupling is a choice. Real overdoping also changes J's effective pairing weight
  (density of singlets).
