# Claim-evidence matrix

Status words: exact = holds in the stated model; computed = from our saddles or fits (script given); measured = published
data; argued = reasoning, not solved; assumed = an input we chose. "Exploratory" marks a choice made after looking at results.

| # | Claim (where) | Evidence | Status | Uncertainty / limit | Alternative or what could overturn it |
|---|---|---|---|---|---|
| C1 | On-site random coupling drops out of the d-wave gap equation (Sec. III) | Eq. (gapr) by symmetry; numerical check to machine precision | exact (large N, spin vertex) | none within (a1)-(a2) | a scalar vertex pairs in s-wave (Scope) |
| C2 | Random part pairs with efficiency e_l close to f(a) (abstract, (i), Sec. III) | Eq. (el); NN bonds carry 94% (95%) of lambda_d, `stored_values.txt`; Fig. 2 | computed | measured e_l is 10-20% below first order | finite-N corrections not computed |
| C3 | Same xi_L sets Tc and AN/N; 11 K needs AN/N = 2.66 (abstract, (ii), Sec. V) | `tc_lock.txt`; Fig. 5a | computed | Tc below 9 K extrapolated; 11 K crossing is solved directly | depends on assumptions (a1)-(a5) |
| C4 | ADMR gives AN/N = 1.32 +- 0.23 (abstract, (ii), Sec. IV) | joint refit, `data/admr/fig_admr_bound.txt`; jackknife 1.14-1.51 | computed from measured data | error is leave-one-temperature-out; chi2/dof 145-444, errors scaled by F = 6.2 | a freer form gives 2.56; the broad-term form (Eq. M1) was chosen to test the shape the model predicts (exploratory with respect to the published analysis) |
| C5 | 5.8 sigma tension (abstract via numbers, (ii)) | (2.66 - 1.32)/0.23, `tc_lock.txt` | computed | sigma is the jackknife error of C4 only | rests on the published fit form (Scope) |
| C6 | Survivors of Q, AN/N and narrow-term cuts have Tc about 4 K (abstract, (iii), Sec. V) | `scan_cuts.txt`; Fig. 5b | computed | both survivors extrapolated below 9 K; narrow-term runs cover all 7 configurations passing cuts 1-2, two by proxy (App. C) | Q window 8.6-11.7 from the Q paper; 8.9-11.7, 8.0-11.2 and 6.7-11.3 give 3.7-4.0 K; AN/N within 1 sigma |
| C7 | Static thermal fluctuations cause the Tc(A1) turnover ((iv), Sec. VI) | diagnostic without static pair breaking, Tc ~ A1^1.24, `analyze_shape.txt`; Fig. 6a | computed | diagnostic is not a physical model | finite-N or vertex corrections could change the static term |
| C8 | Tc(A1) shape hardly depends on boson bandwidth ((iv), Sec. VI) | spread at most 1.1 K for A1 = 5.5-22, `stored_values.txt`; Fig. 6b | computed | c fixed per J_b at A1 = 5.4, so the curves coincide there by construction | only three bandwidths |
| C9 | Mechanism matches Millis-Sachdev-Varma (abstract, Sec. VI) | citation, Phys. Rev. B 37, 4975 (1988) | interpretation | qualitative correspondence | |
| C10 | Static exchange J = 95-139 meV gives 11 K; J = 130 meV gives 10-15.5 K ((v), Sec. VII) | `linked.txt` (incl. A1 = 4.1-5.7 sensitivity); Fig. 7a | computed with an assumed V = 3J/8 | V-J relation good to about a factor of two; Tc depends on V roughly exponentially; LSCO's A1 known only to 4.1-5.7 | J of LSCO measured at 143 +- 2 meV in La2CuO4 (Headings 2010) |
| C11 | Rising Tc(A1) needs V proportional to G^2 (Sec. VII) | `linked.txt`, a = 0, 0.5, 0.75, 1 | computed | link itself is assumed | |
| C12 | Local-moment model gives V proportional to G^2 (Sec. VII) | leading-order large-N argument | argued | not solved | doping dependence of dJ_K or J would break it |
| C13 | Other random baths fail (Sec. VIII, App. D) | `data/glue/*` stored results | computed | some Tc extrapolated (three-band) | three-band loop pattern not tested |
| C14 | eta: local bath 0.93-0.99 overlaps the measured 0.72-0.94 at its upper end; the correlated AF profile (1/b = 1.1-1.2) lies above it (Scope) | Q paper v15; `stored_values.txt` for b | computed / measured | left open in the paper | a profile with b > 1 would fix it; none found among the vertices tested |
