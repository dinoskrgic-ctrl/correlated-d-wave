# Where each headline number comes from

`check_numbers.py` matches numbers by value, so a coincidental match is possible (small integers such as
temperatures or the lattice size can match an unrelated output). This file gives the intended source of each
result. Line references are to `outputs/*.txt` after `./run_all.sh`.

## Result (i): the Tc-anisotropy lock (Sec. IV, Fig. 5a)
| Number in the paper | Output |
|---|---|
| 11 K needs xi_L = 1.03a, AN/N = 2.66, Q = 11.7 | `tc_lock.txt`, "Tc = 11 K needs ..." |
| (2.66 - 1.32)/0.23 = 5.8 sigma | `tc_lock.txt`, "ADMR tension" |
| At the measured 1.32: Tc = 3.2 K (lambda_d = 0.60); at +1 and +2 sigma: 5.3 and 7.1 K | `tc_lock.txt`, last three lines |
| AN/N = 1.32 +- 0.23 (input) | `data/admr/fig_admr_bound.txt` (jackknife over left-out temperatures), from `scripts/admr/fig_admr_bound.py` |

## Result (ii): the full-saddle verdict (Sec. V, Fig. 5b)
| Number | Output |
|---|---|
| 958 solutions, 136 configurations | `scan_cuts.txt`, first line |
| Q window 8.6-11.7: 27 pass Q (Tc 1.6-17.8 K); 7 also pass AN/N (Tc 4.0-11.2 K); 2 survive the narrow term (Tc = 4.0 K) | `scan_cuts.txt`, cuts 1-3 |
| narrow-term slopes 1.65-5.64, 1.91-2.28, +127, 0.26 | `scan_cuts.txt`, "narrow-term slope" block |
| other windows (8.9-11.7, 8.0-11.2, 6.7-11.3) leave survivors at 3.7-4.0 K | `scan_cuts.txt`, last three lines |

## Result (iii): static pair breaking (Sec. VI, Fig. 6)
| Number | Output |
|---|---|
| Tc(A1) peak near 14 K at A1 = 11-15; c = 0.599, 0.620, 0.649 | `analyze_shape.txt` |
| Tc ~ A1^1.24 without the static part | `analyze_shape.txt`, J = 1 "nostatic" row, p(direct) |
| coupling scan, A1 ~ lambda^1.22 | `analyze_gscan.txt` |
| nearest-neighbour share of lambda_d 94% (95% at n = 0.90) | `stored_values.txt` |

## Result (iv): the two-sector model (Sec. VII, Fig. 7)
| Number | Output |
|---|---|
| LSCO point G^2 = 7.18 t^2; 11 K needs V = 0.250t, J = 107 meV | `linked.txt`, "LSCO point" |
| J = 130 meV gives 13.5 K; over A1 = 4.1-5.7, J for 11 K = 95-110 meV and J = 130 meV gives 13.1-15.5 K | `linked.txt`, "J = 130 meV" and "sensitivity" blocks |
| at delta = 0.02: J = 139 meV for 11 K; J = 130 meV gives 10.3 K | `linked.txt`, last block |
| on-site bath needs J = 310 meV | `analyze_ts.txt`, "at LSCO's A1 = 5.4" |
| linked glue, a = 1: Tc 10.1 -> 14.9 K | `linked.txt`, "a = 1.0" |

## ADMR refit (Sec. III and App. B)
| Number | Output |
|---|---|
| chi^2 = 1.125, 0.986, 0.368 x 10^6; chi^2/dof = 145-444 | `stored_values.txt` |
| F = 6.2, Delta chi^2_eff = 9.3 and 5.1, jackknife 1.14-1.51, M0b ratio 2.56 | `data/admr/fig_admr_bound.txt` |
| nu = 12.10 +- 0.08, Gamma_an = 58.8-58.9 ps^-1 | `data/admr/r2_M0.txt` |

## Published inputs
| Input | Source |
|---|---|
| Nd-LSCO band: t = 160 meV, t' = -0.1364t, t'' = 0.0682t, t_z = 0.0651t | Grissonnanche et al., Nature 595, 667 (2021), quoted |
| ADMR curves | same paper, data archive WRAP 152398 (CC-BY 4.0), `data/admr/wrap_data/` |
| Tc = 11 K (Nd-LSCO, p = 0.24) | quoted in the paper with its reference |
| J = 143 +- 2 meV (LSCO) | Headings et al., PRL 105, 247001 (2010), quoted |
| LSCO p = 0.24: Q = 10.1 (8.9-11.7) and 9.8 (8.6-11.3), cut window 8.6-11.7; Nd-LSCO 9.0 +- 2.3; transport slope alpha = 4.1-5.7 (A1 = 5.4 reference); eta = 0.72-0.94 | the authors' Q paper (v15) |

## Antiferromagnetic channel and the link (Sec. VII, App. A)
| Number | Output |
|---|---|
| locked mass grows as (G^2)^0.8-0.9 along the coupling scan | `stored_values.txt`, W_b block |
| b = 0.82-0.93 for the correlated AF vertex at xi_L = 0.5-0.7a | `stored_values.txt`, last block |
