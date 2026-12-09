"""Section V of the paper: the three data cuts applied to every configuration of the saddle set.

Inputs (written by the full path, see README):
  data/glue/tcscan/configs.json    one row per configuration (136): Tc, A1, Q at 13 K, antinode/node ratio of the random part
  data/glue/tcscan/admr_narrow.txt narrow-term slope dGamma_an/dGamma_iso from the published-form ADMR refit of synthetic data
                                   made with each configuration's own rate profile (run on the configurations passing cuts 1-2)
Cuts: Q(13 K) in [8.6, 11.7], the range spanned by the two LSCO p = 0.24 estimates of the Q paper
      (v15: 10.1, 8.9-11.7 from the high-T slope; 9.8, 8.6-11.3 from the 20-40 K slope); antinode/node in [1.09, 1.55] (1.32 +- 0.23);
      narrow-term slope within 2 sigma of the data (-0.01 +- 0.20).
Writes outputs/scan_cuts.json for the figure."""
import json, os, re, numpy as np
ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
D = os.path.join(ROOT, 'data', 'glue', 'tcscan')
rows = json.load(open(os.path.join(D, 'configs.json')))
fin = lambda x: x is not None and x == x
print(f"configurations: {len(rows)}; saddles in the set: 958")
near = [r for r in rows if 0 <= r['d0'] <= 0.04]
print(f"near-critical configurations (0 <= delta <= 0.04): {len(near)}")
QLO, QHI = 8.6, 11.7
P1 = [r for r in rows if fin(r['Q007']) and QLO <= r['Q007'] <= QHI]
P2 = [r for r in P1 if fin(r['an007']) and 1.09 <= r['an007'] <= 1.55]
tc = lambda L: [r['Tc_K'] for r in L if fin(r['Tc_K'])]
print(f"cut 1 (Q in [{QLO}, {QHI}]): {len(P1)} pass, Tc {min(tc(P1)):.1f}-{max(tc(P1)):.1f} K")
print(f"cut 2 (antinode/node): {len(P2)} pass, Tc {min(tc(P2)):.1f}-{max(tc(P2)):.1f} K")
for r in P2:
    print(f"   ell={r['ell']:<4} xi={r['xi']:<4} d0={r['d0']:<5} n={r['n']} r0={r['r0']}: Tc={r['Tc_K']:.1f}{'x' if r['extrap'] else ''} K  Q={r['Q007']:.2f}  AN/N={r['an007']:.2f}")
# narrow-term slopes
slope = {}
for l in open(os.path.join(D, 'admr_narrow.txt')):
    m = re.match(r'(\S+)\s+.*narrow-term slope dG_an/dG_iso = ([-+0-9.]+)', l)
    if m: slope[m.group(1)] = float(m.group(2))
print("narrow-term slope (data -0.01 +- 0.20):")
for k, v in slope.items(): print(f"   {k:28s} {v:+.2f}  {'passes' if abs(v + 0.01) <= 0.40 else 'fails'}")
def key(r):
    if r['r0'] == 0.15: return 'r0scan/r0p15/G12_l0.5_x0.7'   # the xi = 0.6 member was not run; it is given the xi = 0.7 value
    if r['n'] == 0.9: return 'n90/G12_l0.5_x0.7'
    if r['ell'] == 0.5: return 'n80/G12_l0.5_x0.7'
    if r['ell'] == 0.75: return f"grid/G12_l0.75_x{r['xi']:g}"
    if r['ell'] == 1.0: return 'qcp/l1x0.7/d0.02'     # tested at delta = 0.02; taken to hold at 0.01 and 0.04
S = [r for r in P2 if abs(slope.get(key(r), 99) + 0.01) <= 0.40]
print(f"cut 3 (narrow term): {len(S)} survive")
for r in S: print(f"   ell={r['ell']} xi={r['xi']} d0={r['d0']}: Tc={r['Tc_K']:.2f}{'x' if r['extrap'] else ''} K, Q={r['Q007']:.2f}, AN/N={r['an007']:.2f}, A1={r['A1']:.2f}")
print(f"survivors: Tc = {min(tc(S)):.1f}-{max(tc(S)):.1f} K (all extrapolated below 9 K: {all(r['extrap'] for r in S)})")
# the best Tc among configurations that pass cuts 1-2, and among ell = 1
best = max(P2, key=lambda r: r['Tc_K'] if fin(r['Tc_K']) else -1)
print(f"highest Tc after cuts 1-2: {best['Tc_K']:.1f} K (ell={best['ell']}, xi={best['xi']}, r0={best['r0']}, n={best['n']}); its narrow-term slope {slope[key(best)]:+.2f}")
tag = lambda r: 3 if r in S else 2 if r in P2 else 1 if r in P1 else 0
json.dump([dict(ell=r['ell'], xi=r['xi'], d0=r['d0'], n=r['n'], r0=r['r0'], G2=r['G2'], Tc=r['Tc_K'], extrap=r['extrap'], Q=r['Q007'],
                an=r['an007'], A1=r['A1'], cut=tag(r)) for r in rows], open(os.path.join(ROOT, 'outputs', 'scan_cuts.json'), 'w'), default=float)
# same cuts with the LSCO range of the Q paper (v15: Q = 10.1, 8.9-11.7) and with the Nd-LSCO value (9.0 +- 2.3, 1 sigma: 6.7-11.3)
for lo, hi, lab in ((8.9, 11.7, "Q paper LSCO, high-T slope"), (8.0, 11.2, "window of the first draft"), (6.7, 11.3, "Q paper Nd-LSCO 1 sigma")):
    p1 = [r for r in rows if fin(r['Q007']) and lo <= r['Q007'] <= hi]; p2 = [r for r in p1 if fin(r['an007']) and 1.09 <= r['an007'] <= 1.55]
    s3 = [r for r in p2 if abs(slope.get(key(r), 99) + 0.01) <= 0.40]; un = [r for r in p2 if key(r) not in slope]
    print(f"with Q in [{lo}, {hi}] ({lab}): {len(p1)} pass Q, {len(p2)} also the ratio, {len(s3)} also the narrow term"
          f" (Tc {min(tc(s3)):.1f}-{max(tc(s3)):.1f} K, deltas {sorted(r['d0'] for r in s3)}); max Tc after Q + ratio {max(tc(p2)):.1f} K;"
          f" narrow term untested for {len(un)}: " + ", ".join(f"ell={r['ell']} xi={r['xi']} d0={r['d0']} r0={r['r0']} n={r['n']} Tc={r['Tc_K']:.1f}" for r in un))
