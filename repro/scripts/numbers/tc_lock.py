"""One-bath (ell = 1, purely random coupling) limit of the correlated Yukawa-SYK model (Skrgic-Stojkovic PRB saddles):
Tc and the antinode/node anisotropy of the T-linear rate are both set by xi_L. Inputs only (nothing new is solved):
  Tc/Tc0(xi) at ell = 1 : data/prb/phase_diagram_table.txt, Tc0 = 0.0109 t = 20.2 K
  an_rand(xi), Q_once(xi), lam_d(xi) at T = 0.007 t (13 K): Q PAPER/knob_survey/tc_map/q_all.jsonl
Measured: Tc = 11 K (Nd-LSCO p = 0.24 -> Tc/Tc0 = 0.54); ADMR antinode/node of the T-linear part 1.32 +- 0.23
(M2 refit); Q of LSCO at p = 0.24: 10.1 (8.9-11.7) and 9.8 (8.6-11.3), Q paper v15."""
import json, numpy as np, os
ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
tab = {}
for line in open(os.path.join(ROOT,'data','prb','phase_diagram_table.txt')):
    p = line.split()
    if len(p) >= 4 and p[0] == '1':
        try: tab[float(p[1])] = float(p[2])
        except ValueError: pass
rows = [json.loads(l) for l in open(os.path.join(ROOT,'data','prb','q_all.jsonl'))]
r1 = {r['xi']: r for r in rows if r['ell'] == 1.0 and abs(r['T'] - 0.007) < 1e-9}
xs = sorted(x for x in r1 if x in tab and x >= 0.5)
an = np.array([r1[x]['an_rand'] for x in xs]); tc = np.array([tab[x] * 20.2 for x in xs])
Q = np.array([r1[x]['Q_once'] for x in xs]); ld = np.array([r1[x]['lam_d'] for x in xs])
print("ell = 1 (one random bath), T = 13 K for an, Q, lam_d")
print(" xi_L/a  antinode/node  Q     lam_d   Tc (K)")
for i, x in enumerate(xs): print(f"  {x:4.2f}    {an[i]:5.2f}     {Q[i]:5.2f}  {ld[i]:.3f}  {tc[i]:5.1f}")
f = lambda a, xa, ya: float(np.interp(a, xa, ya))
xi11 = f(11.0, tc, np.array(xs))
print(f"\nTc = 11 K needs xi_L = {xi11:.2f} a -> antinode/node = {f(xi11, xs, an):.2f}, Q = {f(xi11, xs, Q):.1f}")
print(f"  ADMR tension: ({f(xi11, xs, an):.2f} - 1.32)/0.23 = {(f(xi11, xs, an) - 1.32) / 0.23:.1f} sigma;  Q = {f(xi11, xs, Q):.2f} against the measured LSCO range 8.6-11.7 (Q paper v15)")
for lab, a in (("ADMR central 1.32", 1.32), ("ADMR +1 sigma 1.55", 1.55), ("ADMR +2 sigma 1.78", 1.78)):
    x = f(a, an, np.array(xs)); print(f"  {lab}: xi_L = {x:.2f} a -> Tc = {f(x, xs, tc):.1f} K (lam_d at 13 K = {f(x, xs, ld):.2f})")
