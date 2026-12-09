"""r0 scan: does the correlation-length story depend on the boson-mass lock M^2 = r0 gamma_Q T?  And does xi_L -> infinity
give back the uniform coupling?  n = 0.80, G^2 = 12, ell = 0.5 (random share of the coupling) unless stated.
usage: cd runs; python3 -I r0scan_summary.py      (reads n80/ and grid/ for r0 = 0.45, r0scan/<set>/ for the others, r0scan/xinf/)
Definitions as in summarize_all.py.  xi = 1e6 stands for xi_L = infinity (f(r) = 1 on the whole 64 x 64 lattice)."""
import json, glob, os, numpy as np
# load() and tc() copied from summarize_all.py
def load(d):
    R = [json.loads(l) for f in sorted(glob.glob(os.path.join(d, "k4_l*.jsonl"))) for l in open(f)]
    D = {}
    for r in R: D[(r["ell"], r["xi"], r["T"])] = r
    return D
def tc(Ts, lam):
    x = np.log(1/np.array(Ts)); lam = np.array(lam)
    if lam.max() >= 1:
        i = int(np.argmax(lam >= 1))
        if i == 0: return Ts[0], ">"
        return float(np.exp(-(x[i-1] + (1-lam[i-1])*(x[i]-x[i-1])/(lam[i]-lam[i-1])))), " "
    c = np.polyfit(x[-4:], lam[-4:], 2); ro = np.roots([c[0], c[1], c[2]-1]); ro = ro[np.isreal(ro)].real; ro = ro[ro > x[-1]]
    return (float(np.exp(-ro.min())) if len(ro) else float("nan")), "x"
TL = 0.005
SETS = [(0.15, "r0scan/r0p15"), (0.45, "n80+grid"), (0.9, "r0scan/r0p9"), (1.8, "r0scan/r1p8")]
def ladder(D, ell, xi):
    Ts = sorted({k[2] for k in D if k[0] == ell and k[1] == xi and k[2] <= 0.0281}, reverse=True)
    return Ts, [D[(ell, xi, T)]["lam_d"] for T in Ts]
print(__doc__.split("\n")[0]); print()
half = {}
for r0, d in SETS:
    D = {}
    for dd in d.split("+"): D.update(load(dd))
    T0, L0 = ladder(D, 0.0, 0.0)
    if TL not in T0: print(f"r0 = {r0}: uniform ladder incomplete"); continue
    tc0, fl0 = tc(T0, L0); l0 = L0[T0.index(TL)]
    print(f"=== r0 = {r0}:  uniform (ell = 0): T_c0 = {tc0:.5f}{fl0} t,  lam_d(T = {TL}) = {l0:.4f},  M^2(T = {TL}) = {D[(0.0, 0.0, TL)]['M2']:.4f}")
    print("   xi     f(a)   lam_d(.005)  r_d     recovered  T_c/t      T_c/T_c0   M^2(.005)  s_rand")
    xs = sorted({k[1] for k in D if k[0] == 0.5}); rd0 = None; X, RC = [], []
    for xi in xs:
        Ts, Ls = ladder(D, 0.5, xi)
        if TL not in Ts: print(f"   {xi:<6g} incomplete ladder (coldest {min(Ts) if Ts else '-'})"); continue
        r = D[(0.5, xi, TL)]; rd = r["lam_d"]/l0
        if xi == 0: rd0 = rd
        rec = (rd - rd0)/(1 - rd0) if rd0 is not None else float("nan"); t, fl = tc(Ts, Ls)
        print(f"   {'inf' if xi > 1e5 else f'{xi:g}':<6s} {np.exp(-1/(2*xi**2)) if xi > 0 else 0:.3f}  {r['lam_d']:.4f}       {rd:.3f}   {rec:6.3f}     {t:.5f}{fl}  {t/tc0:.3f}      {r['M2']:.4f}     {r['s_rand']:.3f}")
        if xi < 1e5: X.append(xi); RC.append(rec)
    X, RC = np.array(X), np.array(RC); i = int(np.argmax(RC >= 0.5)) if (RC >= 0.5).any() else None
    if i: half[r0] = X[i-1] + (0.5 - RC[i-1])*(X[i]-X[i-1])/(RC[i]-RC[i-1]); print(f"   half of the lost pairing back at xi_L = {half[r0]:.2f} a")
    print()
print("half-recovery xi_L vs r0:", {k: round(v, 2) for k, v in half.items()})
print()
print("=== xi_L -> infinity at r0 = 0.45 (lam_d at T = 0.005; the uniform coupling gives 1.2403)")
D = load("r0scan/xinf"); U = load("n80")
for ell in (0.5, 1.0):
    for xi in sorted({k[1] for k in D if k[0] == ell}):
        Ts, Ls = ladder(D, ell, xi)
        if TL not in Ts: print(f"   ell = {ell}, xi = {xi:g}: incomplete"); continue
        print(f"   ell = {ell:<4g} xi = {'inf' if xi > 1e5 else f'{xi:g}':<4s} f(a) = {np.exp(-1/(2*xi**2)):.4f}  lam_d = {D[(ell, xi, TL)]['lam_d']:.4f}"
              f"   deficit vs uniform {U[(0.0, 0.0, TL)]['lam_d'] - D[(ell, xi, TL)]['lam_d']:+.4f}   T_c = {tc(Ts, Ls)[0]:.5f} t")
print("   uniform:                          lam_d = %.4f   T_c = %.5f t" % (U[(0.0, 0.0, TL)]["lam_d"], tc(*ladder(U, 0.0, 0.0))[0]))
