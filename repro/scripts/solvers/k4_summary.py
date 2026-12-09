"""K4 table: random coupling with correlation length xi_L (lattice units).  usage: python3 -I k4_summary.py k4
r_d = lam_d(ell, xi_L, T) / lam_d(ell = 0, T): d-wave pairing eigenvalue relative to the all-uniform model at the same total coupling.
recovered = [r_d(xi_L) - r_d(0)] / [1 - r_d(0)]: fraction of the pairing lost to the random coupling that the finite range gives back.
Zl_nd/Zl_an: node/antinode ratio of the random part's own mass enhancement (1 = momentum-blind; small = cold nodes, i.e. glue-like)."""
import sys, json, glob, os, numpy as np
R = [json.loads(l) for f in sorted(glob.glob(os.path.join(sys.argv[1], "k4_l*.jsonl"))) for l in open(f)]
ref = {r["T"]: r["lam_d"] for r in R if r["ell"] == 0}
def tc(Ts, lam):
    x = np.log(1/np.array(Ts)); lam = np.array(lam)
    if lam.max() >= 1:
        i = int(np.argmax(lam >= 1))
        if i == 0: return Ts[0], ">"
        return float(np.exp(-(x[i-1] + (1-lam[i-1])*(x[i]-x[i-1])/(lam[i]-lam[i-1])))), " "
    c = np.polyfit(x[-4:], lam[-4:], 2); ro = np.roots([c[0], c[1], c[2]-1]); ro = ro[np.isreal(ro)].real; ro = ro[ro > x[-1]]
    return (float(np.exp(-ro.min())) if len(ro) else float("nan")), "x"
T0s = sorted(ref, reverse=True); Tc0, fl0 = tc(T0s, [ref[T] for T in T0s]) if len(ref) >= 4 else (float("nan"), "?")
print(f"reference (ell = 0): lam_d = " + ", ".join(f"{ref[T]:.3f} (T={T:g})" for T in T0s) + f";  T_c0 = {Tc0:.4f} t{fl0}")
for ell in sorted({r["ell"] for r in R if r["ell"] > 0}):
    xis = sorted({r["xi"] for r in R if r["ell"] == ell}); Ts = sorted({r["T"] for r in R if r["ell"] == ell}, reverse=True)
    g = {(r["xi"], r["T"]): r for r in R if r["ell"] == ell}
    print(f"\nell = {ell}   (flag x = T_c extrapolated below the coldest saddle)")
    print("  xi_L   f(nn)   | r_d at T = " + "  ".join(f"{T:<6g}" for T in Ts) + " | recovered (coldest T) | random part: share of Z-1, node/antinode | glue-only r_d (coldest) | T_c/t      T_c/T_c0")
    rec = []
    for xi in xis:
        if not all((xi, T) in g and T in ref for T in Ts): continue
        rd = [g[(xi, T)]["lam_d"]/ref[T] for T in Ts]; rd0 = [g[(0.0, T)]["lam_d"]/ref[T] for T in Ts] if all((0.0, T) in g for T in Ts) else None
        c = g[(xi, Ts[-1])]; rc = (rd[-1]-rd0[-1])/(1-rd0[-1]) if rd0 else float("nan"); rec.append((xi, rc))
        t, fl = tc(Ts, [g[(xi, T)]["lam_d"] for T in Ts])
        print(f"  {xi:<5g}  {c['f_nn']:.3f}   |            " + "  ".join(f"{v:.3f} " for v in rd) + f" | {rc:6.3f}                | {c['s_rand']:.3f}   {c['Zl_nd']/c['Zl_an']:.3f}                     | {c['lam_d_glue_only']/ref[Ts[-1]]:.3f}                   | {t:.5f}{fl}   {t/Tc0:.3f}")
    xs = np.array([x for x, _ in rec]); rc = np.array([v for _, v in rec])
    if len(xs) > 2 and rc.max() > 0.5:
        i = int(np.argmax(rc >= 0.5)); xh = xs[i-1] + (0.5-rc[i-1])*(xs[i]-xs[i-1])/(rc[i]-rc[i-1])
        print(f"  half of the lost pairing is recovered at xi_L = {xh:.2f} lattice spacings")
