"""All numbers quoted in the manuscript, from the k4_driver logs (pairing) and k4_point outputs (transport, entropy).
usage: python3 -I summarize_all.py    (run in the folder holding n80/, n90/, g6/, n80l1/ and pts_*.jsonl)
Definitions (manuscript Sec. II-III):
  r_d       = lam_d(ell, xi) / lam_d(ell = 0) at the same T and total coupling G^2
  recovered = [r_d(xi) - r_d(0)] / [1 - r_d(0)]                      (fraction of the lost pairing that the range returns)
  e_l       = [lam_d - lam_d(glue only)] / [(ell/(1-ell)) lam_d(glue only)]   (random part's d-wave vertex per unit
              coupling, relative to the uniform part's, on the same saddle; exact identity predicts sum_r f(r) w_r / sum_r w_r ~ f(a))
  f(a)      = exp(-1/(2 xi^2)), nearest-neighbour value of the coupling correlation
  T_c       = lam_d(T) = 1, interpolated in ln T (x = extrapolated below the coldest saddle by a quadratic in ln T)
  a_l       = Gamma_tr of the random part / T (Boltzmann, units of t);  s = random part's share of the entropy-log slope B
  an/node   = antinode/node ratio of the random part's single-particle rate on the Fermi surface"""
import json, glob, os, numpy as np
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
def pts(name):
    P = {}
    if os.path.exists(f"pts_{name}.jsonl"):
        for l in open(f"pts_{name}.jsonl"):
            r = json.loads(l); P[(r["ell"], r["xi"], r["T"])] = r
    return P
SETS = [("n80", "n = 0.80, G^2 = 12"), ("n90", "n = 0.90, G^2 = 12"), ("g6", "n = 0.80, G^2 = 6")]
ref80 = None
for name, lab in SETS + [("n80l1", "n = 0.80, G^2 = 12, all-random (ell = 1)")]:
    D = load(name); P = pts(name)
    refd = D if name != "n80l1" else load("n80")
    ref = {k[2]: v["lam_d"] for k, v in refd.items() if k[0] == 0}
    Ts0 = sorted(ref, reverse=True); Tc0, fl0 = tc(Ts0, [ref[T] for T in Ts0])
    print(f"\n=== {lab}:  T_c0 = {Tc0:.4f} t{fl0}   (lam_d(ell=0) at T = {Ts0[-1]:g}: {ref[Ts0[-1]]:.3f})")
    for ell in sorted({k[0] for k in D if k[0] > 0}):
        xis = sorted({k[1] for k in D if k[0] == ell}); Ts = sorted({k[2] for k in D if k[0] == ell}, reverse=True)
        Tl = Ts[-1]
        print(f" ell = {ell}:  xi   f(a)   r_d(T={Tl:g})  recovered  e_l     T_c/t      T_c/T_c0 |  s      a_l(.028->.005)  spread  an/node")
        for xi in xis:
            if not all((ell, xi, T) in D for T in Ts): continue
            c = D[(ell, xi, Tl)]; rd = c["lam_d"]/ref[Tl]
            rd0 = D[(ell, 0.0, Tl)]["lam_d"]/ref[Tl] if (ell, 0.0, Tl) in D else float("nan")
            rec = (rd - rd0)/(1 - rd0) if rd0 == rd0 else float("nan")
            gl = c["lam_d_glue_only"]; el = (c["lam_d"] - gl)/((ell/(1-ell))*gl) if ell < 1 and gl == gl else float("nan")
            t, fl = tc(Ts, [D[(ell, xi, T)]["lam_d"] for T in Ts])
            fa = np.exp(-0.5/xi**2) if xi > 0 else 0.0
            tr = ""
            ps = sorted([P[k] for k in P if k[0] == ell and k[1] == xi], key=lambda r: -r["T"])
            if len(ps) >= 4:
                T_ = np.array([r["T"] for r in ps]); x = np.log(1/T_)
                Bg = np.polyfit(x, [r["Lg"] for r in ps], 1)[0] if ell < 1 else 0.0; Bl = np.polyfit(x, [r["Ll"] for r in ps], 1)[0]
                s = Bl/(Bg+Bl); al = np.array([r["al"] for r in ps]); i01 = int(np.argmin(np.abs(T_-0.01)))
                tr = f"| {s:.3f}  {al[0]:.2f} -> {al[-1]:.2f}     {100*(al.max()-al.min())/al.mean()/2:4.1f}%  {ps[i01]['GlA']/ps[i01]['GlN']:.2f}"
            print(f"            {xi:<4g} {fa:.3f}  {rd:.3f}         {rec:6.3f}    {el:6.3f}  {t:.5f}{fl}  {t/Tc0:.3f}    {tr}")
