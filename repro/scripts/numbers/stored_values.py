"""Prints the values the paper quotes directly from stored solver and fit outputs in data/:
bond shares of the d-wave eigenvalue, the competing singlet channels, and the chi^2 of the ADMR joint fits."""
import os, re, json
ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
D = lambda *p: os.path.join(ROOT, "data", *p)
print("== share of lambda_d carried by nearest-neighbour bonds (|r|^2 = 1)")
for n in ("0.8", "0.9"):
    for line in open(D("prb", f"bond_weights_n{n}_G12.txt")):
        p = line.split()
        if len(p) == 2 and p[0] == "1": print(f"  n = {n}: {100*float(p[1]):.0f} %")
print("== competing singlet channels (data/prb/channels_out.jsonl)")
for line in open(D("prb", "channels_out.jsonl")):
    r = json.loads(line)
    print(f"  {r['set']:>9} d0={r['d0']} T={r['T']}: B1g (d-wave) {r['B1g']:.3f}  A1g {r['A1g']:.3f}  B2g {r['B2g']:.3f}")
print("== ADMR joint fits (data/admr): chi^2 in units of 10^6 and chi^2/dof")
fits = {"M0 (published form, nu shared)": "r2_M0.txt", "M2p, xi = 0 (on-site random coupling)": "fig_admr_bound.txt",
        "M1p (cos^2 2phi broad term)": "r2c_M1p.txt", "M0b (narrow term free per T)": "r2d_M0b.txt"}
dofs = []
for name, f in fits.items():
    txt = open(D("admr", f)).read()
    c = float(re.search(r"chi2 = ([\d.]+)", txt).group(1))
    m = re.search(r"chi2/dof = ([\d.]+)", txt)
    if m: dofs.append(float(m.group(1)))
    print(f"  {name}: chi2 = {c/1e6:.3f} x 10^6" + (f", chi2/dof = {float(m.group(1)):.0f}" if m else ""))
print(f"  chi2/dof of these fits: {min(dofs):.0f}-{max(dofs):.0f}")
print("== critical boson's static AF weight W_b = 1/M2 along the coupling scan (data/glue/twosector/boson_W.txt)")
import numpy as np
blk = {}; cur = None
for line in open(D("glue", "twosector", "boson_W.txt")):
    if line.startswith("=="): cur = line.strip("= \n"); blk[cur] = []
    m = re.search(r"G2=\s*([\d.]+):.*W_b = 1/M2 =\s*([\d.]+)", line)
    if m and cur: blk[cur].append((float(m.group(1)), float(m.group(2))))
for k, v in blk.items():
    g, w = np.array(v).T; s = np.polyfit(np.log(g), np.log(w), 1)[0]
    print(f"  {k}: W_b = {w[0]:.0f} -> {w[-1]:.0f} for G2 = {g[0]:g} -> {g[-1]:g}; log-log slope {s:.2f}, so the locked mass grows as (G2)^{-s:.1f}")
print("== mass-to-transport ratio b of the correlated antiferromagnetic vertex")
for f, pat in (("loop/saddle_profiles.txt", r"spin-like \(pi,pi\) xi=([\d.]+).*?b = ([\d.]+)"), ("ddw/ddw_static.txt", r"spin-like \(pi,pi\) density, xi=([\d.]+).*?b = 1/w = ([\d.]+)")):
    for xi, b in re.findall(pat, open(D("glue", *f.split("/"))).read()):
        if float(xi) <= 0.7: print(f"  {f}: xi = {xi}a, b = {b}")
print("== bandwidth collapse of Tc(A1) (outputs/shape_results.json, full kernel, c fixed per J_b)")
S = json.load(open(os.path.join(ROOT, "outputs", "shape_results.json")))
cur = {J: S[f"J{J}_plain"] for J in ("1", "0.5", "0.25")}
for a in (5.5, 7.3, 11.1, 15.0, 22.0):
    v = [float(np.interp(np.log(a), np.log(c["A1"]), c["Tc"])) for c in cur.values()]
    print(f"  A1 = {a:5.1f}: Tc = " + ", ".join(f"{x:.1f}" for x in v) + f" K (J_b = t, 0.5t, 0.25t); spread {max(v)-min(v):.1f} K")
