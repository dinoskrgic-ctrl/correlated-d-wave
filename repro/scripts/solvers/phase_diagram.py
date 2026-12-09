"""Phase diagram of the correlated random Yukawa model on the lattice (n = 0.80, G^2 = 12, locked boson mass).
(a) T/T_c0 against xi_L, one T_c line per ell (superconductor below, T-linear metal above).
Axes of (b): correlation length xi_L of the random coupling, random share ell = g'^2/G^2.
(b) T_c/T_c0 map from the pairing ladders (T_c from lam_d = 1, interpolated in ln T or extrapolated, flagged open symbols),
    with the range of xi_L favoured by the joint refit of the published Nd-LSCO ADMR (repro/admr, published form: antinode/node
    1.32 +- 0.23 -> xi_L = 0.54-0.76; a freer fit gives more anisotropy, so this is not an upper limit) and the
    uniform coupling's share of the transport rate at T = 0.005 t (hot-spot scattering that ADMR would also see).
(c) the same runs as T_c/T_c0 against the antinode/node ratio of the T-linear (random) rate, one curve per ell.
usage: python3 -I phase_diagram.py  -> phase_diagram.pdf/.png, phase_diagram_table.txt"""
import json, glob, os, shutil, numpy as np, matplotlib
HERE = os.path.dirname(os.path.abspath(__file__)); PRL = os.path.join(HERE, "..", "..", "..", "manuscript", "figures")   # the manuscript figure folder
os.chdir(HERE)                                   # reads and writes relative to runs/, from any working directory
matplotlib.use("Agg"); import matplotlib.pyplot as plt
from scipy.interpolate import griddata
D = {}
for d in ("n80", "n80l1", "grid", "grid_a", "grid_b"):
    for f in glob.glob(f"{d}/k4_l*.jsonl"):
        for l in open(f): r = json.loads(l); D[(round(r["ell"], 3), round(r["xi"], 3), r["T"])] = r
def tc(Ts, lam):
    x = np.log(1/np.array(Ts)); lam = np.array(lam)
    if lam.max() >= 1:
        i = int(np.argmax(lam >= 1))
        if i == 0: return Ts[0], False
        return float(np.exp(-(x[i-1] + (1-lam[i-1])*(x[i]-x[i-1])/(lam[i]-lam[i-1])))), False
    c = np.polyfit(x[-4:], lam[-4:], 2); ro = np.roots([c[0], c[1], c[2]-1]); ro = ro[np.isreal(ro)].real; ro = ro[ro > x[-1]]
    return (float(np.exp(-ro.min())) if len(ro) else 0.0), True
ref = {k[2]: v["lam_d"] for k, v in D.items() if k[0] == 0}; T0 = sorted(ref, reverse=True); Tc0, _ = tc(T0, [ref[T] for T in T0])
rows = []
for ell in sorted({k[0] for k in D if k[0] > 0}):
    for xi in sorted({k[1] for k in D if k[0] == ell}):
        Ts = sorted({k[2] for k in D if k[0] == ell and k[1] == xi}, reverse=True)
        if len(Ts) < 6: continue
        t, ex = tc(Ts, [D[(ell, xi, T)]["lam_d"] for T in Ts]); c = D[(ell, xi, Ts[-1])]
        rows.append((ell, xi, t/Tc0, ex, c["lam_d"]/ref[Ts[-1]], c["Zl_an"]/c["Zl_nd"] if c["Zl_nd"] > 0 else np.nan))
rows += [(0.0, xi, 1.0, False, 1.0, np.nan) for xi in (0, 0.35, 0.5, 0.6, 0.7, 0.85, 1, 1.25, 1.5, 2)]
rows += [(1.0, 0.0, 0.0, False, 0.0, 1.0), (1.0, 0.35, 0.0, True, 0.0, 1.0)]        # exact: on-site random coupling does not pair d-wave
R = np.array([(a, b, c, d, e, f) for a, b, c, d, e, f in rows], float)
# anisotropy of the random part's single-particle RATE (Boltzmann) vs xi: measured at ell = 0.5 and 1 (same within 3%); use ell = 0.5 values
AN = {0: 1.00, 0.5: 1.05, 0.55: 1.10, 0.6: 1.17, 0.65: 1.26, 0.7: 1.38, 0.8: 1.66, 0.9: 2.03, 1: 2.49, 1.5: 5.51}
an_of = lambda x: np.interp(x, sorted(AN), [AN[k] for k in sorted(AN)])
# uniform coupling's share of the transport rate at T = 0.005 t
P = {}
for f in ["pts_n80.jsonl", "pts_n80l1.jsonl", "pts_grid.jsonl"]:
    if os.path.exists(f):
        for l in open(f): r = json.loads(l); P[(round(r["ell"], 3), round(r["xi"], 3), r["T"])] = r
share = sorted({(k[0], k[1]): P[k]["ag"]/P[k]["a"] for k in P if k[2] == 0.005 and P[k]["a"] > 0}.items())
with open("phase_diagram_table.txt", "w") as fo:
    fo.write(f"T_c0 = {Tc0:.4f} t\nell   xi    Tc/Tc0  extrap  r_d(0.005)  Z-anisotropy(random)\n")
    for r in rows: fo.write(f"{r[0]:<5g} {r[1]:<5g} {r[2]:.3f}   {'x' if r[3] else ' '}       {r[4]:.3f}       {r[5]:.2f}\n")
    fo.write("\nuniform coupling's share of the transport rate at T = 0.005 t (ell, xi): share\n")
    for (e, x), s in share: fo.write(f"  {e:g} {x:g}: {s:.3f}\n")
plt.rcParams.update({"font.size": 8, "axes.linewidth": 0.6, "xtick.direction": "in", "ytick.direction": "in", "legend.frameon": False,
                     "font.family": "serif", "mathtext.fontset": "cm"})
from scipy.interpolate import PchipInterpolator
from matplotlib.ticker import NullFormatter
fig, ax = plt.subplots(1, 3, figsize=(10.2, 3.1)); fig.subplots_adjust(left=0.055, right=0.985, bottom=0.15, top=0.94, wspace=0.42)
cols = {0.25: "#2a6fb0", 0.5: "#3a9a5b", 0.75: "#8a5fb0", 1.0: "#d6604d"}
RED = "#d6604d"
# (a) temperature vs correlation length: T_c line per ell (superconductor below, T-linear metal above)
for e, c in cols.items():
    s = R[R[:, 0] == e]; s = s[np.argsort(s[:, 1])]
    if len(s) < 3: continue
    xx = np.linspace(0, 2, 200); yy = np.clip(PchipInterpolator(s[:, 1], s[:, 2])(xx), 0, None)
    ax[0].plot(xx, yy, color=c, lw=1.1, label=f"$\\ell={e:g}$")
    ok = ~s[:, 3].astype(bool)
    ax[0].plot(s[ok, 1], s[ok, 2], "o", color=c, ms=3.2); ax[0].plot(s[~ok, 1], s[~ok, 2], "o", mfc="white", mec=c, ms=3.2, mew=0.8)
ax[0].axhline(1, color="k", lw=0.8, ls=":"); ax[0].text(1.97, 1.015, "uniform coupling only ($\\ell=0$)", ha="right", va="bottom", fontsize=6.3)
XA, XB = 0.54, 0.76      # Nd-LSCO ADMR refit, published form (repro/admr/fig_admr_bound.txt, jackknife)
ax[0].axvspan(XA, XB, color=RED, alpha=0.12, lw=0); ax[0].text((XA+XB)/2, 0.04, "Nd-LSCO\nADMR", color=RED, fontsize=6.3, ha="center")
ax[0].text(0.06, 0.88, "normal metal (random part of the\nrate $T$-linear)", fontsize=6.8); ax[0].text(1.25, 0.47, "$d$-wave\nsuperconductor", fontsize=6.8, ha="center")
ax[0].set_xlim(0, 2); ax[0].set_ylim(0, 1.12); ax[0].set_xlabel("$\\xi_L/a$  (correlation length of the random coupling)")
ax[0].set_ylabel("$T/T_{c0}$"); ax[0].legend(loc="center left", bbox_to_anchor=(0.0, 0.62), fontsize=6.5, handlelength=1.4)
# (b) T_c/T_c0 map over (xi_L, ell): monotone (pchip) interpolation on the rectangular grid, xi first, then ell
xis = np.array(sorted({r[1] for r in rows})); ells = np.array(sorted({r[0] for r in rows}))
full = all(any((r[0] == e and r[1] == x) for r in rows) for e in ells for x in xis)
xf, yf = np.linspace(0, 2, 241), np.linspace(0, 1, 121)
if full:
    M = np.array([[next(r[2] for r in rows if r[0] == e and r[1] == x) for x in xis] for e in ells])
    A = np.array([PchipInterpolator(xis, m)(xf) for m in M]); Z = np.array([PchipInterpolator(ells, A[:, j])(yf) for j in range(len(xf))]).T
else:
    Z = griddata(R[:, :2][:, ::-1], R[:, 2], tuple(np.meshgrid(xf, yf)), method="linear")
Z = np.clip(Z, 0, 1); xg, yg = np.meshgrid(xf, yf)
im = ax[1].contourf(xg, yg, Z, levels=np.linspace(0, 1, 11), cmap="Blues")
cs = ax[1].contour(xg, yg, Z, levels=[0.25, 0.5, 0.75], colors="k", linewidths=0.6); ax[1].clabel(cs, fmt="%.2f", fontsize=6.3)
ax[1].scatter(R[~R[:, 3].astype(bool), 1], R[~R[:, 3].astype(bool), 0], s=6, c="k", zorder=3)
ax[1].scatter(R[R[:, 3].astype(bool), 1], R[R[:, 3].astype(bool), 0], s=8, facecolors="white", edgecolors="k", lw=0.6, zorder=3)
for x in (XA, XB): ax[1].axvline(x, color=RED, ls="-", lw=1.0)
ax[1].text(XB+0.03, 0.03, "Nd-LSCO ADMR", color=RED, rotation=90, fontsize=6.3, va="bottom")
sh_l = {}
for (e, x), v in share: sh_l.setdefault(e, []).append(v)
for e, v in sorted(sh_l.items()):
    if e < 1: ax[1].text(1.97, e + 0.025, f"uniform part of rate {100*np.mean(v):.0f}%", ha="right", va="bottom", fontsize=5.6, color="white")
ax[1].text(1.97, 0.95, "rate fully from random coupling", ha="right", va="top", fontsize=5.6, color="white")
ax[1].set_xlabel("$\\xi_L/a$"); ax[1].set_ylabel("random share $\\ell=g'^2/G^2$"); ax[1].set_xlim(0, 2); ax[1].set_ylim(0, 1)
cb = fig.colorbar(im, ax=ax[1], fraction=0.05, pad=0.02); cb.set_label("$T_c/T_{c0}$", labelpad=2)
# (c) trade-off: T_c against the antinode/node ratio of the random T-linear rate
for e, c in cols.items():
    s = R[(R[:, 0] == e) & (R[:, 1] <= 1.5)]; s = s[np.argsort(s[:, 1])]
    if len(s) < 3: continue
    ax[2].plot(an_of(s[:, 1]), s[:, 2], "o-", color=c, ms=3.2, lw=1, label=f"$\\ell={e:g}$")
ax[2].axvspan(1.32-0.23, 1.32+0.23, color="0.85", lw=0); ax[2].text(1.10, 1.0, "Nd-LSCO\nADMR", fontsize=6.3, va="top")
ax[2].set_xscale("log"); ax[2].set_xticks([1, 1.5, 2, 3, 5]); ax[2].set_xticklabels(["1", "1.5", "2", "3", "5"]); ax[2].xaxis.set_minor_formatter(NullFormatter())
ax[2].set_xlim(0.97, 6); ax[2].set_xlabel("antinode/node ratio of the $T$-linear rate"); ax[2].set_ylabel("$T_c/T_{c0}$"); ax[2].set_ylim(0, 1.05)
ax[2].legend(loc="lower right", fontsize=6.5)
for a_, t_ in zip(ax, "abc"): a_.text(-0.16, 1.02, f"({t_})", transform=a_.transAxes, va="bottom")
for _d in (".", PRL, os.path.join(HERE, "..", "..", "phase_diagram")):
    fig.savefig(os.path.join(_d, "phase_diagram.pdf")); fig.savefig(os.path.join(_d, "phase_diagram.png"), dpi=220)
shutil.copy("phase_diagram_table.txt", os.path.join(HERE, "..", "..", "phase_diagram")); print(open("phase_diagram_table.txt").read())
