"""Fig. 4 of the PRL: what the published Nd-LSCO ADMR says about the anisotropy of the T-linear rate.
Inputs (this folder): r2c_M1p.txt (broad anisotropy b free), r2c_M1pA.txt (A fixed on a grid), r2c_M2[abc].txt (lattice
profile at each xi_L), all from r2_joint2.py. Effective Delta chi^2 = Delta chi^2 / [(chi2/dof of the best fit of that
model family) * F^2], F = 6.2 the residual-correlation inflation from r2_resid.py.
(a) Delta chi^2_eff against xi_L (M2p), top axis: antinode/node ratio of the lattice T-linear rate.
(b) T_c/T_c0 against the antinode/node ratio (lattice, one curve per ell), with the Nd-LSCO 1 and 2 sigma ranges from M1p/M1pA.
usage: python3 -I fig_admr_bound.py PHASE_TABLE -> fig_admr_bound.pdf/.png, fig_admr_bound.txt"""
import sys, os, re, glob, numpy as np, matplotlib, matplotlib.ticker
HERE = os.path.dirname(os.path.abspath(__file__)); PRL = os.path.join(HERE, "..", "..", "..", "manuscript", "figures")   # the manuscript figure folder
PHASE_TABLE = os.path.abspath(sys.argv[1]) if len(sys.argv) > 1 else os.path.join(HERE, "..", "..", "phase_diagram", "phase_diagram_table.txt")
os.chdir(HERE)
matplotlib.use("Agg"); import matplotlib.pyplot as plt
from scipy.interpolate import PchipInterpolator
F = 6.2; N = 2544; YM = 12
m1 = open("r2c_M1p.txt").read()
c1 = float(re.search(r"chi2 = ([\d.]+)", m1).group(1)); red1 = float(re.search(r"chi2/dof = ([\d.]+)", m1).group(1))
r1 = float(re.search(r"antinode/node = ([\d.]+)", m1).group(1))
m2 = {}
for f in sorted(glob.glob("r2c_M2[abc].txt")):
    for xi, c in re.findall(r"xi=([\d.]+) \(an/node [\d.]+\)\s+chi2 = ([\d.]+)", open(f).read()): m2[float(xi)] = float(c)
m2[0.35] = m2[0.0]   # f(a) = 0.017 at xi = 0.35: the lattice profile is isotropic to <1% (phase_diagram_table.txt), same as xi = 0
xs = np.array(sorted(m2)); cs = np.array([m2[x] for x in xs]); red2 = cs.min()/(N-7)
d2 = (cs - cs.min())/(red2*F**2)
prof = {float(a): float(c) for a, c in re.findall(r"A = ([+-][\d.]+) \(an/node [\d.]+\): chi2 = ([\d.]+)", open("r2c_M1pA.txt").read())}
prof[0.0] = m2[0.0]; prof[r1-1] = c1
As = np.array(sorted(prof)); dA = np.array([(prof[a]-c1)/(red1*F**2) for a in As])
xx = np.linspace(0, xs.max(), 2000); yy = PchipInterpolator(xs, d2)(xx)
def rng(x, y, lev): ok = x[y <= lev]; return ok.min(), ok.max()
x1, x2 = rng(xx, yy, 1), rng(xx, yy, 4)
aa = np.linspace(As.min(), As.max(), 2000); ya = PchipInterpolator(As, dA)(aa); a1, a2 = rng(aa, ya, 1), rng(aa, ya, 4)
AN = {0: 1.00, 0.5: 1.05, 0.55: 1.10, 0.6: 1.17, 0.65: 1.26, 0.7: 1.38, 0.8: 1.66, 0.9: 2.03, 1: 2.49, 1.5: 5.51}
an_of = lambda x: np.interp(x, sorted(AN), [AN[k] for k in sorted(AN)])
with open("fig_admr_bound.txt", "w") as fo:
    fo.write(f"F = {F}; M2p: best chi2 {cs.min():.1f}, chi2/dof {red2:.1f}, divisor {red2*F**2:.0f}; M1p: chi2 {c1:.1f}, chi2/dof {red1:.1f}, divisor {red1*F**2:.0f}\n")
    for x, c, d in zip(xs, cs, d2): fo.write(f"xi = {x:<5g} chi2 = {c:.1f}  dchi2_eff = {d:6.2f}  an/node {an_of(x):.2f}\n")
    fo.write(f"best xi_L = {xx[np.argmin(yy)]:.2f}; 1 sigma {x1[0]:.2f}-{x1[1]:.2f}; 2 sigma {x2[0]:.2f}-{x2[1]:.2f}\n")
    for a, d in zip(As, dA): fo.write(f"A = {a:+.3f} (an/node {1+a:.2f}): dchi2_eff = {d:6.2f}\n")
    fo.write(f"M1p best an/node {r1:.3f}; 1 sigma {1+a1[0]:.2f}-{1+a1[1]:.2f}; 2 sigma {1+a2[0]:.2f}-{1+a2[1]:.2f}; isotropic (A=0) dchi2_eff {(prof[0.0]-c1)/(red1*F**2):.2f}\n")
print(open("fig_admr_bound.txt").read())
T = {}
for l in open(PHASE_TABLE):
    p = l.split()
    if len(p) >= 4 and all(re.match(r"^[\d.]+$", q) for q in p[:3]): T.setdefault(float(p[0]), []).append((float(p[1]), float(p[2])))
plt.rcParams.update({"font.size": 8, "axes.linewidth": 0.6, "xtick.direction": "in", "ytick.direction": "in", "legend.frameon": False,
                     "font.family": "serif", "mathtext.fontset": "cm"})
fig, ax = plt.subplots(2, 1, figsize=(3.4, 4.7)); fig.subplots_adjust(left=0.15, right=0.96, bottom=0.09, top=0.91, hspace=0.45)
RED = "#d6604d"; GR = "#888888"; BL = "#2a6fb0"
a = ax[0]
a.axvspan(*x2, color=BL, alpha=0.10, lw=0); a.axvspan(*x1, color=BL, alpha=0.18, lw=0)
a.plot(xx, np.minimum(yy, 99), "-", color="k", lw=1); a.plot(xs[xs != 0.35], d2[xs != 0.35], "o", color="k", ms=3.5, clip_on=True)
for x, d in zip(xs, d2):
    if d > YM: a.annotate(f"{d:.0f}", xy=(x, YM*0.97), xytext=(x, YM*0.80), ha="center", fontsize=6.5, arrowprops=dict(arrowstyle="->", lw=0.6))
for lev, lab in ((1, r"$1\sigma$"), (4, r"$2\sigma$")): a.axhline(lev, color=GR, lw=0.6, ls=":"); a.text(1.38, lev+0.25, lab, color=GR, fontsize=7)
a.text(0.02, 0.62*YM, "on-site\n(YSYK)", fontsize=6.5, color="k"); a.annotate("", xy=(0.0, d2[0]+0.3), xytext=(0.07, 0.6*YM), arrowprops=dict(arrowstyle="->", lw=0.6))
a.set_ylim(0, YM); a.set_xlim(-0.03, xs.max()+0.05)
a.set_xlabel(r"$\xi_L/a$ of the random coupling"); a.set_ylabel(r"$\Delta\chi^2_{\rm eff}$")
sec = a.secondary_xaxis("top", functions=(an_of, lambda y: np.interp(y, [AN[k] for k in sorted(AN)], sorted(AN))))
sec.set_ticks([1.0, 1.4, 2.5, 5.5]); sec.set_xlabel("antinode/node ratio of the $T$-linear rate", fontsize=7); sec.tick_params(labelsize=6.5)
a.text(-0.17, 1.13, "(a)", transform=a.transAxes, fontsize=9)
b = ax[1]; cols = {0.25: "#2a6fb0", 0.5: "#3a9a5b", 0.75: "#8a5fb0", 1.0: RED}
# Nd-LSCO: M1 best 1.32, jackknife over temperatures 1.14-1.51 (r2d_M1p_drop*.txt) -> +-0.23; narrow term free (r2d_M0b.txt): 2.56
JK = [float(re.search(r"antinode/node = ([\d.]+)", open(f).read()).group(1)) for f in sorted(glob.glob("r2d_M1p_drop*.txt"))]
n = len(JK); sj = np.sqrt((n-1)/n*np.sum((np.array(JK)-np.mean(JK))**2)); rb = float(re.search(r"antinode/node = ([\d.]+)", open("r2d_M0b.txt").read()).group(1))
b.axvspan(r1-sj, r1+sj, color=GR, alpha=0.35, lw=0); b.text(r1-sj+0.01, 0.97, "Nd-LSCO", fontsize=7, va="top")
b.axvspan(rb, 8, color=GR, alpha=0.12, lw=0); b.text(rb*1.03, 0.5, "narrow term\nfree in $T$", fontsize=6.5, va="top")
open("fig_admr_bound.txt", "a").write(f"jackknife an/node {JK} -> {r1:.2f} +- {sj:.2f}; narrow term free (M0b): {rb:.2f}\n")
for e, c in cols.items():
    s = sorted(T.get(e, [])); s = [(x, t) for x, t in s if x in AN]
    if len(s) < 3: continue
    b.plot([an_of(x) for x, t in s], [t for x, t in s], "o-", color=c, ms=2.5, lw=1, label=fr"$\ell={e:g}$")
b.annotate("Tl2201: $T$-linear rate\nvanishes at the nodes", xy=(7.9, 0.08), xytext=(2.3, 0.08), fontsize=6.5, va="center",
           arrowprops=dict(arrowstyle="->", lw=0.6))
b.set_xscale("log"); b.set_xlim(0.95, 8); b.set_xticks([1, 2, 3, 5]); b.set_xticklabels(["1", "2", "3", "5"]); b.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
b.set_xlabel("antinode/node ratio of the $T$-linear rate"); b.set_ylabel(r"$T_c/T_{c0}$"); b.set_ylim(0, 1.0)
b.legend(fontsize=6.5, loc="upper right", bbox_to_anchor=(1.0, 0.55)); b.text(-0.17, 1.02, "(b)", transform=b.transAxes, fontsize=9)
for _d in (".", PRL): fig.savefig(os.path.join(_d, "fig_admr_bound.pdf")); fig.savefig(os.path.join(_d, "fig_admr_bound.png"), dpi=200)
