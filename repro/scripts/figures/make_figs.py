"""Figures 2 and 3 of the manuscript from the run outputs.
Inputs (paths relative to the repro root): runs/<set>/k4_l*.jsonl, runs/bond_weights_n0.8_G12.json, admr/a3_n80_nufix.txt,
admr/a3_n80_nufree.txt, admr/r_prediction_n80.txt.   Run: python3 make_figs.py <repro root>  -> fig_pairing.pdf, fig_transport.pdf"""
import sys, os, json, glob, re, numpy as np, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = sys.argv[1] if len(sys.argv) > 1 else os.path.join(HERE, "..")
OUTS = [os.path.join(HERE, "..", "..", "..", "manuscript", "figures")]
plt.rcParams.update({"font.size": 8, "axes.linewidth": 0.6, "xtick.major.width": 0.6, "ytick.major.width": 0.6,
                     "xtick.direction": "in", "ytick.direction": "in", "legend.frameon": False, "font.family": "serif", "mathtext.fontset": "cm"})
W1 = 3.375
C = ["#2a6fb0", "#d6604d", "#3a9a5b", "#8a5fb0", "#444444"]          # fixed order: n80, n90, G6, ell=1, reference
def load(d):
    D = {}
    for f in glob.glob(os.path.join(ROOT, "runs", d, "k4_l*.jsonl")):
        for l in open(f): r = json.loads(l); D[(r["ell"], r["xi"], r["T"])] = r
    return D
def tc(Ts, lam):
    x = np.log(1/np.array(Ts)); lam = np.array(lam)
    if lam.max() >= 1:
        i = int(np.argmax(lam >= 1)); return float(np.exp(-(x[i-1] + (1-lam[i-1])*(x[i]-x[i-1])/(lam[i]-lam[i-1]))))
    c = np.polyfit(x[-4:], lam[-4:], 2); ro = np.roots([c[0], c[1], c[2]-1]); ro = ro[np.isreal(ro)].real; ro = ro[ro > x[-1]]
    return float(np.exp(-ro.min()))
def series(D, ell, refD=None):
    refD = refD or D; ref = {k[2]: v["lam_d"] for k, v in refD.items() if k[0] == 0}; Ts0 = sorted(ref, reverse=True)
    Tc0 = tc(Ts0, [ref[T] for T in Ts0]); out = []
    for xi in sorted({k[1] for k in D if k[0] == ell}):
        Ts = sorted({k[2] for k in D if k[0] == ell and k[1] == xi}, reverse=True)
        out.append((xi, tc(Ts, [D[(ell, xi, T)]["lam_d"] for T in Ts])/Tc0,
                    (D[(ell, xi, Ts[-1])]["lam_d"] - D[(ell, xi, Ts[-1])]["lam_d_glue_only"])/((ell/(1-ell))*D[(ell, xi, Ts[-1])]["lam_d_glue_only"]) if ell < 1 else np.nan))
    return np.array(out)
n80, n90, g6, l1 = load("n80"), load("n90"), load("g6"), load("n80l1")
S = [("$n=0.80$, $G^2=12$, $\\ell=0.5$", series(n80, 0.5), C[0], "o"), ("$n=0.90$, $G^2=12$, $\\ell=0.5$", series(n90, 0.5), C[1], "s"),
     ("$n=0.80$, $G^2=6$, $\\ell=0.5$", series(g6, 0.5), C[2], "^"), ("$n=0.80$, $G^2=12$, $\\ell=1$", series(l1, 1.0, n80), C[3], "D")]
xs = np.linspace(0.01, 3.2, 300); fa = np.exp(-0.5/xs**2)
fig, ax = plt.subplots(2, 1, figsize=(W1, W1*1.25), sharex=True); fig.subplots_adjust(left=0.15, right=0.97, top=0.98, bottom=0.1, hspace=0.08)
for lab, s, c, m in S:
    ax[0].plot(s[:, 0], s[:, 1], m+"-", color=c, ms=4, lw=1, label=lab)
ax[0].set_ylabel("$T_c/T_{c0}$"); ax[0].set_ylim(0, 1.02); ax[0].legend(loc="lower right", fontsize=6.5)
bw = json.load(open(os.path.join(ROOT, "runs", "bond_weights_n0.8_G12.json")))
ax[1].plot(xs, fa, "-", color=C[4], lw=1, label="$f(a)=e^{-a^2/2\\xi_L^2}$")
bx = np.array(sorted(float(k) for k in bw["e_pred"])); ax[1].plot(bx, [bw["e_pred"][f"{x:g}" if f"{x:g}" in bw["e_pred"] else str(x)] for x in bx], "--", color=C[4], lw=1, label="Eq. (10), bond weights")
for lab, s, c, m in S[:3]:
    ax[1].plot(s[:, 0], s[:, 2], m, color=c, ms=4, mfc="none", mew=1)
ax[1].set_ylabel("$e_\\ell$"); ax[1].set_xlabel("$\\xi_L/a$"); ax[1].set_ylim(0, 1.02); ax[1].set_xlim(0, 3.2); ax[1].legend(loc="lower right", fontsize=6.5)
for a_, t_ in zip(ax, "ab"): a_.text(0.02, 0.95, f"({t_})", transform=a_.transAxes, va="top")
for OUT in OUTS: fig.savefig(os.path.join(OUT, "fig_pairing.pdf")); fig.savefig(os.path.join(OUT, "fig_pairing.png"), dpi=200)
plt.close(fig)
# ---- Fig. 3: ADMR refit and the c-axis/in-plane ratio
def parse(fn):
    out = {}
    for l in open(os.path.join(ROOT, "admr", fn)):
        m = re.search(r"xi=([\d.]+) .*?ratio ([+-][\d.]+)", l)
        if m: out[float(m.group(1))] = float(m.group(2))
    return out
fx, ff = parse("a3_n80_nufix.txt"), parse("a3_n80_nufree.txt")
R = {}
for l in open(os.path.join(ROOT, "admr", "r_prediction_n80.txt")):
    m = re.search(r"xi=([\d.]+) .*R = ([\d.]+)", l)
    if m: R[float(m.group(1))] = float(m.group(2))
fig, ax = plt.subplots(2, 1, figsize=(W1, W1*1.2), sharex=True); fig.subplots_adjust(left=0.15, right=0.97, top=0.98, bottom=0.11, hspace=0.08)
ax[0].axhspan(-0.24, 0.40, color="0.88", lw=0); ax[0].axhline(0.08, color="0.5", lw=0.6)
for d, c, m, lab in ((fx, C[0], "o", "$\\nu=12$ fixed"), (ff, C[1], "s", "$\\nu$ free at each $T$")):
    k = sorted(d); ax[0].plot(k, [d[x] for x in k], m+"-", color=c, ms=4, lw=1, label=lab)
ax[0].set_ylim(-0.3, 2.0); ax[0].set_ylabel("fitted $\\dot\\Gamma_{\\rm an}/\\dot\\Gamma_{\\rm iso}$"); ax[0].legend(loc="upper left", fontsize=6.5, bbox_to_anchor=(0.06, 1))
k = sorted(R); ax[1].plot(k, [R[x] for x in k], "o-", color=C[0], ms=4, lw=1)
ax[1].axhspan(0.25, 0.39, color="0.88", lw=0); ax[1].text(0.05, 0.31, "nodal-enhanced rate", fontsize=6.5, va="center")
ax[1].set_ylabel("$R=r_{zz}/r_{xx}$"); ax[1].set_xlabel("$\\xi_L/a$"); ax[1].set_xlim(0, 1.55); ax[1].set_ylim(0.2, 0.95)
for a_, t_ in zip(ax, "ab"): a_.text(0.015, 0.95, f"({t_})", transform=a_.transAxes, va="top")
for OUT in OUTS: fig.savefig(os.path.join(OUT, "fig_transport.pdf")); fig.savefig(os.path.join(OUT, "fig_transport.png"), dpi=200)
plt.close(fig)
print("figures written")
