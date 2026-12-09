"""Figures 5-7 of the 2026-12 draft: the Tc-anisotropy lock and the data cuts (fig_lock), the static pair breaking
(fig_pairbreak), and the two-sector model (fig_twosector).
Reads outputs/scan_cuts.json, outputs/shape_results.json, outputs/linked.json (run scripts/numbers first, or run_all.sh).
Writes ../manuscript/figures/*.pdf|png."""
import os, json, numpy as np, matplotlib, matplotlib.ticker
matplotlib.use("Agg"); import matplotlib.pyplot as plt
ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
OUT = [os.path.join(ROOT, "..", "manuscript", "figures")]
plt.rcParams.update({"font.size": 8, "axes.linewidth": 0.6, "xtick.major.width": 0.6, "ytick.major.width": 0.6,
                     "xtick.direction": "in", "ytick.direction": "in", "legend.frameon": False, "font.family": "serif", "mathtext.fontset": "cm"})
W1 = 3.375
C = ["#2a6fb0", "#d6604d", "#3a9a5b", "#8a5fb0", "#444444", "#e08a1e"]
def save(fig, name):
    for d in OUT:
        if os.path.isdir(d):
            fig.savefig(os.path.join(d, name + ".pdf")); fig.savefig(os.path.join(d, name + ".png"), dpi=200)
    print("wrote", name)
fin = lambda x: x is not None and x == x
ADMR, dADMR = 1.32, 0.23
def admr_band(ax, vertical=True):
    ax.axvspan(ADMR - 2*dADMR, ADMR + 2*dADMR, color="0.92", lw=0, zorder=0)
    ax.axvspan(ADMR - dADMR, ADMR + dADMR, color="0.82", lw=0, zorder=0)

# ---------------- fig_lock
S = json.load(open(os.path.join(ROOT, "outputs", "scan_cuts.json")))
fig, ax = plt.subplots(1, 2, figsize=(2*W1, W1*0.82), sharey=True); fig.subplots_adjust(left=0.075, right=0.985, top=0.96, bottom=0.15, wspace=0.06)
for k, (ell, c, m) in enumerate([(0.5, C[0], "s"), (0.75, C[2], "^"), (1.0, C[1], "o")]):
    F = sorted([r for r in S if r["ell"] == ell and r["d0"] == 0 and r["G2"] == 12 and r["n"] == 0.8 and r["r0"] == 0.45 and fin(r["an"]) and fin(r["Tc"])],
               key=lambda r: r["xi"])
    x = np.array([r["an"] for r in F]); y = np.array([r["Tc"] for r in F]); ex = np.array([r["extrap"] for r in F])
    ax[0].plot(x, y, "-", color=c, lw=1)
    ax[0].plot(x[~ex], y[~ex], m, color=c, ms=4, label=f"$\\ell={ell:g}$")
    ax[0].plot(x[ex], y[ex], m, mfc="white", mec=c, ms=4)
    if ell == 1.0:
        for r in F:
            if r["xi"] in (0.7, 1.0, 1.5): ax[0].annotate(f"$\\xi_L={r['xi']:g}a$", (r["an"], r["Tc"]), xytext=(4, -8), textcoords="offset points", fontsize=6, color=c)
for a in ax: admr_band(a); a.axhline(11, color="k", lw=0.6, ls="--"); a.set_xscale("log"); a.set_xlim(0.95, 11)
ax[0].set_xticks([1, 1.32, 2, 2.66, 5, 10]); ax[0].set_xticklabels(["1", "1.32", "2", "2.66", "5", "10"])
ax[1].set_xticks([1, 1.32, 2, 5, 10]); ax[1].set_xticklabels(["1", "1.32", "2", "5", "10"])
ax[0].text(1.0, 11.4, "Nd-LSCO $T_c=11$ K", fontsize=6.5)
ax[0].set_xlabel("antinode/node ratio of the $T$-linear rate"); ax[0].set_ylabel("$T_c$ (K)"); ax[0].set_ylim(0, 21)
ax[0].legend(loc="lower right", fontsize=7); ax[0].text(0.02, 0.95, "(a)", transform=ax[0].transAxes, va="top")
sty = {0: dict(c="0.7", m="o", ms=3, lab="fails $Q$"), 1: dict(c=C[0], m="o", ms=3.5, lab="passes $Q$"),
       2: dict(c=C[5], m="D", ms=4.5, lab="passes $Q$, ratio"), 3: dict(c=C[1], m="*", ms=10, lab="passes all three")}
for t in (0, 1, 2, 3):
    R = [r for r in S if r["cut"] == t and fin(r["an"]) and fin(r["Tc"]) and r["d0"] <= 0.04]
    x = np.array([r["an"] for r in R]); y = np.array([r["Tc"] for r in R]); ex = np.array([r["extrap"] for r in R], bool)
    s = sty[t]; ax[1].plot(x[~ex], y[~ex], s["m"], color=s["c"], ms=s["ms"], zorder=2+t)
    ax[1].plot(x[ex], y[ex], s["m"], mfc="white", mec=s["c"], ms=s["ms"], zorder=2+t)
    ax[1].plot([], [], s["m"], color=s["c"], ms=s["ms"], label=s["lab"])
ax[1].set_xlabel("antinode/node ratio of the $T$-linear rate"); ax[1].legend(loc="lower right", fontsize=6.5)
ax[1].text(0.02, 0.95, "(b)", transform=ax[1].transAxes, va="top")
save(fig, "fig_lock")

# ---------------- fig_pairbreak
Sh = json.load(open(os.path.join(ROOT, "outputs", "shape_results.json")))
fig, ax = plt.subplots(1, 2, figsize=(2*W1, W1*0.82)); fig.subplots_adjust(left=0.075, right=0.985, top=0.96, bottom=0.15, wspace=0.22)
def curve(a, d, c, m, lab, ls="-"):
    A = np.array(d["A1"]); T = np.array(d["Tc"], float); ex = np.array(d["extrap"], bool); ok = np.isfinite(T) & (T > 0)
    a.plot(A[ok], T[ok], ls, color=c, lw=1); a.plot(A[ok & ~ex], T[ok & ~ex], m, color=c, ms=4, label=lab)
    a.plot(A[ok & ex], T[ok & ex], m, mfc="white", mec=c, ms=4)
curve(ax[0], Sh["J1_plain"], C[0], "o", "full kernel")
curve(ax[0], Sh["J1_nostatic"], C[1], "s", "static part made harmless (diagnostic)")
ax[0].set_ylim(1, 100); ax[0].set_xticks([1, 2, 5, 10, 20]); ax[0].set_xticklabels(["1", "2", "5", "10", "20"]); ax[0].xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
for a in ax:
    a.set_xscale("log"); a.set_yscale("log"); a.axvline(5.4, color="k", lw=0.6, ls=":"); a.set_xlabel("$A_1$ (slope of the transport rate, $k_B/\\hbar$)")
ax[0].set_ylabel("$T_c$ (K)"); ax[0].legend(loc="lower right", fontsize=6.5)
xs = np.array([1.2, 4]); ax[0].plot(xs, 15.8*(xs/1.21)**1.24, "--", color=C[1], lw=0.6); ax[0].text(2.6, 25, "$\\propto A_1^{1.24}$", color=C[1], fontsize=7)
ax[0].text(0.02, 0.95, "(a)", transform=ax[0].transAxes, va="top")
for k, (J, c, m) in enumerate([("1", C[0], "o"), ("0.5", C[2], "^"), ("0.25", C[3], "D")]):
    curve(ax[1], Sh[f"J{J}_plain"], c, m, f"boson stiffness $J_b={J}t$")
xs = np.array([3, 10]); ax[1].plot(xs, 11*(xs/5.4)**0.5, "--", color="k", lw=0.6); ax[1].text(6.5, 9.0, "$\\propto A_1^{1/2}$", fontsize=7)
ax[1].axhline(11, color="k", lw=0.6, ls="--", alpha=0.4)
ax[1].set_ylim(1, 20); ax[1].set_ylabel("$T_c$ (K)"); ax[1].legend(loc="lower right", fontsize=6.5)
ax[1].text(0.02, 0.95, "(b)", transform=ax[1].transAxes, va="top")
save(fig, "fig_pairbreak")

# ---------------- fig_twosector
L = json.load(open(os.path.join(ROOT, "outputs", "linked.json")))
fig, ax = plt.subplots(1, 2, figsize=(2*W1, W1*0.82)); fig.subplots_adjust(left=0.075, right=0.985, top=0.96, bottom=0.15, wspace=0.22)
J = np.array(L["curve"]["J"]); T = np.array(L["curve"]["Tc"], float)
ax[0].axvspan(130, 143, color="0.85", lw=0); ax[0].text(131, 3, "LSCO\n$J$", fontsize=6.5)
ax[0].plot(J, T, "-", color=C[3], lw=1.2, label="bath $\\ell=1$, $\\xi_L=0.7a$, $\\delta=0$")
ax[0].axhline(11, color="k", lw=0.6, ls="--")
VL = L["VL"]; ax[0].plot([8*VL/3*160], [11], "o", color=C[3], ms=4)
ax[0].set_xlim(60, 300); ax[0].set_ylim(0, 40); ax[0].set_xlabel("exchange $J$ (meV), $V=3J/8$"); ax[0].set_ylabel("$T_c$ at LSCO's $A_1$ (K)")
ax[0].legend(loc="upper left", fontsize=6.5, bbox_to_anchor=(0.0, 0.92)); ax[0].text(0.02, 0.95, "(a)", transform=ax[0].transAxes, va="top")
for k, (a, c, m) in enumerate([("0", C[4], "o"), ("0.5", C[0], "s"), ("1.0", C[1], "D")]):
    d = L["links"][a]; A = np.array(d["A1"]); Tt = np.array(d["Tc"], float); ok = np.isfinite(Tt)
    ax[1].plot(A[ok], Tt[ok], m + "-", color=c, ms=4, lw=1, label=f"$V\\propto (G^2)^{{{float(a):g}}}$")
xs = np.array([3, 15]); ax[1].plot(xs, 11*(xs/5.4)**0.5, "--", color="k", lw=0.6); ax[1].text(11, 16.5, "$\\propto A_1^{1/2}$", fontsize=7)
ax[1].axvline(5.4, color="k", lw=0.6, ls=":")
ax[1].set_xscale("log"); ax[1].set_yscale("log"); ax[1].set_ylim(2.5, 20)
ax[1].set_yticks([3, 5, 10, 20]); ax[1].set_yticklabels(["3", "5", "10", "20"]); ax[1].yaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
ax[1].set_xticks([3, 5, 10, 20]); ax[1].set_xticklabels(["3", "5", "10", "20"]); ax[1].xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter()); ax[1].set_xlabel("$A_1$ ($k_B/\\hbar$)"); ax[1].set_ylabel("$T_c$ (K)")
ax[1].legend(loc="lower left", fontsize=6.5); ax[1].text(0.02, 0.95, "(b)", transform=ax[1].transAxes, va="top")
save(fig, "fig_twosector")
