"""QCP phase diagram of the lattice Yukawa model with uniform + correlated random coupling (n = 0.80, G^2 = 12).
Tuning parameter: detuning d0 of the boson mass, M^2 = d0 + r0 gamma_Q T (r0 = 0.45; d0 = 0 is the locked-critical model of the paper).
Colour: local resistivity exponent n = d ln rho / d ln T (Boltzmann, in-scattering included) between neighbouring temperatures.
Lines: d-wave T_c (lambda_d = 1; dotted = extrapolated below 0.005 t), mean-field ordering T_N (M^2 -> 0, d0 < 0),
crossover T* (thermal mass = d0, d0 > 0).  Panel (f): rho/T at the QCP for every coupling set (flat = T-linear).
usage: python3 -I qcp_phase.py   (reads qcp/*/qcp.jsonl, qcp/pts*.jsonl) -> qcp_phase.pdf/.png, qcp_phase_table.txt"""
import json, glob, os, shutil, numpy as np, matplotlib, matplotlib.ticker
HERE = os.path.dirname(os.path.abspath(__file__)); PRL = os.path.join(HERE, "..", "..", "..", "manuscript", "figures")   # the manuscript figure folder
os.chdir(HERE)                                   # reads and writes relative to runs/, from any working directory
matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm
from scipy.interpolate import griddata
SETS = [("l0x0", "uniform coupling only", r"$\ell=0$"), ("l1x0", "on-site random (Yukawa-SYK)", r"$\ell=1,\ \xi_L=0$"),
        ("l1x0.7", "correlated random", r"$\ell=1,\ \xi_L=0.7a$"), ("l1x1", "correlated random", r"$\ell=1,\ \xi_L=a$"),
        ("l0.5x0.7", "mixed", r"$\ell=0.5,\ \xi_L=0.7a$")]
TOP = 0.04; BOT = 0.005; YLO = 0.0009
def load(s):
    L = {}
    for l in open(f"qcp/{s}/qcp.jsonl"):
        r = json.loads(l); L.setdefault(r["d0"], {})[r["T"]] = r
    P = {}
    for f in glob.glob("qcp/pts*.jsonl"):
        for l in open(f):
            r = json.loads(l)
            if f"/{s}/" in r["file"]: P[(r["d0"], r["T"])] = r
    return L, P
def tc_of(lad):
    Ts = sorted([T for T, r in lad.items() if not r["ordered"]], reverse=True)
    if len(Ts) < 3: return np.nan, False
    lam = np.array([lad[T]["lam_d"] for T in Ts]); x = np.log(1/np.array(Ts))
    if lam.max() >= 1:
        i = int(np.argmax(lam >= 1))
        if i == 0: return Ts[0], False
        return float(np.exp(-(x[i-1] + (1-lam[i-1])*(x[i]-x[i-1])/(lam[i]-lam[i-1])))), False
    if any(r["ordered"] for r in lad.values()) or lam.max() < 0.05: return np.nan, False      # ordered first / no pairing
    c = np.polyfit(x[-4:], lam[-4:], 2); ro = np.roots([c[0], c[1], c[2]-1]); ro = ro[np.isreal(ro)].real; ro = ro[ro > x[-1]]
    return (float(np.exp(-ro.min())) if len(ro) else np.nan), True
def tn_of(lad, d0):
    if d0 >= 0: return np.nan
    Ts = sorted([T for T, r in lad.items() if not r["ordered"]])
    if len(Ts) < 2: return np.nan
    T1, T2 = Ts[0], Ts[1]; m1, m2 = lad[T1]["M2"], lad[T2]["M2"]                       # M^2 linear in sqrt(T) near the line
    s1, s2 = np.sqrt(T1), np.sqrt(T2); s0 = s1 - m1*(s2-s1)/(m2-m1); return float(max(s0, 0)**2)
def tstar_of(lad, d0):
    if d0 <= 0: return np.nan
    Ts = sorted([T for T, r in lad.items() if not r["ordered"]]); th = np.array([lad[T]["M2_thermal"] for T in Ts])
    if th[0] > d0:                                                                        # crossing below the lowest T: thermal ~ sqrt(T)
        return float(Ts[0]*(d0/th[0])**2)
    if th[-1] < d0: return float(Ts[-1]*(d0/th[-1])**2)
    return float(np.exp(np.interp(np.log(d0), np.log(th), np.log(Ts))))
plt.rcParams.update({"font.size": 8, "axes.linewidth": 0.6, "xtick.direction": "in", "ytick.direction": "in", "legend.frameon": False,
                     "font.family": "serif", "mathtext.fontset": "cm"})
fig, axs = plt.subplots(2, 3, figsize=(7.2, 5.0)); axs = axs.ravel(); fig.subplots_adjust(left=0.08, right=0.9, bottom=0.09, top=0.95, wspace=0.32, hspace=0.42)
norm = TwoSlopeNorm(vmin=0.6, vcenter=1.0, vmax=2.0); cmap = plt.get_cmap("Spectral")
tab = open("qcp_phase_table.txt", "w"); cols = ["#2a6fb0", "#888888", "#d6604d", "#8a5fb0", "#3a9a5b"]
for k, (s, name, lab) in enumerate(SETS):
    if not os.path.exists(f"qcp/{s}/qcp.jsonl"): continue
    L, P = load(s); ax = axs[k]; d0s = sorted(L)
    pts = []
    for d0 in d0s:
        Ts = sorted([T for T in L[d0] if (d0, T) in P])
        for T1, T2 in zip(Ts[:-1], Ts[1:]):
            r1, r2 = P[(d0, T1)]["a"]*T1, P[(d0, T2)]["a"]*T2
            pts.append((d0, np.sqrt(T1*T2), np.log(r2/r1)/np.log(T2/T1)))
    tab.write(f"== {s} ({name}, {lab})\n d0      T_c      extrap  T_N      T*       n(QCP, T 0.005-0.007)\n")
    tc = {d0: tc_of(L[d0]) for d0 in d0s}; tn = {d0: tn_of(L[d0], d0) for d0 in d0s}; ts = {d0: tstar_of(L[d0], d0) for d0 in d0s}
    tc = {d0: ((np.nan, False) if np.isfinite(tn[d0]) and tc[d0][0] < tn[d0] else tc[d0]) for d0 in d0s}   # AF orders first: no d-wave T_c below T_N
    if pts:
        A = np.array(pts); X = np.arcsinh(A[:, 0]/0.02); Y = np.log(A[:, 1])
        xg, yg = np.meshgrid(np.linspace(np.arcsinh(-0.045/0.02), np.arcsinh(2.2/0.02), 400), np.linspace(np.log(BOT), np.log(TOP), 200))
        Z = griddata((X, Y), A[:, 2], (xg, yg), method="linear")
        ax.pcolormesh(0.02*np.sinh(xg), np.exp(yg), Z, cmap=cmap, norm=norm, shading="auto", rasterized=True)
    for d0 in d0s:
        nq = [p[2] for p in pts if p[0] == d0 and p[1] < 0.006]
        tab.write(f" {d0:<7g} {tc[d0][0]:.5f}  {'x' if tc[d0][1] else ' '}       {tn[d0]:.5f}  {ts[d0]:.5f}  {nq[0] if nq else np.nan:.2f}\n")
    # ordered region
    dn = [d0 for d0 in d0s if d0 < 0 and np.isfinite(tn[d0])]; tncurve = None
    if dn:
        # continue T_N from the last computed point to delta = 0 with the local power law of the last two points,
        # so that the boundary line and the grey fill follow the same curve
        d1 = dn[-1]; pw = np.log(tn[dn[-2]]/tn[d1])/np.log(dn[-2]/d1) if len(dn) > 1 else 2.0
        tail = list(np.linspace(d1, 0.0, 80)[1:-1]); ttail = [tn[d1]*(d/d1)**pw for d in tail]
        xl = dn + tail; yl = [tn[d] for d in dn] + ttail
        xx = [min(dn)-0.01] + xl; yy = [tn[min(dn)]*1.5] + yl
        ax.fill_between(xx, YLO, np.maximum(yy, YLO), color="0.55", zorder=3, lw=0)
        ax.plot(xl, np.maximum(yl, 1e-6), color="k", lw=0.9, zorder=4)
        tncurve = (np.array(xl), np.array(yl))
        ax.text(-0.041, 0.0011, "AF", fontsize=6.5, color="white", zorder=5, va="center")
    # crossover
    dp = [d0 for d0 in d0s if d0 > 0]
    ax.plot(dp, [ts[d] for d in dp], color="k", ls="--", lw=0.8, zorder=4)
    # d-wave dome
    dc = [d0 for d0 in d0s if np.isfinite(tc[d0][0])]
    if dc:
        tcv = np.array([tc[d][0] for d in dc]); ex = np.array([tc[d][1] for d in dc])
        # on the AF side shade only from the T_N curve up (same curve as the grey region's edge)
        xf = np.array(sorted(set(dc) | ({float(x) for x in tncurve[0] if dc[0] <= x <= dc[-1]} if tncurve is not None else set())))
        tcf = np.exp(np.interp(xf, dc, np.log(tcv)))
        tlo = np.array([max(np.interp(x, *tncurve), YLO) if (tncurve is not None and x <= 0) else YLO for x in xf])
        ax.fill_between(xf, tlo, np.maximum(tcf, tlo), color="white", alpha=0.75, zorder=3, lw=0)
        ax.plot(dc, tcv, color="k", lw=1.2, zorder=4)
        ax.plot(np.array(dc)[ex], tcv[ex], "o", mfc="white", mec="k", ms=2.6, mew=0.6, zorder=5)
        ax.plot(np.array(dc)[~ex], tcv[~ex], "o", color="k", ms=2.6, zorder=5)
        im = int(np.nanargmax(tcv)); ax.text(0.012, tcv[im]*0.72, "$d$-wave SC", fontsize=6.3, ha="left", va="top", zorder=6)
    else:
        ax.text(0.012, 0.0016, "no $d$-wave SC", fontsize=6.3, ha="left", va="center", zorder=6, bbox=dict(fc="white", ec="none", pad=1))
    q = P.get((0.0, 0.005))
    if q and s != "l0x0" and np.isfinite(q["GlN"]) and q["GlN"] > 0:
        ax.text(0.97, 0.97, f"antinode/node {q['GlA']/q['GlN']:.2f}", transform=ax.transAxes, ha="right", va="top", fontsize=5.8, zorder=6,
                bbox=dict(fc="white", ec="none", alpha=0.7, pad=1))
    ax.set_xscale("symlog", linthresh=0.04, linscale=1.3); ax.set_yscale("log"); ax.set_xlim(-0.045, 2.2); ax.set_ylim(YLO, TOP); ax.axhspan(YLO, BOT, facecolor="0.93", edgecolor="0.8", hatch="////", lw=0, zorder=1)
    ax.set_yticks([0.001, 0.002, 0.005, 0.01, 0.02, 0.04]); ax.set_yticklabels(["0.001", "0.002", "0.005", "0.01", "0.02", "0.04"]); ax.yaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
    ax.set_title(f"{lab}", fontsize=9, pad=3); ax.axvline(0, color="k", lw=0.4, ls=":", zorder=4)
    if k % 3 == 0: ax.set_ylabel("$T/t$")
    ax.set_xlabel(r"$\delta/t$")
    # rho/T at the QCP
    Ts = sorted(T for (d0, T) in P if d0 == 0.0)
    if Ts:
        a = np.array([P[(0.0, T)]["a"] for T in Ts]); axs[5].plot(Ts, a/a[Ts.index(min(Ts, key=lambda t: abs(t-0.01)))], "o-", color=cols[k], ms=2.5, lw=1, label=lab)
axs[5].set_xscale("log"); axs[5].set_xticks([0.005, 0.01, 0.02, 0.04]); axs[5].set_xticklabels(["0.005", "0.01", "0.02", "0.04"]); axs[5].xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter()); axs[5].set_xlabel("$T/t$"); axs[5].set_ylabel(r"$(\rho/T)\,/\,(\rho/T)_{T=0.01t}$")
axs[5].axhline(1, color="k", lw=0.4, ls=":"); axs[5].set_ylim(0.6, 1.4); axs[5].legend(fontsize=5.5, loc="upper left"); #axs[5].set_title("flat line = $T$-linear resistivity", fontsize=7, pad=3)
cax = fig.add_axes([0.915, 0.56, 0.012, 0.36]); cb = fig.colorbar(plt.cm.ScalarMappable(norm=norm, cmap=cmap), cax=cax)
cb.set_label("resistivity exponent $n$", fontsize=7); cb.set_ticks([0.6, 0.8, 1, 1.5, 2])
for a_, t_ in zip(axs, "abcdef"): a_.text(-0.2, 1.08, f"({t_})", transform=a_.transAxes, va="bottom")
# x ticks set last, so nothing later can reset them to matplotlib's default symlog ticks
from matplotlib.ticker import FixedLocator, FixedFormatter, NullLocator
for ax in axs[:5]:
    ax.xaxis.set_major_locator(FixedLocator([-0.04, 0, 0.04, 0.2, 1]))
    ax.xaxis.set_major_formatter(FixedFormatter(["$-0.04$", "0", "0.04", "0.2", "1"]))
    ax.xaxis.set_minor_locator(NullLocator())
tab.close()
for _d in (".", PRL, os.path.join(HERE, "..", "..", "phase_diagram")):
    fig.savefig(os.path.join(_d, "qcp_phase.pdf")); fig.savefig(os.path.join(_d, "qcp_phase.png"), dpi=220)
shutil.copy("qcp_phase_table.txt", os.path.join(HERE, "..", "..", "phase_diagram")); print(open("qcp_phase_table.txt").read())
