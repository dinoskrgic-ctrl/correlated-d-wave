"""First-page schematic, drawn in the style of paper I's lattice sketch (same palette, electron sea and arrows).

(a) on-site random Yukawa coupling: an independent sign and size on every Cu site (discs, red +, blue -).
(b) the same coupling variance, correlated over xi_L ~ 1 lattice spacing: smooth patches of one sign.
Arrows: the (pi,pi) order-parameter field, short-range staggered with fluctuations. Grey lines: conduction electrons.
No physics is computed here.  Run: python3 make_fig_schematic.py  (numpy, matplotlib) -> ../fig_schematic.pdf/.png"""
import os, numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Circle
from matplotlib.colors import LinearSegmentedColormap
HERE = os.path.dirname(os.path.abspath(__file__))
W1 = 3.375
POS, NEG = "#d6604d", "#4393c3"
cmap = LinearSegmentedColormap.from_list("rb", [NEG, "#ffffff", POS])
NX, NY = 5, 5

def sea_and_spins(a, rng):
    xs = np.linspace(-0.8, NX + 0.0, 300)
    for j in np.arange(-0.35, NY + 0.1, 0.62):
        a.plot(xs, j + 0.06*np.sin(5.5*xs + 3*j), color="0.80", lw=0.6, zorder=0)
    for i in range(NX):
        for j in range(NY):
            th = rng.normal(0, 0.30) + (0 if (i + j) % 2 == 0 else np.pi)      # staggered: the (pi,pi) field
            dx, dy = 0.27*np.sin(th), 0.27*np.cos(th)
            a.annotate("", xy=(i+dx, j+dy), xytext=(i-dx, j-dy), zorder=4,
                       arrowprops=dict(arrowstyle="-|>", color="k", lw=0.8, mutation_scale=5, shrinkA=0, shrinkB=0))
            a.add_patch(Circle((i, j), 0.055, fc="k", ec="none", zorder=5))
    for i in range(NX): a.plot([i, i], [0, NY-1], color="0.6", lw=0.45, zorder=3)
    for j in range(NY): a.plot([0, NX-1], [j, j], color="0.6", lw=0.45, zorder=3)

def frame(a, lab):
    a.set_xlim(-0.6, NX - 0.4); a.set_ylim(-0.6, NY - 0.4); a.set_aspect("equal"); a.axis("off")
    a.text(-0.55, NY - 0.45, lab, fontsize=8, ha="left", va="top")

fig = plt.figure(figsize=(W1, W1*0.5))
A = fig.add_axes([0.0, 0.0, 0.5, 1.0]); B = fig.add_axes([0.5, 0.0, 0.5, 1.0])
rng = np.random.default_rng(11)
# (a) on-site: independent coupling on every site
g = rng.normal(0, 1, (NX, NY))
for i in range(NX):
    for j in range(NY):
        s = g[i, j]; c = POS if s > 0 else NEG; r = 0.16 + 0.17*min(abs(s), 1.6)/1.6
        A.add_patch(Circle((i, j), r, fc=c, ec="none", alpha=0.28, zorder=1))
sea_and_spins(A, np.random.default_rng(3)); frame(A, "(a)")
# (b) correlated over xi_L = 1: Gaussian-filtered white noise, same variance, drawn as a smooth field
n = 160; L = 6.0; xx = np.linspace(-0.6, NX - 0.4, n); X, Y = np.meshgrid(xx, xx, indexing="xy")
pts = np.array([(i, j) for i in range(-3, NX + 3) for j in range(-3, NY + 3)], float)   # one Gaussian bump per site, width xi
amp = rng.normal(0, 1, len(pts)); xi = 0.62   # bump width; field correlation exp(-r^2/4xi^2), i.e. xi_L = sqrt(2) xi = 0.9
F = sum(a_*np.exp(-((X - p[0])**2 + (Y - p[1])**2)/(2*xi**2)) for a_, p in zip(amp, pts))
F = F/F.std()
B.imshow(F, extent=(xx[0], xx[-1], xx[0], xx[-1]), origin="lower", cmap=cmap, vmin=-2.4, vmax=2.4, alpha=0.6, zorder=1, interpolation="bilinear")
sea_and_spins(B, np.random.default_rng(3)); frame(B, "(b)")
for _d in ("manuscript/figures",): fig.savefig(os.path.join(HERE, "..", "..", "..", _d, "fig_schematic.pdf")); fig.savefig(os.path.join(HERE, "..", "..", "..", _d, "fig_schematic.png"), dpi=300)
