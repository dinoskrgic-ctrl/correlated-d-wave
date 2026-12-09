"""Refit of the PUBLISHED Nd-LSCO p = 0.24 ADMR (Grissonnanche et al., Nature 595, 667 (2021); data: WRAP 152398, CC-BY 4.0,
files Fig2a_H45T{6,12,20,25}phi{0,15,30,45}.dat, rho_zz(theta) at 45 T) with the Chambers code of chambers.py (their band).
Question: is there an anisotropic (antinode-heavy) T-linear rate in the data, and how large can it be?

The absolute rho_zz carries one geometric factor; we fit rho_model * kappa with ONE kappa shared by all temperatures and angles
(same piece, same contacts), so the fit uses the angle dependence AND the geometry-free temperature dependence rho(T)/rho(6 K).
Noise sigma per curve: rms of (data - Savitzky-Golay smooth) on the raw 0.5-degree grid.

Models (c2 = |cos 2phi|):
  pert    : per temperature, their model G_iso(T) + G_an(T) c2^nu, nu = 12 fixed, own kappa per T (validation vs ED Table 2)
  M0      : all T jointly, G_iso(T) and G_an(T) free per T, one nu (continuous) for all T, one kappa
  M1      : all T jointly, G(phi, T) = G0 + Gk c2^nu + s T (1 + A c2^2)/<1 + A c2^2>; A = (antinode/node - 1) of the T-linear part
  M1prof  : profile chi^2 of M1 in A (A fixed on a grid, the rest refitted)
  M2      : as M1 with the T-linear profile taken from the lattice (prof_n80_all.json), one fit per xi_L
usage: python3 -I r2_realdata.py DATA_DIR [prof.json] > r2_output.txt"""
import sys, os, json, time, glob, re; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, chambers as C
from scipy.optimize import least_squares
from scipy.signal import savgol_filter
from scipy.interpolate import CubicSpline
ONLY = None; XIS = None
for a_ in list(sys.argv):
    if a_.startswith("--only="): ONLY = a_[7:].split(","); sys.argv.remove(a_)
    if a_.startswith("--xis="): XIS = [float(x) for x in a_[6:].split(",")]; sys.argv.remove(a_)
run = lambda m: ONLY is None or m in ONLY
DD = sys.argv[1]; PROF = sys.argv[2] if len(sys.argv) > 2 else None
data = {}
for f in sorted(glob.glob(os.path.join(DD, "Fig2a_H45T*phi*.dat"))):
    T, ph = map(int, re.findall(r"T(\d+)phi(\d+)", f)[0]); d = np.loadtxt(f)
    sm = savgol_filter(d[:, 1], 21, 3); sig = np.sqrt(np.mean((d[:, 1]-sm)**2))
    data[(T, ph)] = (d[:, 0], d[:, 1], sig)
Ts = sorted({k[0] for k in data}); PHIS = sorted({k[1] for k in data})
TH = np.arange(0, 101, 5.0)
X, Y, Z, W = C.fermi_surface(96, 12)
t0 = time.time(); ORB = {(th, ph): C.orbits(X, Y, Z, th, ph) for th in TH for ph in PHIS}
print(f"# {len(data)} curves, T = {Ts}, phi = {PHIS}; orbits traced in {time.time()-t0:.0f} s", flush=True)
for k, (th, r, s) in sorted(data.items()): print(f"#   T={k[0]:>2} phi={k[1]:>2}: {len(th)} pts, theta 0-{th[-1]:.0f}, rho(0) {r[0]:.4e}, noise {s/r[0]*1e6:.1f} ppm")
def curve(gfun, ph):
    r = np.array([1/C.sigma_zz(*ORB[(th, ph)], W, gfun) for th in TH]); return CubicSpline(TH, r)
def resid_T(gfun, T, kappa):
    out = []
    for ph in PHIS:
        if (T, ph) not in data: continue
        th, r, s = data[(T, ph)]; out.append((kappa*curve(gfun, ph)(th) - r)/s)
    return np.concatenate(out)
c2 = lambda ph: np.abs(np.cos(2*ph))
def G_their(gi, ga, nu): return lambda ph: (gi + ga*c2(ph)**nu)*1e12
# ---------- per-T validation fit (nu = 12 fixed, own kappa) ----------
K0 = None
print("\n## per-T fits, their model, nu = 12 fixed (compare ED Table 2: G_iso 9.63/10.66/11.94/12.60, G_an 63.9/63.6/63.6/63.8)")
pert = {}
for T in Ts:
    def res(p): return resid_T(G_their(p[0], p[1], 12.0), T, p[2])
    r0 = data[(T, 0)][1][0]; k0 = r0*C.sigma_zz(*ORB[(0.0, 0)], W, G_their(10, 64, 12))
    f = least_squares(res, [10.0, 64.0, k0], x_scale=[1, 10, k0*0.05], diff_step=1e-4)
    J = f.jac; cov = np.linalg.pinv(J.T@J)*(2*f.cost/max(1, len(f.fun)-3)); e = np.sqrt(np.diag(cov))
    pert[T] = f.x; print(f"T={T:>2}: G_iso {f.x[0]:.3f} ± {e[0]:.3f}, G_an {f.x[1]:.2f} ± {e[1]:.2f}, kappa {f.x[2]:.4e}, chi2/N {2*f.cost/len(f.fun):.2f}", flush=True)
kap = np.mean([pert[T][2] for T in Ts])
gi = np.array([pert[T][0] for T in Ts]); ga = np.array([pert[T][1] for T in Ts])
print(f"slopes from per-T fits: dG_iso/dT {np.polyfit(Ts, gi, 1)[0]:.4f}, dG_an/dT {np.polyfit(Ts, ga, 1)[0]:+.4f} ps^-1/K; kappa spread {np.ptp([pert[T][2] for T in Ts])/kap*100:.2f}%")
def fitreport(name, f, labels):
    J = f.jac; dof = max(1, len(f.fun)-len(f.x)); red = 2*f.cost/dof; cov = np.linalg.pinv(J.T@J)*red; e = np.sqrt(np.diag(cov))
    print(f"\n## {name}: chi2 = {2*f.cost:.1f}, N = {len(f.fun)}, chi2/dof = {red:.3f}")
    for l, v, s in zip(labels, f.x, e): print(f"   {l:10s} {v:+.4f} ± {s:.4f}")
    return cov, red
# ---------- M0: joint, nu shared ----------
nT = len(Ts)
if run("M0"):
    def res0(p):
        nu, kappa = p[0], p[1]*kap
        return np.concatenate([resid_T(G_their(p[2+i], p[2+nT+i], nu), T, kappa) for i, T in enumerate(Ts)])
    p0 = [12.0, 1.0] + list(gi) + list(ga)
    f0 = least_squares(res0, p0, x_scale=[1, 0.01] + [1]*nT + [10]*nT, diff_step=1e-4)
    cov0, red0 = fitreport("M0 (their model, one nu for all T, one kappa)", f0, ["nu", "kappa/k0"] + [f"Giso{T}" for T in Ts] + [f"Gan{T}" for T in Ts])
    Tv = np.array(Ts, float); A_ = np.vstack([Tv, np.ones(nT)]).T
    L = np.linalg.pinv(A_)[0]                        # slope operator
    ia = slice(2+nT, 2+2*nT); ii = slice(2, 2+nT)
    sa = L@f0.x[ia]; ssa = np.sqrt(L@cov0[ia, ia]@L); si = L@f0.x[ii]; ssi = np.sqrt(L@cov0[ii, ii]@L)
    print(f"   dG_iso/dT = {si:.4f} ± {ssi:.4f}; dG_an/dT = {sa:+.4f} ± {ssa:.4f} ps^-1/K; ratio an/iso = {sa/si:+.3f} ± {ssa/si:.3f}")
# ---------- M1: physical T-linear model with antinode excess A ----------
phg = np.linspace(0, np.pi/2, 4001)
def G1(G0, Gk, nu, s, A, T): m = np.mean(1 + A*c2(phg)**2); return lambda ph: (G0 + Gk*c2(ph)**nu + s*T*(1 + A*c2(ph)**2)/m)*1e12
def res1(p, Afix=None):
    G0, Gk, nu, s, kr = p[:5]; A = p[5] if Afix is None else Afix
    return np.concatenate([resid_T(G1(G0, Gk, nu, s, A, T), T, kr*kap) for T in Ts])
p1 = [8.61, 58.9, 12.1, 0.161, 1.0728, 0.0]; red1 = None   # start at the M0 optimum (first pass from a generic start stalled in a worse minimum)
if run("M1"):
    f1 = least_squares(res1, p1, x_scale=[1, 10, 1, 0.02, 0.01, 0.2], bounds=([0, 0, 2, 0, 0.5, -0.9], [50, 300, 40, 2, 2, 20]), diff_step=1e-4)
    cov1, red1 = fitreport("M1 (G0 + Gk c2^nu + s T (1 + A c2^2), all T, one kappa)", f1, ["G0", "Gk", "nu", "s", "kappa/k0", "A"])
    print(f"   antinode/node of the T-linear part = 1 + A = {1+f1.x[5]:.3f} ± {np.sqrt(cov1[5,5]):.3f}")
    print("\n## M1 profile in A (rest refitted); dchi2 scaled by chi2/dof of M1")
    prof = []
    for A in (-0.25, -0.1, 0.0, 0.1, 0.2, 0.3, 0.5, 1.0, 1.5):
        f = least_squares(lambda p: res1(p, A), f1.x[:5], x_scale=[1, 10, 1, 0.02, 0.01], bounds=([0, 0, 2, 0, 0.5], [50, 300, 40, 2, 2]), diff_step=1e-4)
        prof.append((A, 2*f.cost)); print(f"   A = {A:+.2f} (an/node {1+A:.2f}): chi2 = {2*f.cost:.1f}, dchi2/red = {(2*f.cost-2*f1.cost)/red1:.2f}, s = {f.x[3]:.4f}, nu = {f.x[2]:.2f}", flush=True)
else:
    class _F: pass
    f1 = _F(); f1.x = np.array(p1)
# ---------- M2: lattice profiles ----------
if PROF and run("M2"):
    P = json.load(open(PROF)); print("\n## M2: T-linear profile from the lattice (n = 0.80), dchi2 vs best, scaled by chi2/dof of M1")
    rows = []
    for lab, (cg, gg) in P.items():
        if XIS and float(re.findall(r"xi=([\d.]+)", lab)[0]) not in XIS: continue
        cg, gg = np.array(cg), np.array(gg); m = np.mean(np.interp(c2(phg), cg, gg))
        def res2(p, cg=cg, gg=gg, m=m):
            G0, Gk, nu, s, kr = p
            return np.concatenate([resid_T(lambda ph, T=T: (G0 + Gk*c2(ph)**nu + s*T*np.interp(c2(ph), cg, gg)/m)*1e12, T, kr*kap) for T in Ts])
        f = least_squares(res2, f1.x[:5], x_scale=[1, 10, 1, 0.02, 0.01], bounds=([0, 0, 2, 0, 0.5], [50, 300, 40, 2, 2]), diff_step=1e-4)
        rows.append((lab, 2*f.cost, f.x)); print(f"   {lab:36s} chi2 = {2*f.cost:.1f}  s = {f.x[3]:.4f}  nu = {f.x[2]:.2f}  G0 = {f.x[0]:.2f}", flush=True)
    best = min(r[1] for r in rows); red1 = red1 or best/(sum(len(data[k][0]) for k in data)-5)
    for lab, c, x in sorted(rows, key=lambda r: float(re.findall(r"xi=([\d.]+)", r[0])[0])): print(f"   {lab:36s} dchi2/red = {(c-best)/red1:7.2f}")
print(f"\n# done in {time.time()-t0:.0f} s")
