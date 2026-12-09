"""Second formulation of the joint refit of the published Nd-LSCO ADMR (see r2_realdata.py for data, band and noise).
Why: with one geometric factor kappa, the absolute rho_zz(0, T) at each T is known to ~30 ppm, far better than any
model of the isotropic rate matches it (the published parameters reproduce rho_zz(T) only to 0.6%). In r2_realdata.py
M1/M2 force G_iso(T) to be exactly linear, so their chi^2 is dominated by the four absolute levels, and nu and the
anisotropy are distorted to fit them (nu 11.43 vs 12.10, chi^2 2.8M vs 1.1M for M0). Here the isotropic rate is free at
each T (as in M0 and in the published fits), which absorbs the levels, and only the ANGLE dependence decides the
anisotropic T-linear part:
  M1p : 1/tau = G_iso(T) + Gk c2^nu + b T (c2^2 - <c2^2>)                         b free (8 parameters)
        antinode/node of the T-linear part 1 + A, with A = b/(sig - b<c2^2>)... reported via A = b/(s_iso + ...) below
  M1pA: same with b fixed by A on a grid: b = sig*A/(1 + A<c2^2>) so that sig T (1 + A c2^2)/<1 + A c2^2> - sig T
        has the same anisotropic part; sig = 0.1612 ps^-1/K (M0 slope of G_iso)
  M2p : 1/tau = G_iso(T) + Gk c2^nu + sig T (g_xi(phi) - 1), g_xi the lattice profile (unit mean), sig fixed
usage: python3 -I r2_joint2.py DATA_DIR PROF_JSON --model=M1p|M1pA|M2p [--As=..] [--xis=..] > out.txt"""
import sys, os, json, time, glob, re; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, chambers as C
from scipy.optimize import least_squares
from scipy.signal import savgol_filter
from scipy.interpolate import CubicSpline
MODEL = "M1p"; XIS = None; AS = [-0.2, 0.2, 0.4]; DROP = None
for a_ in list(sys.argv):
    if a_.startswith("--model="): MODEL = a_[8:]; sys.argv.remove(a_)
    if a_.startswith("--xis="): XIS = [float(x) for x in a_[6:].split(",")]; sys.argv.remove(a_)
    if a_.startswith("--As="): AS = [float(x) for x in a_[5:].split(",")]; sys.argv.remove(a_)
    if a_.startswith("--drop="): DROP = int(a_[7:]); sys.argv.remove(a_)        # jackknife: leave one temperature out
DD, PROF = sys.argv[1], sys.argv[2]
data = {}
for f in sorted(glob.glob(os.path.join(DD, "Fig2a_H45T*phi*.dat"))):
    T, ph = map(int, re.findall(r"T(\d+)phi(\d+)", f)[0]); d = np.loadtxt(f)
    if T == DROP: continue
    data[(T, ph)] = (d[:, 0], d[:, 1], np.sqrt(np.mean((d[:, 1]-savgol_filter(d[:, 1], 21, 3))**2)))
Ts = sorted({k[0] for k in data}); PHIS = sorted({k[1] for k in data}); nT = len(Ts)
TH = np.arange(0, 101, 5.0); X, Y, Z, W = C.fermi_surface(96, 12)
t0 = time.time(); ORB = {(th, ph): C.orbits(X, Y, Z, th, ph) for th in TH for ph in PHIS}
N = sum(len(v[0]) for v in data.values()); print(f"# {len(data)} curves, {N} points; model {MODEL}; orbits in {time.time()-t0:.0f} s", flush=True)
KAP = np.mean([9.9344e-01, 1.1286e+00, 1.2538e+00, 1.3255e+00])          # mean per-T kappa (r2_M0.txt), the unit of kappa
SIG = 0.1612                                                              # M0 slope of G_iso, ps^-1/K
c2 = lambda ph: np.abs(np.cos(2*ph)); phg = np.linspace(0, np.pi/2, 4001); MC2 = np.mean(c2(phg)**2)
def resid_T(gfun, T, kappa):
    out = []
    for ph in PHIS:
        if (T, ph) not in data: continue
        th, r, s = data[(T, ph)]
        rm = CubicSpline(TH, [1/C.sigma_zz(*ORB[(t, ph)], W, gfun) for t in TH])(th); out.append((kappa*rm - r)/s)
    return np.concatenate(out)
def make_res(extra):       # extra(ph, T) = anisotropic T-linear part in ps^-1
    def res(p):
        gi, Gk, nu, kr = p[:nT], p[nT], p[nT+1], p[nT+2]
        return np.concatenate([resid_T(lambda ph, T=T, g=gi[i]: (g + Gk*c2(ph)**nu + extra(ph, T, p))*1e12, T, kr*KAP) for i, T in enumerate(Ts)])
    return res
GI0 = {6: 9.5832, 12: 10.5819, 20: 11.8575, 25: 12.6518}
p0 = [GI0[T] for T in Ts] + [58.86, 12.0978, 1.0728]; xs = [1]*nT + [10, 1, 0.01]
def fit(res, p, xsc):
    f = least_squares(res, p, x_scale=xsc, diff_step=1e-4); J = f.jac; dof = len(f.fun)-len(f.x)
    red = 2*f.cost/dof; e = np.sqrt(np.diag(np.linalg.pinv(J.T@J)*red)); return f, red, e
lab = [f"Giso{T}" for T in Ts] + ["Gk", "nu", "kappa/k0"]
if MODEL == "M1p":
    f, red, e = fit(make_res(lambda ph, T, p: p[-1]*T*(c2(ph)**2 - MC2)), p0 + [0.0], xs + [0.01])
    print(f"## M1p: chi2 = {2*f.cost:.1f}, N = {N}, chi2/dof = {red:.2f}")
    for l, v, s in zip(lab + ["b"], f.x, e): print(f"   {l:9s} {v:+.4f} ± {s:.4f}")
    b, sb = f.x[-1], e[-1]; s_iso = np.polyfit(Ts, f.x[:nT], 1)[0]
    # T-linear part = s_iso T + b T (c2^2 - <c2^2>): node (c2 = 0) s_iso - b<c2^2>, antinode (c2 = 1) s_iso + b(1 - <c2^2>)
    an, nd = s_iso + b*(1-MC2), s_iso - b*MC2
    print(f"   slope of G_iso {s_iso:.4f}; T-linear antinode/node = {an/nd:.3f}; d(ratio)/db = {(1/nd + an*MC2/nd**2):.2f}, so ± {sb*(1/nd + an*MC2/nd**2):.3f} formal")
elif MODEL == "M0b":     # M0 (Gamma_an free at each T) plus the broad T-linear anisotropy b
    def res(p):
        gi, ga, nu, kr, b = p[:nT], p[nT:2*nT], p[2*nT], p[2*nT+1], p[2*nT+2]
        return np.concatenate([resid_T(lambda ph, T=T, g=gi[i], a=ga[i]: (g + a*c2(ph)**nu + b*T*(c2(ph)**2 - MC2))*1e12, T, kr*KAP) for i, T in enumerate(Ts)])
    f, red, e = fit(res, p0[:nT] + [58.86]*nT + [12.0978, 1.0728, 0.0], [1]*nT + [10]*nT + [1, 0.01, 0.01])
    print(f"## M0b: chi2 = {2*f.cost:.1f}, N = {N}, chi2/dof = {red:.2f}")
    for l, v, s in zip([f"Giso{T}" for T in Ts] + [f"Gan{T}" for T in Ts] + ["nu", "kappa/k0", "b"], f.x, e): print(f"   {l:9s} {v:+.4f} ± {s:.4f}")
    b, sb = f.x[-1], e[-1]; s_iso = np.polyfit(Ts, f.x[:nT], 1)[0]; an, nd = s_iso + b*(1-MC2), s_iso - b*MC2
    print(f"   slope of G_iso {s_iso:.4f}, of G_an {np.polyfit(Ts, f.x[nT:2*nT], 1)[0]:+.4f}; T-linear antinode/node = {an/nd:.3f} ± {sb*(1/nd + an*MC2/nd**2):.3f} formal")
elif MODEL == "M2f":     # M0b with the broad term replaced by the lattice profile; its amplitude sa free, compare with the G_iso slope
    P = json.load(open(PROF))
    for k, (cg, gg) in P.items():
        xi = float(re.findall(r"xi=([\d.]+)", k)[0])
        if XIS and xi not in XIS: continue
        cg, gg = np.array(cg), np.array(gg); m = np.mean(np.interp(c2(phg), cg, gg))
        def res(p, cg=cg, gg=gg, m=m):
            gi, ga, nu, kr, sa = p[:nT], p[nT:2*nT], p[2*nT], p[2*nT+1], p[2*nT+2]
            return np.concatenate([resid_T(lambda ph, T=T, g=gi[i], a=ga[i]: (g + a*c2(ph)**nu + sa*T*(np.interp(c2(ph), cg, gg)/m - 1))*1e12, T, kr*KAP) for i, T in enumerate(Ts)])
        f, red, e = fit(res, p0[:nT] + [58.86]*nT + [12.0978, 1.0728, SIG], [1]*nT + [10]*nT + [1, 0.01, 0.02])
        s_iso = np.polyfit(Ts, f.x[:nT], 1)[0]
        print(f"   {k:36s} chi2 = {2*f.cost:.1f}  nu = {f.x[2*nT]:.3f}  sa = {f.x[-1]:.4f} ± {e[-1]:.4f}  s_iso = {s_iso:.4f}  sa/s_iso = {f.x[-1]/s_iso:.3f}  G_an slope {np.polyfit(Ts, f.x[nT:2*nT], 1)[0]:+.4f}", flush=True)
elif MODEL == "M1pA":
    for A in AS:
        b = SIG*A/(1 + A*MC2)
        f, red, e = fit(make_res(lambda ph, T, p, b=b: b*T*(c2(ph)**2 - MC2)), p0, xs)
        print(f"   A = {A:+.2f} (an/node {1+A:.2f}): chi2 = {2*f.cost:.1f}  nu = {f.x[nT+1]:.3f}  Gk = {f.x[nT]:.2f}", flush=True)
elif MODEL == "M2p":
    P = json.load(open(PROF))
    for k, (cg, gg) in P.items():
        xi = float(re.findall(r"xi=([\d.]+)", k)[0])
        if XIS and xi not in XIS: continue
        cg, gg = np.array(cg), np.array(gg); m = np.mean(np.interp(c2(phg), cg, gg))
        f, red, e = fit(make_res(lambda ph, T, p, cg=cg, gg=gg, m=m: SIG*T*(np.interp(c2(ph), cg, gg)/m - 1)), p0, xs)
        print(f"   {k:36s} chi2 = {2*f.cost:.1f}  nu = {f.x[nT+1]:.3f}  Gk = {f.x[nT]:.2f}  kappa {f.x[nT+2]:.4f}", flush=True)
print(f"# done in {time.time()-t0:.0f} s")
