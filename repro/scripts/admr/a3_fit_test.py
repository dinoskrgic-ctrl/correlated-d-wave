"""Would Grissonnanche et al.'s ADMR fit (1/tau = G_iso + G_an |cos 2phi|^12, refit at each T, band fixed) see an
antinode-heavy T-linear rate?  Synthetic rho_zz(theta, phi) at T = 6, 12, 20, 25 K is generated with
  Gamma_true(phi, T) = G0 + 63.8 |cos 2phi|^12 + s T g(|cos 2phi|)
(g = a T-linear profile, normalized to mean 1 over phi), then refitted with their model.  Output: fitted d G_an/dT as a
fraction of fitted d G_iso/dT, to compare with the measured 2-sigma bound 0.40 (a1_output.txt).
usage: python3 -I a3_fit_test.py [profiles.json]   (json: {label: [[c2 grid], [g values]]}; default = analytic family)"""
import sys, json, time; sys.path.insert(0, "."); import numpy as np, chambers as C
from scipy.optimize import least_squares
X, Y, Z, W = C.fermi_surface(96, 12)
TH = np.arange(0, 91, 5); PHI = (0, 15, 30, 45)
t0 = time.time(); ORB = {(th, ph): C.orbits(X, Y, Z, th, ph) for th in TH for ph in PHI}; print(f"orbits traced in {time.time()-t0:.0f} s", flush=True)
def rho(gfun):
    return np.array([[1/C.sigma_zz(*ORB[(th, ph)], W, gfun) for th in TH] for ph in PHI])
def model(p, nu=12):
    gi, ga = p[0]*1e12, p[1]*1e12
    if len(p) > 2: nu = p[2]
    return lambda ph: gi + ga*np.abs(np.cos(2*ph))**nu
def fit(data, p0, shape_only=False):
    if NUFREE: p0 = list(p0) + [12.0]
    def res(p):
        r = rho(model(p))
        if shape_only: r = r/r[0, 0]*data[0, 0]
        return ((r - data)/data).ravel()
    if NUFREE: return least_squares(res, p0, x_scale=[1, 10, 1], bounds=([0, 0, 4], [100, 300, 30]), diff_step=1e-4, xtol=1e-12, ftol=1e-14).x
    return least_squares(res, p0, x_scale=[1, 10], diff_step=1e-4, xtol=1e-12, ftol=1e-14).x
Ts = np.array([6., 12., 20., 25.]); G0 = 8.73; s_iso = 0.157
NUFREE = "--nufree" in sys.argv; sys.argv = [a for a in sys.argv if a != "--nufree"]
SHAPE = "--shape" in sys.argv; sys.argv = [a for a in sys.argv if a != "--shape"]
if len(sys.argv) > 1:
    P = json.load(open(sys.argv[1])); profs = {k: (np.array(v[0]), np.array(v[1])) for k, v in P.items()}
else:
    c2 = np.linspace(0, 1, 201); profs = {}
    for A in (0.0, 0.5, 1.5, 4.5):                  # g = 1 + A c2^2: antinode/node = 1 + A
        profs[f"1+{A}c2^2 (an/node {1+A:.2f})"] = (c2, 1 + A*c2**2)
phis = np.linspace(0, np.pi/2, 2001)
for lab, (c2g, gg) in profs.items():
    gmean = np.interp(np.abs(np.cos(2*phis)), c2g, gg).mean()
    out = {}
    for so in ((False, True) if SHAPE else (False,)):
        fits = []
        for T in Ts:
            g = lambda ph, T=T: (G0 + 63.8*np.abs(np.cos(2*ph))**12 + s_iso*T*np.interp(np.abs(np.cos(2*ph)), c2g, gg)/gmean)*1e12
            fits.append(fit(rho(g), [G0 + s_iso*T, 63.8], shape_only=so))
        fits = np.array(fits); si = np.polyfit(Ts, fits[:, 0], 1)[0]; sa = np.polyfit(Ts, fits[:, 1], 1)[0]
        out[so] = (si, sa, fits)
    a = out[False]; b = out.get(True)
    nu = f" nu(T) {np.round(a[2][:,2],2)}" if NUFREE else ""
    sh = f" | shape-only ratio {b[1]/b[0]:+.3f}" if b else ""
    print(f"{lab:40s} | dG_iso/dT {a[0]:.4f}, dG_an/dT {a[1]:+.4f}, ratio {a[1]/a[0]:+.3f} | G_an(T) {np.round(a[2][:,1],2)}{nu}{sh}", flush=True)
