"""Integer-nu version of the refit (Grissonnanche et al. quote nu as an integer, 12 +- 1, refitted at each T):
for each T, fit (G_iso, G_an) at nu = 11, 12, 13 and keep the nu with the smallest residual.  usage: python3 -I a4_integer_nu.py profiles.json"""
import sys, json; sys.path.insert(0, "."); import numpy as np, chambers as C
from scipy.optimize import least_squares
X, Y, Z, W = C.fermi_surface(96, 12); TH = np.arange(0, 91, 5); PHI = (0, 15, 30, 45)
ORB = {(th, ph): C.orbits(X, Y, Z, th, ph) for th in TH for ph in PHI}
rho = lambda g: np.array([[1/C.sigma_zz(*ORB[(th, ph)], W, g) for th in TH] for ph in PHI])
P = json.load(open(sys.argv[1])); Ts = np.array([6., 12., 20., 25.]); G0 = 8.73; s_iso = 0.157
phis = np.linspace(0, np.pi/2, 2001)
for lab, (c2g, gg) in P.items():
    c2g, gg = np.array(c2g), np.array(gg); gm = np.interp(np.abs(np.cos(2*phis)), c2g, gg).mean(); rows = []
    for T in Ts:
        data = rho(lambda ph: (G0 + 63.8*np.abs(np.cos(2*ph))**12 + s_iso*T*np.interp(np.abs(np.cos(2*ph)), c2g, gg)/gm)*1e12)
        best = None
        for nu in (11, 12, 13):
            r = least_squares(lambda p: ((rho(lambda ph: (p[0] + p[1]*np.abs(np.cos(2*ph))**nu)*1e12) - data)/data).ravel(),
                              [G0 + s_iso*T, 63.8], x_scale=[1, 10], diff_step=1e-4, xtol=1e-12, ftol=1e-14)
            if best is None or r.cost < best[0]: best = (r.cost, nu, r.x)
        rows.append((best[1], *best[2]))
    rows = np.array(rows); si = np.polyfit(Ts, rows[:, 1], 1)[0]; sa = np.polyfit(Ts, rows[:, 2], 1)[0]
    print(f"{lab:40s} | integer nu(T) {rows[:,0].astype(int)} | G_an(T) {np.round(rows[:,2],2)} | ratio {sa/si:+.3f}", flush=True)
