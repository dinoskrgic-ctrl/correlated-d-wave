"""Angular profile of the random coupling's T-linear single-particle rate on the lattice Fermi surface (k4 saddles),
as a function of |cos 2phi| (phi = azimuth about Gamma), normalized to mean 1.  Same code as ramshaw_R/k4_profile.py.
usage: python3 -I profiles.py out.json saddle1.npz saddle2.npz ...   (needs ../run on the path for tb.py, k4_point.py)"""
import sys, json, os
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "runs"))
import numpy as np, tb
def fgrid(xi, n):
    ix = np.minimum(np.arange(n), n-np.arange(n)); R2 = ix[:, None]**2 + ix[None, :]**2
    if xi <= 0: f = np.zeros((n, n)); f[0, 0] = 1.0; return f
    return np.exp(-R2/(2*xi**2))
def smear(F, f): return np.fft.fft2(f*np.fft.ifft2(F, axes=(-2, -1)), axes=(-2, -1)).real
XI = None
if sys.argv[2].startswith("--xi="): XI = [float(x) for x in sys.argv[2][5:].split(",")]; files = sys.argv[3:]
else: files = sys.argv[2:]
out = {}
for fn, xi_o in [(f, x) for f in files for x in (XI or [None])]:
    d = dict(np.load(fn)); T = float(d["T"]); G2 = float(d["G2"]); ell = float(d["ell"]); xi = float(d["xi"]) if xi_o is None else xi_o; tb.M2 = float(d["M2"])
    bath = tb.Bath(d); band = tb.Band(d); sh = tb.shells(band, T, 24, 33, 8)
    bath.table(sh["de"], sh["Ne"]); bath.K = smear(bath.K, fgrid(xi, bath.nf))
    with np.errstate(divide="ignore", invalid="ignore"):
        r = tb.boltzmann(bath, sh, ell*G2, 0.0, which=("glue",))
    n2, Ne = sh["n2"], sh["Ne"]; c = slice((Ne//2)*n2, (Ne//2+1)*n2)
    kx, ky = sh["kx"][c], sh["ky"][c]; c2 = np.abs(np.cos(2*np.arctan2(ky, kx))); G = r["G_g"][c]/T
    o = np.argsort(c2); g = G[o]/G[o].mean()
    lab = f"{os.path.basename(os.path.dirname(os.path.abspath(fn)))} l={ell:g} xi={xi:g} (an/node {g[-1]/g[0]:.2f})"
    out[lab] = [c2[o].tolist(), g.tolist()]; print(lab, flush=True)
json.dump(out, open(sys.argv[1], "w"))
