"""K4 post-processing: transport (Boltzmann) and electron entropy for a random coupling with correlation length xi_L.
The random part's kernel is the boson spectrum smeared in q:  K_l(q) = sum_r f(r) e^{-iqr} K(r),  f(r) = exp(-r^2/2 xi_L^2)  (f = delta for xi_L = 0,
which gives the momentum-independent local kernel of tb.py).  Glue, random part and both together are solved with the same Boltzmann matrix
(in-scattering included, so a forward-peaked random part is treated correctly).  Entropy: window average on the fine energy grid (dx = 0.25, nfs = 64).
usage: python3 -I k4_point.py file.npz ...   -> one json line per file"""
import sys, json, time
sys.path.insert(0, __import__("os").path.dirname(__import__("os").path.abspath(__file__)))
import numpy as np, tb
ws = np.geomspace(1e-5, 6.0, 300); xs = np.arange(-6, 6.0001, 0.25); NFS = 64
def fgrid(xi, n):
    ix = np.minimum(np.arange(n), n-np.arange(n)); R2 = ix[:, None]**2 + ix[None, :]**2
    if xi <= 0: f = np.zeros((n, n)); f[0, 0] = 1.0; return f
    return np.exp(-R2/(2*xi**2))
def smear(F, f):                         # F on the fine q grid (last two axes)
    return np.fft.fft2(f*np.fft.ifft2(F, axes=(-2, -1)), axes=(-2, -1)).real
def interp(F, n, qx, qy):
    x = np.mod(qx, 2*np.pi)*n/(2*np.pi); y = np.mod(qy, 2*np.pi)*n/(2*np.pi)
    i0 = np.floor(x).astype(int) % n; j0 = np.floor(y).astype(int) % n; fx = x-np.floor(x); fy = y-np.floor(y); i1 = (i0+1) % n; j1 = (j0+1) % n
    return F[..., i0, j0]*(1-fx)*(1-fy) + F[..., i1, j0]*fx*(1-fy) + F[..., i0, j1]*(1-fx)*fy + F[..., i1, j1]*fx*fy
for fn in sys.argv[1:]:
    t0 = time.time(); d = dict(np.load(fn)); T = float(d["T"]); G2 = float(d["G2"]); ell = float(d["ell"]); xi = float(d["xi"])
    tb.M2 = float(d["M2"]); g2, g2p = (1-ell)*G2, ell*G2
    bath = tb.Bath(d); band = tb.Band(d); sh = tb.shells(band, T, 24, 33, 8); f = fgrid(xi, bath.nf)
    bath.table(sh["de"], sh["Ne"]); K = bath.K.copy(); Kl = smear(K, f)
    with np.errstate(divide="ignore", invalid="ignore"):
        bath.K = g2*K + g2p*Kl; full = tb.boltzmann(bath, sh, 1.0, 0.0, which=("full",))
        bath.K = K; glue = tb.boltzmann(bath, sh, g2, 0.0, which=("glue",)) if g2 > 0 else {"Gtr_glue": 0.0}
        bath.K = Kl; leak = tb.boltzmann(bath, sh, g2p, 0.0, which=("glue",)) if g2p > 0 else {"Gtr_glue": 0.0, "Grta_glue": 0.0, "G_g": np.ones(sh["kx"].size)*np.nan}
    # node / antinode single-particle rate of the random part on the Fermi shell
    n2, Ne = sh["n2"], sh["Ne"]; c = slice((Ne//2)*n2, (Ne//2+1)*n2); kx, ky = sh["kx"][c], sh["ky"][c]
    dd = np.abs(kx-ky); iN, iA = int(np.argmin(dd)), int(np.argmax(dd))
    GlN, GlA = float(leak["G_g"][c][iN]/T), float(leak["G_g"][c][iA]/T)
    # entropy: smeared random-part spectrum on the fine grid, all w at once
    Bf = np.array([bath.B(bath.Mf, bath.gamf, bath.iGamf, w) for w in ws]); Blf = smear(Bf, f) if xi > 0 else None
    rows = []
    for e in xs*T:
        g, _, Ntot, _, _ = tb.a2F_dos(bath, band, g2, 0.0, ws, nfs=NFS, e0=e)
        if xi > 0:
            okx, oky, W, hole = band.octant(e, NFS)
            ops = [(1, 1, 0), (-1, 1, 0), (1, -1, 0), (-1, -1, 0), (1, 1, 1), (-1, 1, 1), (1, -1, 1), (-1, -1, 1)]
            KX = np.concatenate([sx*(oky if sw else okx) for sx, sy, sw in ops]); KY = np.concatenate([sy*(okx if sw else oky) for sx, sy, sw in ops])
            WW = np.concatenate([W]*8); nk = WW/WW.sum(); wo = W/W.sum()
            Bq = interp(Blf, bath.nf, okx[:, None]-KX[None, :], oky[:, None]-KY[None, :])          # (nw, no, 8no)
            l = g2p*Ntot*np.einsum("wij,j,i->w", Bq, nk, wo)
        else:
            l = g2p*Ntot*bath.Bloc(ws)
        rows.append((Ntot, tb.lamS(g, ws, T), tb.lamS(l, ws, T)))
    rows = np.array(rows); w = rows[:, 0]*xs**2/np.cosh(xs/2)**2; w /= w.sum()
    print(json.dumps(dict(file=fn.split("/")[-1], ell=ell, xi=xi, T=T, M2=tb.M2, a=float(full["Gtr_full"]/T), ag=float(glue["Gtr_glue"]/T), al=float(leak["Gtr_glue"]/T),
          al_rta=float(leak["Grta_glue"]/T), Lg=float(w @ rows[:, 1]), Ll=float(w @ rows[:, 2]), Lg0=float(np.interp(0, xs, rows[:, 1])), Ll0=float(np.interp(0, xs, rows[:, 2])),
          GlN=GlN, GlA=GlA, lam_d=float(d["lam_d"]), lam_d_glue_only=float(d["lam_d_glue_only"]) if "lam_d_glue_only" in d else float("nan"), Z=float(d["Z"]), sZ=float(d["leak_share"]), sec=round(time.time()-t0, 1))), flush=True)
