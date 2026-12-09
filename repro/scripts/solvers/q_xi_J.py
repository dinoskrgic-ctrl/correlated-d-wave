"""[Copy: identical to knob_survey/tc_map/scripts/q_xi.py except tb.J is read from the npz (narrow-boson saddles).]
Q on the correlated-YSYK saddles (Skrgic & Stojkovic), any (ell, xi_L).
Per saddle (no re-solve, unchanged tb.py):
  a      = Gamma_tr/T of glue + smeared random part together (linearised Boltzmann with in-scattering, as k4_point.py)
  ag, al = each part alone
  B_PK   = log coefficient of C/T from the electron mass enhancement at fixed boson spectrum (as uniform_coupling/q_pk.py):
           lam_S(T e^u), u in [-0.6, 0.6], cubic fit, B = -(lam' + lam''), units of gamma_b; glue and random part separately.
           Random part with xi_L > 0: a2F built from the smeared spectrum K_l(q) = sum_r f(r) e^{-iqr} K(r), f = exp(-r^2/2xi^2).
  Q_once = a / (B_glue + B_leak)
  an/node of the T-linear single-particle rate on the Fermi shell: random part (profiles.py definition, used for the ADMR refit)
           and total (glue + random), extreme points of |cos 2phi|.
usage: python3 -I q_xi.py RUNS_DIR file.npz [file.npz ...] -> one json line per file"""
import sys, os, json, time
sys.path.insert(0, sys.argv[1])
import numpy as np, tb
ws = np.geomspace(1e-5, 6.0, 400); NFS = 48
def fgrid(xi, n):
    ix = np.minimum(np.arange(n), n-np.arange(n)); R2 = ix[:, None]**2 + ix[None, :]**2
    if xi <= 0: f = np.zeros((n, n)); f[0, 0] = 1.0; return f
    return np.exp(-R2/(2*xi**2))
def smear(F, f): return np.fft.fft2(f*np.fft.ifft2(F, axes=(-2, -1)), axes=(-2, -1)).real
def interp(F, n, qx, qy):
    x = np.mod(qx, 2*np.pi)*n/(2*np.pi); y = np.mod(qy, 2*np.pi)*n/(2*np.pi)
    i0 = np.floor(x).astype(int) % n; j0 = np.floor(y).astype(int) % n; fx = x-np.floor(x); fy = y-np.floor(y); i1 = (i0+1) % n; j1 = (j0+1) % n
    return F[..., i0, j0]*(1-fx)*(1-fy) + F[..., i1, j0]*fx*(1-fy) + F[..., i0, j1]*(1-fx)*fy + F[..., i1, j1]*fx*fy
def Bfit(a2, T):
    u = np.linspace(-0.6, 0.6, 13); L = np.array([tb.lamS(a2, ws, T*np.exp(x), nu=801, umax=60.0) for x in u]); c = np.polyfit(u, L, 3)
    return float(c[3]), float(-(c[2] + 2*c[1])), float(np.abs(np.polyval(c, u)-L).max())
def anode(G, sh, T):
    n2, Ne = sh["n2"], sh["Ne"]; c = slice((Ne//2)*n2, (Ne//2+1)*n2); kx, ky = sh["kx"][c], sh["ky"][c]
    c2 = np.abs(np.cos(2*np.arctan2(ky, kx))); g = G[c]/T; o = np.argsort(c2); return float(g[o][-1]/g[o][0])
def ends(G, sh, T):                        # (node, antinode) single-particle rate / T on the Fermi shell
    n2, Ne = sh["n2"], sh["Ne"]; c = slice((Ne//2)*n2, (Ne//2+1)*n2); kx, ky = sh["kx"][c], sh["ky"][c]
    c2 = np.abs(np.cos(2*np.arctan2(ky, kx))); g = G[c]/T; o = np.argsort(c2); return [float(g[o][0]), float(g[o][-1])]
for fn in sys.argv[2:]:
    t0 = time.time(); d = dict(np.load(fn)); T = float(d["T"]); G2 = float(d["G2"]); ell = float(d["ell"]); xi = float(d["xi"])
    tb.M2 = float(d["M2"]); tb.J = float(d["J"]) if "J" in d else 1.0; g2, g2p = (1-ell)*G2, ell*G2
    bath = tb.Bath(d); band = tb.Band(d); sh = tb.shells(band, T, 24, 33, 8); f = fgrid(xi, bath.nf)
    bath.table(sh["de"], sh["Ne"]); K = bath.K.copy(); Kl = smear(K, f)
    with np.errstate(divide="ignore", invalid="ignore"):
        bath.K = g2*K + g2p*Kl; full = tb.boltzmann(bath, sh, 1.0, 0.0, which=("full",))
        bath.K = K; glue = tb.boltzmann(bath, sh, g2, 0.0, which=("glue",)) if g2 > 0 else None
        bath.K = Kl; leak = tb.boltzmann(bath, sh, g2p, 0.0, which=("glue",)) if g2p > 0 else None
    rec = dict(file=os.path.relpath(fn, sys.argv[1]), ell=ell, xi=xi, T=T, M2=tb.M2, a=float(full["Gtr_full"]/T),
               ag=float(glue["Gtr_glue"]/T) if glue else 0.0, al=float(leak["Gtr_glue"]/T) if leak else 0.0,
               an_tot=anode(full["G_g"], sh, T), an_rand=anode(leak["G_g"], sh, T) if leak else float("nan"),
               an_glue=anode(glue["G_g"], sh, T) if glue else float("nan"),
               NA_tot=ends(full["G_g"], sh, T), NA_glue=ends(glue["G_g"], sh, T) if glue else [0.0, 0.0], NA_rand=ends(leak["G_g"], sh, T) if leak else [0.0, 0.0])
    # mass-enhancement log, Fermi contour e = 0
    gl, lk_loc, Ntot, _, _ = tb.a2F_dos(bath, band, g2, g2p, ws, nfs=NFS, e0=0.0)
    if g2p > 0:
        Bf = np.array([bath.B(bath.Mf, bath.gamf, bath.iGamf, w) for w in ws]); Blf = smear(Bf, f)
        okx, oky, W, hole = band.octant(0.0, NFS)
        ops = [(1, 1, 0), (-1, 1, 0), (1, -1, 0), (-1, -1, 0), (1, 1, 1), (-1, 1, 1), (1, -1, 1), (-1, -1, 1)]
        KX = np.concatenate([sx*(oky if sw else okx) for sx, sy, sw in ops]); KY = np.concatenate([sy*(okx if sw else oky) for sx, sy, sw in ops])
        WW = np.concatenate([W]*8); nk = WW/WW.sum(); wo = W/W.sum()
        Bq = interp(Blf, bath.nf, okx[:, None]-KX[None, :], oky[:, None]-KY[None, :])
        lk = g2p*Ntot*np.einsum("wij,j,i->w", Bq, nk, wo)
        rec["lk_vs_loc_xi0check"] = float(np.trapezoid(lk, np.log(ws))/np.trapezoid(lk_loc, np.log(ws))) if xi == 0 else None
    else:
        lk = np.zeros_like(ws)
    lg0, Bg, rg = Bfit(gl, T) if g2 > 0 else (0.0, 0.0, 0.0)
    ll0, Bl, rl = Bfit(lk, T) if g2p > 0 else (0.0, 0.0, 0.0)
    rec.update(lam_glue=lg0, lam_leak=ll0, B_glue=Bg, B_leak=Bl, B_PK=Bg+Bl, fitres=max(rg, rl), N0=Ntot,
               Q_once=rec["a"]/(Bg+Bl), Q_glue=(rec["ag"]/Bg if Bg > 0 else None), Q_leak=(rec["al"]/Bl if Bl > 0 else None),
               s_log=Bl/(Bg+Bl), lam_d=float(d["lam_d"]), Z=float(d["Z"]), sec=round(time.time()-t0, 1))
    print(json.dumps(rec), flush=True)
