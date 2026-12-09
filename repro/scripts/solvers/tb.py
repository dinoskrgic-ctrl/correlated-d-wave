"""Transport and thermodynamics on the self-consistent lattice bath of lattice_ysyk.py.

Input: one normal-state file written by run_normal.py (Matsubara data at one T, G2, ell).
Steps (all explicit, units t = 1, lattice constant 1, hbar = k_B = 1):
 1. Boson continuation. On Matsubara, D^-1(q,iO) = D0^-1(q) + O^2 + P(q,iO), P = Pi(q,0) - Pi(q,iO) >= 0 (static part fixed
    by hand in the model). Fit P(q,iO) = gam_q O / (1 + O/Gam_q) to the first two bosonic frequencies, continue
    iO -> w + i0:  P(w) = -i gam_q w / (1 - i w/Gam_q).  Spectral weight  B(q,w) = Im[1/(D0^-1(q) - w^2 + P(w))]/pi  (odd in w),
    normalised so that D(q,iO) = int_0^inf dw B(q,w) 2w/(w^2+O^2).
 2. Electrons. Dispersion xi_k = eps_k - mu + R(k), R = static part of Re Sigma(k, i w) (Matsubara n = 0,1 extrapolated to w = 0,
    smoothed by a short cosine series). mode="bare" uses eps_k - mu0 with the bare band at the same density instead.
 3. Kernel (golden rule, boson in equilibrium):
      P(k e; k' e') = 2 pi c(k,k') B(k-k', e-e') / [8 cosh(e/2T) cosh(e'/2T) sinh((e-e')/2T)]       (symmetric)
    with c = g^2 for the uniform coupling (glue, momentum-resolved) and c = g'^2 with the local spectrum
    B_loc(w) = <B(q,w)>_q for the random coupling (leak). The leak has no in-scattering term for an odd distribution.
 4. Energy-resolved linearised Boltzmann on constant-energy shells e_i (|e| <= EMAX*T): unknowns Phi(k, e_i) on the first
    quadrant (Phi odd in kx, even in ky for E || x), dense solve. Drude-equivalent transport rate
      Gamma_tr = sum mu v_x^2 F / sum mu v_x F Phi,     F = f(1-f),  mu = (dl/|v|) de / 4 pi^2.
 5. Thermodynamics (fixed bath, Prange-Kadanoff entropy): S/T = gamma_b [1 + lam_S(T)],
      lam_S(T) = (3/pi^2 T^2) int dE E (df/dE) Re Sigma(E),  Re Sigma(E) = int_0^inf dW a2F(W) Re[psi(1/2 + i(W-E)/2piT) - psi(1/2 - i(W+E)/2piT)]
    with a2F the density-of-states-weighted Fermi-surface average.  C/T = gamma_b[1 + lam_S + dlam_S/dlnT],
    B = -d(C/T)/dlnT at fixed spectrum.  For a flat a2F = lam/2 this gives B = gamma_b lam exactly.
"""
import numpy as np
from scipy.special import psi as digamma
from scipy.optimize import brentq

TP, TPP, J, M2 = -0.1364, 0.0682, 1.0, 0.03
CB_CANON = 2*np.pi**3/(7*1.2020569031595942)          # 7.37, Kubo/Fermi-window constant of the marginal tanh bath

def eps(kx, ky):
    return -2*(np.cos(kx)+np.cos(ky)) - 4*TP*np.cos(kx)*np.cos(ky) - 2*TPP*(np.cos(2*kx)+np.cos(2*ky))
def deps(kx, ky):
    vx = 2*np.sin(kx) + 4*TP*np.sin(kx)*np.cos(ky) + 4*TPP*np.sin(2*kx)
    vy = 2*np.sin(ky) + 4*TP*np.cos(kx)*np.sin(ky) + 4*TPP*np.sin(2*ky)
    return vx, vy
def D0inv(qx, qy):
    return M2 + J*(2 + np.cos(qx) + np.cos(qy))

def bare_mu(dens=0.80, n=1200):
    g = (np.arange(n)+0.5)*np.pi/n
    E = eps(g[:, None], g[None, :])
    return brentq(lambda mu: 2*np.mean(E < mu) - dens, -3, 1, xtol=1e-9)

# ------------------------------------------------------------------------------------------------ 1. boson
class Bath:
    def __init__(self, d, nfine=256):
        P, Om = d["P"], d["Om"]; self.T = float(d["T"])
        P1, P2 = P[:, :, 1], P[:, :, 2]; O1, O2 = Om[1], Om[2]
        a = (1/P1 - 1/P2)/(1/O1 - 1/O2); b = 1/P1 - a/O1
        self.frac_neg_b = float(np.mean(b < 0)); b = np.maximum(b, 0.0)
        self.gam64 = 1/a; self.iGam64 = b/a                                    # gamma_q and 1/Gamma_q on the 64 grid
        # fit check at the third and fourth frequencies
        self.fitres = [float(np.median(np.abs(self.gam64*Om[j]/(1+Om[j]*self.iGam64)/P[:, :, j] - 1))) for j in (3, 4)]
        self.fitres_Q = [float(self.gam64[32, 32]*Om[j]/(1+Om[j]*self.iGam64[32, 32])/P[32, 32, j] - 1) for j in (3, 4)]
        self.nk = P.shape[0]
        # fine q grid for tables
        q = 2*np.pi*np.arange(nfine)/nfine
        self.qf = q; self.nf = nfine
        QX, QY = np.meshgrid(q, q, indexing="ij")
        self.gamf = self.interp64(self.gam64, QX, QY); self.iGamf = self.interp64(self.iGam64, QX, QY)
        self.Mf = D0inv(QX, QY)
    def interp64(self, F, qx, qy):
        """bilinear periodic interpolation of a field on the 64 x 64 grid"""
        n = self.nk; x = (np.mod(qx, 2*np.pi))*n/(2*np.pi); y = (np.mod(qy, 2*np.pi))*n/(2*np.pi)
        i0 = np.floor(x).astype(int) % n; j0 = np.floor(y).astype(int) % n
        fx = x - np.floor(x); fy = y - np.floor(y); i1 = (i0+1) % n; j1 = (j0+1) % n
        return (F[i0, j0]*(1-fx)*(1-fy) + F[i1, j0]*fx*(1-fy) + F[i0, j1]*(1-fx)*fy + F[i1, j1]*fx*fy)
    @staticmethod
    def B(M, gam, iGam, w):
        Pw = -1j*gam*w/(1 - 1j*w*iGam)
        return np.imag(1.0/(M - w**2 + Pw))/np.pi
    def table(self, de, nbin, nodes=16):
        """bin-averaged K_m(q) = (1/de) int_{(m-1/2)de}^{(m+1/2)de} dw B(q,w)/sinh(w/2T), m = 0..nbin-1, on the fine grid.
        Also the local average (the leak's kernel)."""
        T = self.T; x, wg = np.polynomial.legendre.leggauss(nodes)
        K = np.empty((nbin,)+self.Mf.shape)
        for m in range(nbin):
            if m == 0:
                w = 0.25*de*(x+1); ww = 0.25*de*wg; fac = 2.0               # even integrand: twice [0, de/2]
            else:
                w = (m + 0.5*x)*de; ww = 0.5*de*wg; fac = 1.0
            acc = np.zeros_like(self.Mf)
            for wi, wwi in zip(w, ww):
                acc += wwi*self.B(self.Mf, self.gamf, self.iGamf, wi)/np.sinh(wi/(2*T))
            K[m] = fac*acc/de
        self.K = K; self.Kloc = K.reshape(nbin, -1).mean(axis=1); self.de = de
        return K
    def Kpair(self, m, qx, qy):
        """bilinear periodic interpolation of the table K_m at arbitrary q"""
        n = self.nf; x = np.mod(qx, 2*np.pi)*n/(2*np.pi); y = np.mod(qy, 2*np.pi)*n/(2*np.pi)
        i0 = np.floor(x).astype(int) % n; j0 = np.floor(y).astype(int) % n
        fx = x - np.floor(x); fy = y - np.floor(y); i1 = (i0+1) % n; j1 = (j0+1) % n
        F = self.K[m]
        return (F[i0, j0]*(1-fx)*(1-fy) + F[i1, j0]*fx*(1-fy) + F[i0, j1]*(1-fx)*fy + F[i1, j1]*fx*fy)
    def Bq(self, qx, qy, w):
        return self.B(D0inv(qx, qy), self.interp64(self.gam64, qx, qy), self.interp64(self.iGam64, qx, qy), w)
    def Bloc(self, w):
        return np.array([self.B(self.Mf, self.gamf, self.iGamf, wi).mean() for wi in np.atleast_1d(w)])

# ------------------------------------------------------------------------------------------------ 2. electrons
class Band:
    def __init__(self, d=None, mode="shifted", rmax=10, dens=0.80):
        self.mode = mode
        if mode == "bare" or d is None:
            self.mu = bare_mu(dens); self.c = None
        else:
            S = d["Sig"]; w = d["w"]                                          # Sigma(k, i w_n), n = 0..3 (positive w)
            R0, R1 = S[:, :, 0].real, S[:, :, 1].real
            R = (w[1]**2*R0 - w[0]**2*R1)/(w[1]**2 - w[0]**2)                    # Re Sigma = a + b w^2 -> a
            Rr = np.fft.ifft2(R).real; n = R.shape[0]
            r = np.arange(-rmax, rmax+1)
            C = Rr[np.ix_(r % n, r % n)]
            C = 0.25*(C + C[::-1, :] + C[:, ::-1] + C[::-1, ::-1])              # exact square symmetry of the coefficients
            self.r, self.C = r.astype(float), C; self.c = C
            k = 2*np.pi*np.arange(n)/n; KX, KY = np.meshgrid(k, k, indexing="ij")
            self.R_trunc_err = float(np.abs(self.Rk(KX, KY) - R).max()); self.R_std = float(R.std())
            self.mu = float(d["mu"])
    def Rk(self, kx, ky):
        if self.c is None: return 0.0*np.asarray(kx, float)
        kx, ky = np.broadcast_arrays(np.asarray(kx, float), np.asarray(ky, float)); sh = kx.shape
        cx = np.cos(np.outer(kx.ravel(), self.r)); cy = np.cos(np.outer(ky.ravel(), self.r))
        return np.einsum("ia,ab,ib->i", cx, self.C, cy).reshape(sh)
    def dRk(self, kx, ky):
        if self.c is None: return 0.0*np.asarray(kx, float), 0.0*np.asarray(ky, float)
        kx, ky = np.broadcast_arrays(np.asarray(kx, float), np.asarray(ky, float)); sh = kx.shape
        cx = np.cos(np.outer(kx.ravel(), self.r)); cy = np.cos(np.outer(ky.ravel(), self.r))
        sx = -np.sin(np.outer(kx.ravel(), self.r))*self.r[None, :]; sy = -np.sin(np.outer(ky.ravel(), self.r))*self.r[None, :]
        return (np.einsum("ia,ab,ib->i", sx, self.C, cy).reshape(sh), np.einsum("ia,ab,ib->i", cx, self.C, sy).reshape(sh))
    def xi(self, kx, ky):
        return eps(kx, ky) - self.mu + self.Rk(kx, ky)
    def v(self, kx, ky):
        vx, vy = deps(kx, ky); gx, gy = self.dRk(kx, ky)
        return vx + gx, vy + gy
    def octant(self, e, n, ndense=1500):
        """n cells on one octant (kx >= ky) of the contour xi = e, with weights dl/|v| and density-of-states centroids"""
        evh = self.xi(np.pi, 0.0)
        hole = e > evh
        th = np.linspace(0, np.pi/4, ndense+1); c, s = np.cos(th), np.sin(th)
        if hole: f = lambda r: self.xi(np.pi - r*s, np.pi - r*c) - e
        else:    f = lambda r: self.xi(r*c, r*s) - e
        lo = np.full_like(th, 1e-9); hi = np.pi/c*(1-1e-9)
        flo, fhi = f(lo), f(hi)
        if np.any(flo*fhi > 0): raise ValueError(f"contour not bracketed at e = {e}")
        for _ in range(60):
            mid = 0.5*(lo+hi); fm = f(mid)
            left = fm*flo > 0
            lo = np.where(left, mid, lo); flo = np.where(left, fm, flo); hi = np.where(left, hi, mid)
        r = 0.5*(lo+hi)
        kx, ky = (np.pi - r*s, np.pi - r*c) if hole else (r*c, r*s)
        vx, vy = self.v(kx, ky); vv = np.hypot(vx, vy)
        dl = np.hypot(np.diff(kx), np.diff(ky)); vm = 0.5*(vv[1:]+vv[:-1])
        mA = dl/dl.sum(); mN = (dl/vm)/np.sum(dl/vm)
        cum = np.concatenate([[0], np.cumsum(0.5*mA+0.5*mN)])
        edges = np.interp(np.linspace(0, 1, n+1), cum, np.arange(ndense+1))
        cumN = np.concatenate([[0], np.cumsum(dl/vm)]); fi = np.arange(ndense+1)
        cN = np.interp(edges, fi, cumN)
        W = np.diff(cN); mid = np.interp(0.5*(cN[1:]+cN[:-1]), cumN, fi)
        return np.interp(mid, fi, kx), np.interp(mid, fi, ky), W, hole

def shells(band, T, n, Ne, emax):
    """constant-energy shells on the first quadrant: two octants (kx>=ky and its mirror)"""
    es = np.linspace(-emax*T, emax*T, Ne); de = es[1]-es[0]
    KX, KY, W, E, I = [], [], [], [], []
    for i, e in enumerate(es):
        kx, ky, w, hole = band.octant(e, n)
        KX += [kx, ky]; KY += [ky, kx]; W += [w, w]; E += [np.full(2*n, e)]; I += [np.full(2*n, i)]
    KX, KY, W = map(np.concatenate, (KX, KY, W)); E = np.concatenate(E); I = np.concatenate(I)
    vx, vy = band.v(KX, KY)
    return dict(kx=KX, ky=KY, W=W, e=E, i=I, vx=vx, vy=vy, es=es, de=de, n2=2*n, Ne=Ne)

# ------------------------------------------------------------------------------------------------ 3-4. Boltzmann
def boltzmann(bath, sh, g2, g2p, which=("full", "glue", "leak")):
    T = bath.T; de = sh["de"]; Ne = sh["Ne"]; n2 = sh["n2"]
    if not hasattr(bath, "K") or bath.de != de or bath.K.shape[0] < Ne:
        bath.table(de, Ne)
    mu = sh["W"]*de/(4*np.pi**2)
    ch = 1.0/np.cosh(sh["e"]/(2*T))                                         # P = 2 pi c K ch_i ch_j / 8
    F = 1.0/(4*np.cosh(sh["e"]/(2*T))**2)
    N = len(mu)
    Rin = np.zeros((N, N)); out_g = np.zeros(N)
    signs = [(1, 1), (-1, 1), (1, -1), (-1, -1)]
    for i in range(Ne):
        a = slice(i*n2, (i+1)*n2)
        for j in range(Ne):
            b = slice(j*n2, (j+1)*n2); m = abs(i-j)
            acc_in = np.zeros((n2, n2)); acc_out = np.zeros((n2, n2))
            for sx, sy in signs:
                qx = sh["kx"][a][:, None] - sx*sh["kx"][b][None, :]
                qy = sh["ky"][a][:, None] - sy*sh["ky"][b][None, :]
                K = bath.Kpair(m, qx, qy)
                acc_in += sx*K; acc_out += K
            pref = 2*np.pi*g2*ch[a][:, None]*ch[b][None, :]/8
            Rin[a, b] = pref*acc_in
            out_g[a] += (pref*acc_out*mu[b][None, :]).sum(axis=1)
    # leak: local kernel, out-scattering only
    Nshell = np.array([mu[i*n2:(i+1)*n2].sum()*4 for i in range(Ne)])      # full-zone DOS weight of each shell (x de)
    ii = sh["i"]
    Kl = bath.Kloc[np.abs(ii[:, None] - np.arange(Ne)[None, :])]            # (N, Ne)
    chs = 1.0/np.cosh(sh["es"]/(2*T))
    out_l = 2*np.pi*g2p*ch*(Kl*chs[None, :]*Nshell[None, :]).sum(axis=1)/8
    res = {}
    def solve(out, Rmat):
        A = mu[:, None]*(np.diag(out) - Rmat*mu[None, :])
        x = np.linalg.solve(0.5*(A+A.T), mu*sh["vx"]*F)
        return (mu*sh["vx"]**2*F).sum()/(mu*sh["vx"]*F*x).sum()
    def rta(out):
        G = out/F
        return (mu*sh["vx"]**2*F).sum()/(mu*sh["vx"]**2*F/G).sum()
    if "full" in which: res["Gtr_full"] = solve(out_g+out_l, Rin); res["Grta_full"] = rta(out_g+out_l)
    if "glue" in which: res["Gtr_glue"] = solve(out_g, Rin); res["Grta_glue"] = rta(out_g)
    if "leak" in which: res["Gtr_leak"] = rta(out_l)
    # single-particle rates (Fermi-window and DOS averages) and isotropised references
    G_g, G_l = out_g/F, out_l/F
    res["Gsp_glue_arith"] = (mu*F*G_g).sum()/(mu*F).sum(); res["Gsp_leak_arith"] = (mu*F*G_l).sum()/(mu*F).sum()
    res["N_tot"] = (mu*4).sum()/(de*Ne)                                      # rough DOS per spin per site (shell average)
    res["vx2"] = (mu*sh["vx"]**2*F).sum()/(mu*F).sum()
    # isotropised kernels: replace c B(k-k') by its DOS double average -> energy-only rate, no vertex
    # DOS-average glue kernel per energy pair: <<K_m>>, from the rates themselves:
    #   iso glue rate at energy e_i = sum_j Nshell_j 2pi g2 <<K>>_{ij} ch_i ch_j' / F_i  with <<K>>_ij = sum_k sum_k' mu_k mu_k' K / (N_i N_j)
    # computed exactly from out_g averaged over each shell (the DOS average of the out-scattering rate on shell i):
    Gg_shell = np.array([(mu[i*n2:(i+1)*n2]*G_g[i*n2:(i+1)*n2]).sum()/mu[i*n2:(i+1)*n2].sum() for i in range(Ne)])
    Gl_shell = np.array([G_l[i*n2] for i in range(Ne)])
    wv = mu*sh["vx"]**2*F
    def iso(Gs): return wv.sum()/(wv/Gs[ii]).sum()
    res["Giso_glue"] = iso(Gg_shell); res["Giso_full"] = iso(Gg_shell+Gl_shell); res["Giso_leak"] = iso(Gl_shell)
    res["Gg_shell"] = Gg_shell; res["Gl_shell"] = Gl_shell; res["G_g"] = G_g; res["G_l"] = G_l
    return res

# ------------------------------------------------------------------------------------------------ 5. thermodynamics
def a2F_dos(bath, band, g2, g2p, ws, nfs=48, e0=0.0):
    """DOS-weighted Fermi-surface double average of c B(k-k', w) (glue) and the leak, on a w grid (contour xi = e0)"""
    kx, ky, W, hole = band.octant(e0, nfs)
    ops = [(1, 1, 0), (-1, 1, 0), (1, -1, 0), (-1, -1, 0), (1, 1, 1), (-1, 1, 1), (1, -1, 1), (-1, -1, 1)]
    KX = []; KY = []; WW = []
    for sx, sy, sw in ops:
        a, b = (ky, kx) if sw else (kx, ky)
        KX.append(sx*a); KY.append(sy*b); WW.append(W)
    KX, KY, WW = map(np.concatenate, (KX, KY, WW))
    Ntot = WW.sum()/(4*np.pi**2)                                              # DOS per spin per site at the FS
    nk = WW/WW.sum()
    qx = kx[:, None] - KX[None, :]; qy = ky[:, None] - KY[None, :]           # octant x full
    M = D0inv(qx, qy); gam = bath.interp64(bath.gam64, qx, qy); iG = bath.interp64(bath.iGam64, qx, qy)
    no = len(kx); wo = W/W.sum()
    glue = np.empty(len(ws)); leak = np.empty(len(ws)); per_k = np.empty((len(ws), no))
    Bl = bath.Bloc(ws)
    for i, w in enumerate(ws):
        Bk = (bath.B(M, gam, iG, w)*nk[None, :]).sum(axis=1)                 # <B(k-k')>_k'  for k on the octant
        per_k[i] = g2*Ntot*Bk
        glue[i] = (wo*per_k[i]).sum(); leak[i] = g2p*Ntot*Bl[i]
    return glue, leak, Ntot, per_k, wo

def lamS(a2f, ws, T, nu=401, umax=40.0):
    """lam_S(T) = (3/pi^2 T^2) int dE E f'(E) Re Sigma(E); a2F on a (log) grid ws, trapezoid in w"""
    u = np.linspace(-umax, umax, nu); E = u*T
    fp = -1.0/(4*T*np.cosh(u/2)**2)                                          # df/dE
    dw = np.gradient(ws)
    Wg, Eg = np.meshgrid(ws, E, indexing="ij")
    Rk = np.real(digamma(0.5 + 1j*(Wg-Eg)/(2*np.pi*T)) - digamma(0.5 - 1j*(Wg+Eg)/(2*np.pi*T)))
    ReS = (a2f*dw) @ Rk                                                        # Re Sigma(E)
    return 3/(np.pi**2*T**2)*np.trapezoid(E*fp*ReS, E)

def thermo(a2f, ws, T, h=0.05):
    """C/T/gamma_b - 1 and B/gamma_b = -d(C/T)/dlnT at fixed spectrum, by finite differences in ln T"""
    Ts = T*np.exp(h*np.arange(-2, 3))
    L = np.array([lamS(a2f, ws, t) for t in Ts])
    d1 = (L[3]-L[1])/(2*h); d2 = (L[3]-2*L[2]+L[1])/h**2
    d1b = (L[4]-L[0])/(4*h); d2b = (L[4]-2*L[2]+L[0])/(4*h**2)
    CT = L[2] + d1
    # B = -d(C/T)/dlnT = -(d1 + d2)
    return dict(lamS=L[2], CT=CT, B=-(d1+d2), B_check=-(d1b+d2b))

def band_CT(band, T, n=24, Ne=61, emax=15, h=0.05):
    """C/T of the non-interacting (shifted) band relative to (2 pi^2/3) N(0), and its log slope B_band"""
    es = np.linspace(-emax*T, emax*T, Ne); Ns = np.array([band.octant(e, n)[2].sum()*8/(4*np.pi**2) for e in es])
    N0 = np.interp(0.0, es, Ns)
    def ct(t):
        x = np.linspace(-14, 14, 281); Ne_ = np.interp(x*t, es, Ns)
        return np.trapezoid(Ne_/N0*x**2/(4*np.cosh(x/2)**2), x)/(np.pi**2/3)
    v = [ct(T*np.exp(h*k)) for k in (-1, 0, 1)]
    return dict(CT=v[1], B=-(v[2]-v[0])/(2*h))

def resigma_at(a2f, ws, E, T):
    """Re Sigma(E) for flat final-state DOS (digamma kernel), a2F on grid ws"""
    dw = np.gradient(ws)
    R = np.real(digamma(0.5 + 1j*(ws-E)/(2*np.pi*T)) - digamma(0.5 - 1j*(ws+E)/(2*np.pi*T)))
    return float((a2f*dw) @ R)

def thermo_shells(bath, band, g2, g2p, T, ws, ncont=13, emax=7.5, h=0.05, nfs=32):
    """Energy-resolved Prange-Kadanoff entropy near a van Hove point:
       dS/T = (2/T^2) int de N(e) e (df/de) Re Sigma(e),  Re Sigma(e) from the a2F built on the contour xi = e.
       Returns Lambda_S, C/T and B in units of gamma_b(0) = (2 pi^2/3) N(0), for glue and leak separately, plus the band's own C/T."""
    ec = np.linspace(-emax*T, emax*T, ncont); de = ec[1]-ec[0]
    a2g = []; a2l = []; Ns = []
    for e in ec:
        g, l, N, _, _ = a2F_dos(bath, band, g2, g2p, ws, nfs=nfs, e0=e)
        a2g.append(g); a2l.append(l); Ns.append(N)
    Ns = np.array(Ns); N0 = np.interp(0.0, ec, Ns)
    def lam(a2list, t):
        fp = -1.0/(4*t*np.cosh(ec/(2*t))**2)
        RS = np.array([resigma_at(a, ws, e, t) for a, e in zip(a2list, ec)])
        return 3/(np.pi**2*t**2*N0)*np.sum(de*Ns*ec*fp*RS)
    def band(t):
        x = ec/t
        return np.sum(de/t*Ns*x**2/(4*np.cosh(x/2)**2))/(np.pi**2/3)/N0
    out = {}
    for key, a2 in (("glue", a2g), ("leak", a2l)):
        L = np.array([lam(a2, T*np.exp(h*k)) for k in (-1, 0, 1)])
        d1 = (L[2]-L[0])/(2*h); d2 = (L[2]-2*L[1]+L[0])/h**2
        out[key] = dict(lamS=L[1], CT=L[1]+d1, B=-(d1+d2))
    Lb = np.array([band(T*np.exp(h*k)) for k in (-1, 0, 1)])
    out["band"] = dict(CT=Lb[1], B=-(Lb[2]-Lb[0])/(2*h))
    out["N0"] = float(N0); out["Ns"] = Ns.tolist(); out["ec"] = (ec/T).tolist()
    return out

def _lam_from_contours(a2c, Nc, ec, ws, t, N0, nx=241, xmax=14.0):
    """Lambda_S(t) = (3/pi^2) int dx [N(xt)/N0] x f'(x) Re Sigma(xt)/t, with a2F and N interpolated between contours ec"""
    x = np.linspace(-xmax, xmax, nx); e = x*t
    dw = np.gradient(ws)
    R = np.real(digamma(0.5 + 1j*(ws[:, None]-e[None, :])/(2*np.pi*t)) - digamma(0.5 - 1j*(ws[:, None]+e[None, :])/(2*np.pi*t)))
    RS = (np.asarray(a2c)*dw[None, :]) @ R                                   # (ncont, nx): Re Sigma(e) for each contour's a2F
    # linear interpolation in the contour energy
    idx = np.clip(np.searchsorted(ec, e) - 1, 0, len(ec)-2); f = np.clip((e - ec[idx])/(ec[idx+1]-ec[idx]), 0, 1)
    RSe = RS[idx, np.arange(nx)]*(1-f) + RS[idx+1, np.arange(nx)]*f
    Ne = np.interp(e, ec, Nc)
    fpx = -1.0/(4*np.cosh(x/2)**2)
    return 3/np.pi**2*np.trapezoid(Ne/N0*x*fpx*RSe/t, x)

def thermo_shells2(bath, band, g2, g2p, T, ws, ncont=31, emax=15.0, h=0.05, nfs=32):
    ec = np.linspace(-emax*T, emax*T, ncont)
    a2g = []; a2l = []; Ns = []
    for e in ec:
        g, l, N, _, _ = a2F_dos(bath, band, g2, g2p, ws, nfs=nfs, e0=e)
        a2g.append(g); a2l.append(l); Ns.append(N)
    Ns = np.array(Ns); N0 = float(np.interp(0.0, ec, Ns))
    out = {}
    for key, a2 in (("glue", a2g), ("leak", a2l)):
        L = np.array([_lam_from_contours(a2, Ns, ec, ws, T*np.exp(h*k), N0) for k in (-2, -1, 0, 1, 2)])
        d1 = (L[3]-L[1])/(2*h); d2 = (L[3]-2*L[2]+L[1])/h**2
        d1b = (L[4]-L[0])/(4*h); d2b = (L[4]-2*L[2]+L[0])/(4*h**2)
        out[key] = dict(lamS=float(L[2]), CT=float(L[2]+d1), B=float(-(d1+d2)), B_check=float(-(d1b+d2b)))
    def bandct(t, nx=241, xmax=14.0):
        x = np.linspace(-xmax, xmax, nx); Ne = np.interp(x*t, ec, Ns)
        return np.trapezoid(Ne/N0*x**2/(4*np.cosh(x/2)**2), x)/(np.pi**2/3)
    Lb = np.array([bandct(T*np.exp(h*k)) for k in (-1, 0, 1)])
    out["band"] = dict(CT=float(Lb[1]), B=float(-(Lb[2]-Lb[0])/(2*h)))
    out["N0"] = N0; out["Nrel"] = (Ns/N0).tolist(); out["ec_over_T"] = (ec/T).tolist()
    out["a2g"] = np.array(a2g); out["a2l"] = np.array(a2l)
    return out

_OPS8 = [(1, 1, 0), (-1, 1, 0), (1, -1, 0), (-1, -1, 0), (1, 1, 1), (-1, 1, 1), (1, -1, 1), (-1, -1, 1)]
def matsubara_shares(d, bath, band, g2, g2p, nfs=32, js=(0, 1, 2, 3)):
    """Fermi-surface-restricted couplings straight from the Matsubara boson (no continuation):
       lambda_X(nu_j) = DOS average of c N0 D(k-k', i nu_j);  d-wave share p(nu_j) = top B1g eigenvalue of the glue kernel
       divided by the k-resolved total mass coupling (as in realband/band_core.pairing), and p0 = same with the glue mass only."""
    kx, ky, W, hole = band.octant(0.0, nfs)
    KX, KY, WW, CHI = [], [], [], []
    for sx, sy, sw in _OPS8:
        a, b = (ky, kx) if sw else (kx, ky)
        KX.append(sx*a); KY.append(sy*b); WW.append(W); CHI.append(np.full(nfs, -1.0 if sw else 1.0))
    KX, KY, WW, CHI = map(np.concatenate, (KX, KY, WW, CHI))
    N0 = WW.sum()/(4*np.pi**2); n = WW/WW.sum()
    qx = kx[:, None] - KX[None, :]; qy = ky[:, None] - KY[None, :]
    P, Om = d["P"], d["Om"]
    out = []
    for j in js:
        Dq = 1.0/(D0inv(qx, qy) + Om[j]**2 + bath.interp64(P[:, :, j], qx, qy))
        Dloc = np.mean(1.0/(bath.Mf + Om[j]**2 + bath.interp64(P[:, :, j], *np.meshgrid(bath.qf, bath.qf, indexing="ij"))))
        Kg = g2*N0*Dq*n[None, :]                                           # octant x full
        lam_g_k = Kg.sum(axis=1); lam_l = g2p*N0*Dloc
        wo = W/W.sum()
        Kred = np.zeros((nfs, nfs))
        for g in range(8):
            Kred += Kg[:, g*nfs:(g+1)*nfs]*CHI[g*nfs:(g+1)*nfs][None, :]
        Kred = -Kred                                                        # repulsive spin boson: B1g eigenvalue positive
        p_full = np.max(np.linalg.eigvals(Kred/(lam_g_k + lam_l)[None, :]).real)
        p_glue = np.max(np.linalg.eigvals(Kred/lam_g_k[None, :]).real)
        out.append(dict(j=int(j), nu=float(Om[j]), lam_glue=float((wo*lam_g_k).sum()), lam_leak=float(lam_l),
                        p=float(p_full), p0=float(p_glue),
                        lam_glue_AN=float(lam_g_k[0]), lam_glue_N=float(lam_g_k[-1])))
    return out
