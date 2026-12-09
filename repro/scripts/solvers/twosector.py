"""Two-sector model: the saddle (transport bath, unchanged normal state) + a static large-N d-wave attraction
-V f_k f_k' (f = cos kx - cos ky), i.e. superexchange J = 8V/3 in the bond-singlet channel. Adds no scattering and no C/T log.
usage: python3 -I twosector.py "GLOB_OF_ONE_LADDER" V1,V2,...  (glob relative to ~/Documents/phd)
Based on: d-wave Tc of the correlated Yukawa-SYK saddles when the random coupling is resolved on the two planar oxygens.
Model: random Yukawa coupling between O_x and O_y orbitals (inter-orbital, spin-like vertex as in the PRB code), uncorrelated
between bonds. Projected on the band with O weights w_x^2 = (1-u)/2, w_y^2 = (1+u)/2, u_k = (cos ky - cos kx)/(2 - cos kx - cos ky):
   |g(k,k')|^2 = g'^2 [1 - c u_k u_k']        (c = 1: fully orbital-resolved; c = 0: the PRB's on-site random coupling)
Row sums are g'^2 for every k (u averages to 0), so Sigma, Pi, transport, the C/T log and Q are those of the saddle; only
the d-wave gap kernel changes:   A_sep(Phi)(k,n) = + c T g'^2 u_k sum_m D_loc(n-m) < u_k' |G(k',m)|^2 Phi(k',m) >_k'.
Saddles store Sigma at 4 Matsubara points only, so each normal state is re-solved at its saved boson mass M2 (warm-started
down the temperature ladder); the reproduction is checked against the saved Sigma and lam_d.
usage: python3 -I oxoy_gap.py FAMILY_DIR d0[,d0...] c[,c...]  -> json lines"""
import sys, os, json, time, glob, numpy as np
R = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, R)  # lattice_ysyk.py sits next to this file
import lattice_ysyk as L
from scipy.signal import fftconvolve
from scipy.sparse.linalg import LinearOperator, eigs
PAT, VS = sys.argv[1], [float(x) for x in sys.argv[2].split(",")]
m = L.Model(Nk=64, J=1.0, M2=0.03, dens=0.80, wmax=12.0); Nk = m.Nk
cx, cy = np.cos(m.kx), np.cos(m.ky)
den = 2 - cx - cy; u = np.where(den > 1e-12, (cy - cx)/np.where(den > 1e-12, den, 1), 0.0)
ix = np.minimum(np.arange(Nk), Nk-np.arange(Nk)); R2 = ix[:, None]**2 + ix[None, :]**2
def setM(M2): m.M2 = M2; m.D0inv = M2 + m.J*(2 + cx + cy)
def fr(xi):
    if xi <= 0: f = np.zeros((Nk, Nk)); f[0, 0] = 1.0; return f
    return np.exp(-R2/(2*xi**2))
def normal(T, cr, Sig0, mu0, mix=0.6, tol=2e-5, itmax=600):
    N, w, Om = m.freqs(T)
    Sig = np.zeros((Nk, Nk, 2*N), complex) if Sig0 is None else Sig0; mu = mu0
    for it in range(itmax):
        mu = m.fix_mu(T, w, Sig, mu); G = m.green(w, mu, Sig); Gr = np.fft.ifft2(G, axes=(0, 1))
        D = m.boson(T, Om, Gr, cr, N); Dr = np.fft.ifft2(D, axes=(0, 1)).real
        Snew = np.fft.fft2(m.sigma_from(T, Dr, Gr, cr, N), axes=(0, 1))
        err = np.abs(Snew-Sig).max(); Sig = mix*Snew + (1-mix)*Sig
        if err < tol: break
    mu = m.fix_mu(T, w, Sig, mu); G = m.green(w, mu, Sig); Gr = np.fft.ifft2(G, axes=(0, 1))
    D = m.boson(T, Om, Gr, cr, N); Dr = np.fft.ifft2(D, axes=(0, 1)).real
    return dict(T=T, N=N, w=w, mu=mu, Sig=Sig, G=G, Dr=Dr, it=it, err=err)
def gap_d(st, cr, g2, xi, V):
    N, T = st["N"], st["T"]; G2 = np.abs(st["G"])**2; Dr = st["Dr"]; f = m.dform
    if V == 0 and g2 == 0 and xi == 0: return 0.0
    def proj(P): P = 0.5*(P + P[:, :, ::-1]); return 0.5*(P - P.transpose(1, 0, 2))
    def A(v):
        P = proj(v.reshape(Nk, Nk, 2*N)); GP = G2*P; Fr = np.fft.ifft2(GP, axes=(0, 1))
        c = fftconvolve(Dr, Fr, mode="full", axes=2)[:, :, 2*N-1:4*N-1]
        out = -T*np.fft.fft2(cr[:, :, None]*c, axes=(0, 1))
        if V: out = out + V*T*f[:, :, None]*(f[:, :, None]*GP).mean(axis=(0, 1)).sum()                     # static: same for every n
        return proj(out).ravel()
    n = Nk*Nk*2*N; v0 = (m.dform[:, :, None]/(1+st["w"][None, None, :]**2)).ravel().astype(complex)
    vals = eigs(LinearOperator((n, n), matvec=A, dtype=complex), k=1, which="LR", v0=v0, tol=1e-5, maxiter=400, ncv=8, return_eigenvectors=False)
    return float(np.max(vals.real))
files = {float(os.path.basename(f).split('_T')[1].split('_')[0]): f for f in glob.glob(os.path.expanduser("~/Documents/phd/") + PAT)}
Sig, wold, mu = None, None, -1.0
for T in sorted(files, reverse=True):
        t0 = time.time(); d = np.load(files[T]); setM(float(d["M2"])); N, w, Om = m.freqs(T)
        G2c, ell, xi = float(d["G2"]), float(d["ell"]), float(d["xi"]); g2, g2p = (1-ell)*G2c, ell*G2c; cr = g2 + g2p*fr(xi)
        S0 = None if Sig is None else (Sig if len(wold) == len(w) and np.allclose(wold, w) else L.interp_sigma(Sig, wold, w))
        st = normal(T, cr, S0, float(d["mu"])); Sig, wold, mu = st["Sig"], st["w"], st["mu"]
        chk = float(np.abs(st["Sig"][:, :, N:N+4] - d["Sig"]).max() / np.abs(d["Sig"]).max())
        rec = dict(pat=PAT, G2=G2c, ell=ell, xi=xi, d0=float(d["d0"]) if "d0" in d else 0.0, T=T, sig_check=chk, lam_d_saved=float(d["lam_d"]))
        for V in VS: rec[f"lam_V{V:g}"] = gap_d(st, cr, g2, xi, V)
        rec["sec"] = round(time.time()-t0, 1); print(json.dumps(rec), flush=True); del st
