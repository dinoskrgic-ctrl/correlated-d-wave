"""K4: random Yukawa coupling with a correlation length.   <g'_r g'_r'> = g'^2 f(r-r'),  f(r) = exp(-|r|^2 / 2 xi_L^2)  (f = delta for xi_L = 0)
so the vertex in Sigma, Pi and the gap equation is  c(r) = g^2 + g'^2 f(r)   (spin-like vertex: same sign in the gap as the uniform part).
Solver equations and numerics are those of lattice_ysyk.py (functions copied with c(r) as an argument).  Boson mass: exact lock
M2 = d0 + r0 gamma_Q T: the K4 lock (r0 = 0.45) plus a T-independent detuning d0 (d0 > 0: disordered side, Fermi liquid below
the crossover where r0 gamma_Q T ~ d0; d0 < 0: ordered side, mean-field ordering where M2(T) reaches 0; the ladder stops once M2 < Mmin).
QCP phase-diagram driver (copy of k4_driver.py with the detuning; one ladder per d0 at fixed ell, xi).
usage: python3 -I qcp_driver.py --ell 1 --xi 0.7 --d0s -0.03,-0.02,0,0.02 --Tmin 0.005 --out qcp/l1x0.7 --save 1"""
import sys, json, time, argparse, numpy as np
sys.path.insert(0, __import__("os").path.dirname(__import__("os").path.abspath(__file__)))
import lattice_ysyk as L
from scipy.signal import fftconvolve
from scipy.sparse.linalg import LinearOperator, eigs
ap = argparse.ArgumentParser()
ap.add_argument("--ell", type=float); ap.add_argument("--xi", type=float, default=0.0); ap.add_argument("--d0s", type=str, default="0"); ap.add_argument("--Mmin", type=float, default=0.003); ap.add_argument("--G2", type=float, default=12.0)
ap.add_argument("--r0", type=float, default=0.45); ap.add_argument("--Tmin", type=float, default=0.007); ap.add_argument("--out", type=str, default="k4"); ap.add_argument("--save", type=int, default=0); ap.add_argument("--dens", type=float, default=0.80)
a = ap.parse_args()
m = L.Model(Nk=64, J=1.0, M2=0.03, dens=a.dens, wmax=12.0); Nk = m.Nk
cx, cy = np.cos(m.kx), np.cos(m.ky)
ix = np.minimum(np.arange(Nk), Nk-np.arange(Nk)); R2 = ix[:, None]**2 + ix[None, :]**2          # periodic |r|^2
def setM(M2): m.M2 = M2; m.D0inv = M2 + m.J*(2 + cx + cy)
def fr(xi):
    if xi <= 0: f = np.zeros((Nk, Nk)); f[0, 0] = 1.0; return f
    return np.exp(-R2/(2*xi**2))
def normal(T, cg, cl, Sig0, mu0, mix=0.6, tol=2e-5, itmax=400):
    """cg = g^2 (uniform), cl(r) = g'^2 f(r).  Returns the state plus the random part's self-energy Sl(k, n)."""
    N, w, Om = m.freqs(T); cr = cg + cl
    Sig = np.zeros((Nk, Nk, 2*N), complex) if Sig0 is None else Sig0; mu = mu0
    for it in range(itmax):
        mu = m.fix_mu(T, w, Sig, mu); G = m.green(w, mu, Sig); Gr = np.fft.ifft2(G, axes=(0, 1))
        D = m.boson(T, Om, Gr, cr, N); Dr = np.fft.ifft2(D, axes=(0, 1)).real
        Snew = np.fft.fft2(m.sigma_from(T, Dr, Gr, cr, N), axes=(0, 1))
        err = np.abs(Snew-Sig).max(); Sig = mix*Snew + (1-mix)*Sig
        if err < tol: break
    mu = m.fix_mu(T, w, Sig, mu); G = m.green(w, mu, Sig); Gr = np.fft.ifft2(G, axes=(0, 1))
    D = m.boson(T, Om, Gr, cr, N); Dr = np.fft.ifft2(D, axes=(0, 1)).real
    # Sigma_random(r, n = 0): index of w_0 (position N) in the full convolution with the slice [N-2, N+2): n = N -> full index (2N-1)+N
    Sl_r = T*cl*fftconvolve(Dr, Gr, mode="full", axes=2)[:, :, 2*N-1+N]
    Sl0 = np.fft.fft2(Sl_r)                                                            # Sigma_random(k, i pi T)
    return dict(T=T, N=N, w=w, Om=Om, mu=mu, Sig=Sig, G=G, D=D, Dr=Dr, it=it, err=err, Sl0=Sl0)
def gamQ(st):
    N = st["N"]; j0 = 2*N-1; Om = st["Om"]
    P = [1.0/st["D"][32, 32, j0+j] - m.D0inv[32, 32] - Om[j0+j]**2 for j in (1, 2)]
    return float(1.0/((1/P[0] - 1/P[1])/(1/Om[j0+1] - 1/Om[j0+2])))
def gap_d(st, cr):
    N, T = st["N"], st["T"]; G2 = np.abs(st["G"])**2; Dr = st["Dr"]
    def proj(P):
        P = 0.5*(P + P[:, :, ::-1]); return 0.5*(P - P.transpose(1, 0, 2))
    def A(v):
        P = proj(v.reshape(Nk, Nk, 2*N)); Fr = np.fft.ifft2(G2*P, axes=(0, 1))
        c = fftconvolve(Dr, Fr, mode="full", axes=2)[:, :, 2*N-1:4*N-1]
        return proj(-T*np.fft.fft2(cr[:, :, None]*c, axes=(0, 1))).ravel()
    n = Nk*Nk*2*N; v0 = (m.dform[:, :, None]/(1+st["w"][None, None, :]**2)).ravel().astype(complex)
    vals = eigs(LinearOperator((n, n), matvec=A, dtype=complex), k=1, which="LR", v0=v0, tol=1e-5, maxiter=300, ncv=8, return_eigenvectors=False)
    return float(np.max(vals.real))
def obs(st):
    N, T = st["N"], st["T"]; G0 = st["G"][:, :, N]; S0 = st["Sig"][:, :, N]
    wk = -G0.imag; wk = wk/wk.sum(); Zk = 1 - S0.imag/(np.pi*T); Zl = -st["Sl0"].imag/(np.pi*T)
    d2 = m.dform**2; an = d2 > 0.75*d2.max(); nd = d2 < 0.02*d2.max()
    av = lambda F, msk: float((wk*F)[msk].sum()/wk[msk].sum())
    Z = float((wk*Zk).sum()); zl = float((wk*Zl).sum())
    return dict(Z=Z, s_rand=zl/(Z-1), Zan=av(Zk, an), Znd=av(Zk, nd), Zl_an=av(Zl, an), Zl_nd=av(Zl, nd))
LAD = [0.16, 0.08, 0.04, 0.028, 0.02, 0.014, 0.01, 0.007, 0.005, 0.0035]; LAD = [T for T in LAD if T >= a.Tmin*0.999]
import os; os.makedirs(a.out, exist_ok=True)
log = open(f"{a.out}/qcp.jsonl", "a")
g2, g2p = (1-a.ell)*a.G2, a.ell*a.G2; xi = a.xi; cl = g2p*fr(xi)
for d0 in [float(x) for x in a.d0s.split(",")]:
    Sig, wold, mu, gam = None, None, -1.0, 8.0
    for T in LAD:
        t0 = time.time(); M2 = max(d0 + a.r0*gam*T, a.Mmin); ordered = False
        for it in range(8):
            setM(M2); N, w, Om = m.freqs(T)
            S0 = None if Sig is None else (Sig if len(wold) == len(w) and np.allclose(wold, w) else L.interp_sigma(Sig, wold, w))
            st = normal(T, g2, cl, S0, mu); Sig, wold, mu = st["Sig"], st["w"], st["mu"]
            gam = gamQ(st); Mnew = d0 + a.r0*gam*T
            if Mnew < a.Mmin: ordered = True; break
            if abs(Mnew-M2) < 0.005*M2: break
            M2 = 0.5*(M2 + Mnew) if d0 < 0 else Mnew
        if ordered:
            rec = dict(ell=a.ell, xi=xi, d0=d0, T=T, ordered=True, M2_thermal=float(a.r0*gam*T)); log.write(json.dumps(rec)+"\n"); log.flush(); print(json.dumps(rec), flush=True); del st; break
        if T > 0.0401: del st; continue
        o = obs(st); ld = gap_d(st, g2 + cl) if (g2 > 0 or xi > 0) else 0.0
        rec = dict(ell=a.ell, xi=xi, d0=d0, T=T, ordered=False, M2=float(m.M2), M2_thermal=float(a.r0*gam*T), gamQ=gam, lam_d=ld, sec=round(time.time()-t0, 1), **o)
        if a.save:
            N = st["N"]; j0 = 2*N-1; Om = st["Om"]
            P = 1.0/st["D"][:, :, j0:j0+6] - m.D0inv[:, :, None] - Om[None, None, j0:j0+6]**2
            np.savez_compressed(f"{a.out}/d{d0:g}_T{T:g}_R.npz", T=T, N=N, mu=st["mu"], G2=a.G2, ell=a.ell, xi=xi, M2=m.M2, dens=a.dens, d0=d0,
                                P=P, Om=Om[j0:j0+6], Sig=st["Sig"][:, :, N:N+4], w=st["w"][N:N+4], Z=o["Z"], leak_share=o["s_rand"], lam_d=ld, lam_d_glue_only=float("nan"))
        log.write(json.dumps(rec)+"\n"); log.flush(); print(json.dumps(rec), flush=True); del st
