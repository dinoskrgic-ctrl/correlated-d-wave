"""Frequency-split coupling: dynamic channel local random (as YSYK), static (Omega = 0) channel correlated over xi_s, in Sigma and gap;
boson damping unchanged. O_x/O_y separable term with share CSEP. usage: python3 -I split.py G2[,..] xi_s CSEP
Shape study: narrow boson (J), critical-spectrum weighting, and a static-pair-breaking diagnostic, on new ladders.
usage: python3 -I shape.py G2[,..] d0[,..] J [DREF]
Based on the coupling-strength scan (option 1). New critical-point saddles, ell = 1, xi = 0, r0 = 0.45, J = t, n = 0.80 (PRB constants), d0 fixed,
for several G^2; mass lock and ladder exactly as qcp_driver.py. Per saddle: O_x/O_y d-wave eigenvalue at c = 1 (lam_d(c) = c lam_d(1)
exactly here), saved npz in the qcp format so q_xi.py gives Q and the transport rate.
usage: python3 -I gscan.py G2[,G2...] [d0]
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
G2s = [float(x) for x in sys.argv[1].split(",")]; d0s = [0.0]; Jb = 1.0; DREF = 1.0; XIS = float(sys.argv[2]); CSEP = float(sys.argv[3]); OUT = os.path.dirname(os.path.abspath(__file__))
m = L.Model(Nk=64, J=Jb, M2=0.03, dens=0.80, wmax=12.0); Nk = m.Nk
cx, cy = np.cos(m.kx), np.cos(m.ky)
den = 2 - cx - cy; u = np.where(den > 1e-12, (cy - cx)/np.where(den > 1e-12, den, 1), 0.0)
ix = np.minimum(np.arange(Nk), Nk-np.arange(Nk)); R2 = ix[:, None]**2 + ix[None, :]**2
def setM(M2): m.M2 = M2; m.D0inv = M2 + m.J*(2 + cx + cy)
def fr(xi):
    if xi <= 0: f = np.zeros((Nk, Nk)); f[0, 0] = 1.0; return f
    return np.exp(-R2/(2*xi**2))
def normal(T, cr, Sig0, mu0, cstat=None, mix=0.6, tol=2e-5, itmax=600):
    N, w, Om = m.freqs(T)
    cstat = cr if cstat is None else cstat
    Sig = np.zeros((Nk, Nk, 2*N), complex) if Sig0 is None else Sig0; mu = mu0
    for it in range(itmax):
        mu = m.fix_mu(T, w, Sig, mu); G = m.green(w, mu, Sig); Gr = np.fft.ifft2(G, axes=(0, 1))
        D = m.boson(T, Om, Gr, cr, N); Dr = np.fft.ifft2(D, axes=(0, 1)).real
        Snew = np.fft.fft2(m.sigma_from(T, Dr, Gr, cr, N) + T*(cstat - cr)[:, :, None]*Dr[:, :, 2*N-1][:, :, None]*Gr, axes=(0, 1))
        err = np.abs(Snew-Sig).max(); Sig = mix*Snew + (1-mix)*Sig
        if err < tol: break
    mu = m.fix_mu(T, w, Sig, mu); G = m.green(w, mu, Sig); Gr = np.fft.ifft2(G, axes=(0, 1))
    D = m.boson(T, Om, Gr, cr, N); Dr = np.fft.ifft2(D, axes=(0, 1)).real
    return dict(T=T, N=N, w=w, mu=mu, Sig=Sig, G=G, D=D, Dr=Dr, it=it, err=err)
def gap_d(st, cr, csep, g2p, g2=0.0, xi_cur=0.0, mode="plain", CST=None):
    """mode: plain = O_x/O_y kernel with D_loc; crit = only the critical part D_loc(M) - D_loc(M + DREF*J) pairs;
    nostatic = diagnostic, the static (Omega = 0) part pairs with c_s(n) = <G2>/<u^2 G2> so it no longer breaks d-wave pairs."""
    N, T = st["N"], st["T"]; G2 = np.abs(st["G"])**2; Dr = st["Dr"]; Dloc = Dr[0, 0].copy(); j0 = 2*N-1
    if mode == "crit":
        Dref = 1.0/(1.0/st["D"] + DREF*m.J); Dloc = Dloc - np.fft.ifft2(Dref, axes=(0, 1)).real[0, 0]
    CST = cr if CST is None else CST
    cs_n = (G2.mean(axis=(0, 1))/(u[:, :, None]**2*G2).mean(axis=(0, 1))) if mode == "nostatic" else None
    def proj(P): P = 0.5*(P + P[:, :, ::-1]); return 0.5*(P - P.transpose(1, 0, 2))
    def A(v):
        P = proj(v.reshape(Nk, Nk, 2*N)); GP = G2*P; Fr = np.fft.ifft2(GP, axes=(0, 1))
        c = fftconvolve(Dr, Fr, mode="full", axes=2)[:, :, 2*N-1:4*N-1]
        out = -T*np.fft.fft2(cr[:, :, None]*c + (CST - cr)[:, :, None]*Dr[:, :, 2*N-1][:, :, None]*Fr, axes=(0, 1))
        S = (u[:, :, None]*GP).mean(axis=(0, 1))
        out = out + csep*T*g2p*u[:, :, None]*fftconvolve(Dloc, S, mode="full")[None, None, 2*N-1:4*N-1]
        if mode == "nostatic": out = out + T*g2p*u[:, :, None]*((cs_n - csep)*Dloc[j0]*S)[None, None, :]
        return proj(out).ravel()
    n = Nk*Nk*2*N; v0 = (m.dform[:, :, None]/(1+st["w"][None, None, :]**2)).ravel().astype(complex)
    vals = eigs(LinearOperator((n, n), matvec=A, dtype=complex), k=1, which="LR", v0=v0, tol=1e-5, maxiter=400, ncv=8, return_eigenvectors=False)
    return float(np.max(vals.real))

def gamQ(st):
    N = st["N"]; j0 = 2*N-1; Om = m.freqs(st["T"])[2]; D = st["D"]
    P = [1.0/D[32, 32, j0+j] - m.D0inv[32, 32] - Om[j0+j]**2 for j in (1, 2)]
    return float(1.0/((1/P[0] - 1/P[1])/(1/Om[j0+1] - 1/Om[j0+2])))
LAD = [0.16, 0.08, 0.04, 0.028, 0.02, 0.014, 0.01, 0.007, 0.005]; r0 = 0.45
for G2c in G2s:
  for d0 in d0s:
      g2, g2p = 0.0, G2c; cr = g2p*fr(0.0); cst = g2p*fr(XIS); Sig, wold, mu, gam = None, None, -1.0, 8.0*G2c/12
      for T in LAD:
          t0 = time.time(); M2 = max(d0 + r0*gam*T, 0.003)
          for it in range(8):
              setM(M2); N, w, Om = m.freqs(T)
              S0 = None if Sig is None else (Sig if len(wold) == len(w) and np.allclose(wold, w) else L.interp_sigma(Sig, wold, w))
              st = normal(T, cr, S0, mu, cst); Sig, wold, mu = st["Sig"], st["w"], st["mu"]
              gam = gamQ(st); Mnew = d0 + r0*gam*T
              if abs(Mnew-M2) < 0.005*M2: break
              M2 = Mnew
          if T > 0.0401: del st; continue
          G0 = st["G"][:, :, N]; wk = -G0.imag; wk = wk/wk.sum(); Z = float((wk*(1 - st["Sig"][:, :, N].imag/(np.pi*T))).sum())
          ld = gap_d(st, cr, CSEP, g2p, 0.0, 0.0, "plain", cst); ld0 = gap_d(st, cr, 0.0, g2p, 0.0, 0.0, "plain", cst) if XIS > 0 else 0.0
          ImS = -st["Sig"][:, :, N].imag; c2 = m.dform**2; an = c2 > 0.75*c2.max(); nd = c2 < 0.02*c2.max()
          av = lambda F, msk: float((wk*F)[msk].sum()/wk[msk].sum()); Gav = float((wk*ImS).sum())/T; anis = av(ImS, an)/av(ImS, nd)
          j0 = 2*N-1; P = 1.0/st["D"][:, :, j0:j0+6] - m.D0inv[:, :, None] - Om[None, None, j0:j0+6]**2
          fn = f"{OUT}/xs{XIS:g}_G{G2c:g}_T{T:g}_R.npz"
          np.savez_compressed(fn, T=T, N=N, mu=st["mu"], G2=G2c, ell=1.0, xi=0.0, M2=m.M2, dens=0.80, d0=d0, J=Jb, P=P, Om=Om[j0:j0+6],
                              Sig=st["Sig"][:, :, N:N+4], w=st["w"][N:N+4], Z=Z, leak_share=1.0, lam_d=ld, lam_d_glue_only=float("nan"))
          print(json.dumps(dict(xis=XIS, csep=CSEP, G2=G2c, T=T, lam_d=ld, lam_d_c0=ld0, Gsp_over_T=Gav, anis=anis, M2=float(m.M2), gamQ=gam, Z=Z, lam_d_c1=ld, it=st["it"], sec=round(time.time()-t0, 1), file=fn)), flush=True); del st
