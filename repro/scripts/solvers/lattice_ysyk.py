"""Lattice Eliashberg solver for a metal coupled to one (pi,pi) boson by a uniform Yukawa coupling g
and a site-random Yukawa coupling g' (the two-dimensional Yukawa-SYK structure with g restored).
Needs numpy and scipy.

Equations (Matsubara, square lattice, t = 1; r is a lattice vector, n fermionic, j bosonic index):
  G(k,n)   = 1/(i w_n - eps_k + mu - Sigma(k,n))
  Sigma(r,n) = c(r) T sum_m D(r,n-m) G(r,m),              c(r) = g^2 + g'^2 delta_{r,0}
  Pi(r,j)    = -2 c(r) T sum_m G(r,m) G(r,m+j)
  D(q,j)   = 1/( M2 + J (2 + cos qx + cos qy) + Om_j^2 + Pi(q,0) - Pi(q,j) )
  gap:  Phi(k,n) = -g^2 T sum_{k',m} D(k-k',n-m) |G(k',m)|^2 Phi(k',m)        (singlet, spin-like boson)
The random coupling only adds weight at r = 0: it is local, so it enters Sigma and Pi and drops out of
any gap that averages to zero over the Brillouin zone (d-wave).
The static boson propagator is held fixed (correlation length xi = sqrt(J/(2 M2))); its dynamics
(Landau damping from both couplings) is self-consistent. Density is held fixed by adjusting mu.
"""
import numpy as np
from scipy.signal import fftconvolve
from scipy.optimize import brentq
from scipy.sparse.linalg import LinearOperator, eigs

TP, TPP = -0.1364, 0.0682          # Nd-LSCO band

class Model:
    def __init__(self, Nk=64, J=1.0, M2=0.125, dens=0.80, wmax=30.0, tp=TP, tpp=TPP):
        self.Nk, self.J, self.M2, self.dens, self.wmax = Nk, J, M2, dens, wmax
        k = 2*np.pi*np.arange(Nk)/Nk
        self.kx, self.ky = np.meshgrid(k, k, indexing="ij")
        cx, cy = np.cos(self.kx), np.cos(self.ky)
        self.eps = -2*(cx+cy) - 4*tp*cx*cy - 2*tpp*(np.cos(2*self.kx)+np.cos(2*self.ky))
        self.D0inv = M2 + J*(2 + cx + cy)
        self.dform = cx - cy

    def freqs(self, T):
        N = max(16, int(np.ceil(self.wmax/(2*np.pi*T))))
        w = np.pi*T*(2*np.arange(-N, N)+1)
        Om = 2*np.pi*T*np.arange(-(2*N-1), 2*N)
        return N, w, Om

    # ---- building blocks -------------------------------------------------------------
    def green(self, w, mu, Sig):
        return 1.0/(1j*w[None, None, :] - self.eps[:, :, None] + mu - Sig)

    def density(self, T, w, mu, Sig):
        G = self.green(w, mu, Sig); N = len(w)//2
        tail = 1.0/(2*np.pi**2*T*N)
        xi = self.eps - mu + Sig[:, :, -1].real
        nk = 0.5 + T*G.real.sum(axis=2) - xi*tail
        return 2*nk.mean()

    def fix_mu(self, T, w, Sig, mu0):
        f = lambda mu: self.density(T, w, mu, Sig) - self.dens
        a, b = mu0-0.5, mu0+0.5
        while f(a) > 0: a -= 1.0
        while f(b) < 0: b += 1.0
        return brentq(f, a, b, xtol=1e-7)

    def boson(self, T, Om, Gr, cr, N):
        c = fftconvolve(np.conj(Gr), Gr, mode="full", axes=2)            # index j + 2N - 1
        Pir = -2*T*cr[:, :, None]*c
        Pi = np.fft.fft2(Pir, axes=(0, 1)).real
        j0 = 2*N-1
        return 1.0/(self.D0inv[:, :, None] + Om[None, None, :]**2 + Pi[:, :, j0:j0+1] - Pi)

    def sigma_from(self, T, Dr, Gr, cr, N):
        c = fftconvolve(Dr, Gr, mode="full", axes=2)[:, :, 2*N-1:4*N-1]
        return T*cr[:, :, None]*c                                           # Sigma(r,n)

    # ---- normal state ------------------------------------------------------------------
    def normal(self, T, g2, g2p, Sig0=None, mu0=0.0, mix=0.6, tol=2e-5, itmax=400, verbose=False):
        N, w, Om = self.freqs(T); Nk = self.Nk
        cr = np.full((Nk, Nk), g2); cr[0, 0] += g2p
        Sig = np.zeros((Nk, Nk, 2*N), complex) if Sig0 is None else Sig0
        mu = mu0
        for it in range(itmax):
            mu = self.fix_mu(T, w, Sig, mu)
            G = self.green(w, mu, Sig)
            Gr = np.fft.ifft2(G, axes=(0, 1))
            D = self.boson(T, Om, Gr, cr, N)
            Dr = np.fft.ifft2(D, axes=(0, 1)).real
            Sr = self.sigma_from(T, Dr, Gr, cr, N)
            Snew = np.fft.fft2(Sr, axes=(0, 1))
            err = np.abs(Snew-Sig).max()
            Sig = mix*Snew + (1-mix)*Sig
            if verbose: print(f"   it {it} err {err:.2e} mu {mu:.4f}", flush=True)
            if err < tol: break
        mu = self.fix_mu(T, w, Sig, mu)
        G = self.green(w, mu, Sig); Gr = np.fft.ifft2(G, axes=(0, 1))
        D = self.boson(T, Om, Gr, cr, N); Dr = np.fft.ifft2(D, axes=(0, 1)).real
        # leak part of the self-energy (local): g'^2 T sum D_loc G_loc
        Sleak = g2p*T*fftconvolve(Dr[0, 0], Gr[0, 0], mode="full")[2*N-1:4*N-1]
        return dict(T=T, N=N, w=w, Om=Om, mu=mu, Sig=Sig, G=G, D=D, Dr=Dr, Sleak=Sleak, it=it, err=err, g2=g2, g2p=g2p)

    def observables(self, st):
        N, T = st["N"], st["T"]; G0 = st["G"][:, :, N]; S0 = st["Sig"][:, :, N]
        wk = -G0.imag; wk = wk/wk.sum()                                    # Fermi-surface weight
        Zk = 1 - S0.imag/(np.pi*T)
        Z = (wk*Zk).sum()
        leak = -st["Sleak"][N].imag/(np.pi*T)
        # antinode (pi,0) region against node (pi/2,pi/2) region: weight by |d-form|
        d2 = self.dform**2; an = d2 > 0.75*d2.max(); nd = d2 < 0.02*d2.max()
        Zan = (wk*Zk)[an].sum()/wk[an].sum(); Znd = (wk*Zk)[nd].sum()/wk[nd].sum()
        return dict(Z=Z, leak_share=leak/(Z-1), Zan=Zan, Znd=Znd)

    # ---- d-wave gap eigenvalue ---------------------------------------------------------
    def gap_eig(self, st, channel="d", k=1, full_vertex=False):
        N, T, Nk = st["N"], st["T"], self.Nk
        G2 = np.abs(st["G"])**2; Dr = st["Dr"]; g2, g2p = st["g2"], st["g2p"]
        if g2 == 0 and channel == "d" and not full_vertex: return 0.0
        cr = np.full((Nk, Nk), g2)
        if channel == "s" or full_vertex: cr[0, 0] += g2p               # the random coupling pairs only on-site; it drops out of the d-wave channel (checked in test_vertex.py)
        def proj(P):
            P = 0.5*(P + P[:, :, ::-1])                                    # even in frequency
            if channel == "d": P = 0.5*(P - P.transpose(1, 0, 2))
            else: P = 0.5*(P + P.transpose(1, 0, 2))
            return P
        def A(v):
            P = proj(v.reshape(Nk, Nk, 2*N))
            Fr = np.fft.ifft2(G2*P, axes=(0, 1))
            c = fftconvolve(Dr, Fr, mode="full", axes=2)[:, :, 2*N-1:4*N-1]
            out = -T*np.fft.fft2(cr[:, :, None]*c, axes=(0, 1))
            return proj(out).ravel()
        n = Nk*Nk*2*N
        v0 = ((self.dform if channel == "d" else np.ones((Nk, Nk)))[:, :, None]/(1+st["w"][None, None, :]**2)).ravel().astype(complex)
        vals = eigs(LinearOperator((n, n), matvec=A, dtype=complex), k=k, which="LR", v0=v0, tol=1e-5, maxiter=300, ncv=8, return_eigenvectors=False)
        return float(np.max(vals.real))

def interp_sigma(Sig, w_old, w_new):
    out = np.empty(Sig.shape[:2]+(len(w_new),), complex)
    flat = Sig.reshape(-1, Sig.shape[2]); o = out.reshape(-1, len(w_new))
    for i in range(flat.shape[0]):
        o[i] = np.interp(w_new, w_old, flat[i].real) + 1j*np.interp(w_new, w_old, flat[i].imag)
    return out
