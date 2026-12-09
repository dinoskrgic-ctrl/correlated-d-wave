"""Bond-resolved d-wave pairing of the uniform coupling, and the prediction it gives for a correlated random coupling.
Real-space form of the linearized gap equation (manuscript Eq. 7): (A Phi)(r, w_n) = -T sum_m c(r) D(r, w_n - w_m) F(r, w_m),
F = FT[|G|^2 Phi].  So A = sum_r c(r) A_r, and a random coupling with correlation f(r) has d-wave vertex sum_r f(r) A_r.
With Phi the d-wave eigenvector of the uniform kernel (c = g^2), the Rayleigh weights w_r = <Phi|A_r|Phi>/<Phi|Phi> give
e_l(pred) = sum_r f(r) w_r / sum_r w_r (first order in the random part).  Saddle: n, G^2, ell = 0.5, xi_L = 0, T = 0.01 t.
usage: python3 -I bond_weights.py [dens] [G2]"""
import sys, json, numpy as np
sys.argv = [sys.argv[0]] + sys.argv[1:]
dens = float(sys.argv[1]) if len(sys.argv) > 1 else 0.80; G2 = float(sys.argv[2]) if len(sys.argv) > 2 else 12.0
sys.path.insert(0, __import__("os").path.dirname(__import__("os").path.abspath(__file__)))
import lattice_ysyk as L
from scipy.signal import fftconvolve
from scipy.sparse.linalg import LinearOperator, eigs
m = L.Model(Nk=64, J=1.0, M2=0.03, dens=dens, wmax=12.0); Nk = m.Nk; cx, cy = np.cos(m.kx), np.cos(m.ky)
ell = 0.5; g2, g2p = (1-ell)*G2, ell*G2; T = 0.01
def setM(M2): m.M2 = M2; m.D0inv = M2 + m.J*(2 + cx + cy)
def gamQ(st):
    N = st["N"]; j0 = 2*N-1; Om = st["Om"]
    P = [1.0/st["D"][32, 32, j0+j] - m.D0inv[32, 32] - Om[j0+j]**2 for j in (1, 2)]
    return float(1.0/((1/P[0] - 1/P[1])/(1/Om[j0+1] - 1/Om[j0+2])))
Sig, wold, mu, gam = None, None, -1.0, 8.0
for TT in [0.16, 0.08, 0.04, 0.028, 0.02, 0.014, 0.01]:
    M2 = 0.45*gam*TT
    for it in range(6):
        setM(M2); N, w, Om = m.freqs(TT)
        S0 = None if Sig is None else (Sig if len(wold) == len(w) and np.allclose(wold, w) else L.interp_sigma(Sig, wold, w))
        st = m.normal(TT, g2, g2p, Sig0=S0, mu0=mu); Sig, wold, mu = st["Sig"], st["w"], st["mu"]
        gam = gamQ(st); Mn = 0.45*gam*TT
        if abs(Mn-M2) < 0.005*M2: break
        M2 = Mn
N = st["N"]; G2k = np.abs(st["G"])**2; Dr = st["Dr"]
def proj(P): P = 0.5*(P + P[:, :, ::-1]); return 0.5*(P - P.transpose(1, 0, 2))
def conv(v):
    P = proj(v.reshape(Nk, Nk, 2*N)); Fr = np.fft.ifft2(G2k*P, axes=(0, 1))
    return -T*fftconvolve(Dr, Fr, mode="full", axes=2)[:, :, 2*N-1:4*N-1]          # (r, n): kernel before the c(r) factor
def A(v, cr): return proj(np.fft.fft2(cr[:, :, None]*conv(v), axes=(0, 1))).ravel()
n = Nk*Nk*2*N; v0 = (m.dform[:, :, None]/(1+st["w"][None, None, :]**2)).ravel().astype(complex)
cg = np.full((Nk, Nk), g2)
vals, vecs = eigs(LinearOperator((n, n), matvec=lambda v: A(v, cg), dtype=complex), k=1, which="LR", v0=v0, tol=1e-6, maxiter=300, ncv=8)
lam = vals[0].real; phi = vecs[:, 0]; phi = phi/np.linalg.norm(phi)
C = conv(phi)                                                  # (r, n)
Phk = phi.reshape(Nk, Nk, 2*N)
# <Phi| FFT_k[ delta_r C(r) ] > for each r: Parseval -> <Phi|A_r|Phi> = Nk^2 * sum_n conj(Phi(r,n)) C(r,n) with Phi(r) = ifft2(Phi(k))
Phr = np.fft.ifft2(Phk, axes=(0, 1))
wr = (Nk*Nk*np.sum(np.conj(Phr)*C, axis=2)).real            # per unit c(r)
tot = g2*wr.sum()
print(f"n = {dens}, G2 = {G2}, ell = 0.5 saddle at T = {T}: lam_d(uniform only) = {lam:.4f};  g^2 sum_r w_r = {tot:.4f}")
ix = np.minimum(np.arange(Nk), Nk-np.arange(Nk)); R2 = ix[:, None]**2 + ix[None, :]**2
shells = sorted(set(R2.ravel().tolist()))[:8]
print("bond |r|^2   share of the d-wave eigenvalue")
for s in shells: print(f"   {s:3d}        {wr[R2 == s].sum()/wr.sum():+.4f}")
out = {}
for xi in (0.35, 0.5, 0.7, 1.0, 1.5, 2.0, 3.0):
    f = np.exp(-R2/(2*xi**2)); e = (f*wr).sum()/wr.sum(); out[xi] = e
    print(f"xi_L = {xi:<4g}  f(a) = {np.exp(-0.5/xi**2):.3f}   e_l(pred) = sum f w / sum w = {e:.3f}")
json.dump(dict(dens=dens, G2=G2, lam=lam, shares={int(s): float(wr[R2 == s].sum()/wr.sum()) for s in shells}, e_pred={str(k): v for k, v in out.items()}),
          open(f"bond_weights_n{dens:g}_G{G2:g}.json", "w"))
