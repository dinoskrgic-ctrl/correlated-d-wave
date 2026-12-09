"""Large-N Eliashberg for the Emery three-band model coupled to one critical boson through spatially random, orbital-resolved
Yukawa couplings (local in space, uncorrelated between cells). Same boson as the PRB lattice code: D^-1(q, iW) = M2 + J(2 + cos qx
+ cos qy) + W^2 + Pi(0) - Pi(iW), mass lock M2 = r0 gamma T (r0 = 0.45), J = 1. Energies in units of t_eff of the lowest hole band.
Vertex V (3x3, local):  'inter'  = O_x <-> O_y bond, spin-like (V = tau^x in the O block; singlet pairing sign -1)
                        'intra'  = O_x and O_y densities with independent random amplitudes, charge-like (pairing sign +1)
                        'cu'     = Cu density, spin-like (reference: the one-band on-site YSYK)
Sigma(n)  = g2 T sum_m D_loc(n-m) sum_V V G_loc(m) V
Pi(j)     = -2 g2 T sum_m sum_V Tr[V G_loc(m) V G_loc(m+j)]
Gap (linearized, local): Phi(n) = s_pair g2 T sum_m D_loc(n-m) sum_V V F_loc(m) V  -  U_p T sum_m diag_O(F_loc(m)),
   F_loc(m) = <G(k,m) Phi(m) G(-k,m)^*>_k ; channels: B1g = diag(0,1,-1), A1g(O) = diag(0,1,1).
usage: python3 -I ysyk3.py VERTEX G2[,G2..] [Up] [p]"""
import sys, os, json, time, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); from band3 import H3
from scipy.optimize import brentq
VTX = sys.argv[1]; G2s = [float(x) for x in sys.argv[2].split(",")]; UPS = [float(x) for x in sys.argv[3].split(",")] if len(sys.argv) > 3 else [0.0]; Up = 0.0; P = float(sys.argv[4]) if len(sys.argv) > 4 else 0.24
TPP, DL = 0.5, float(os.environ.get("DL", "2.5")); Nk = 48; WMAX = 12.0; J = 1.0; R0 = 0.45
k = 2*np.pi*np.arange(Nk)/Nk; KX, KY = np.meshgrid(k, k, indexing="ij")
E0 = np.linalg.eigvalsh(H3(KX, KY, 1.0, TPP, DL))[..., 0]; TEFF = (E0.max() - E0.min())/8
H = H3(KX, KY, 1.0, TPP, DL).reshape(-1, 3, 3)/TEFF; NK2 = H.shape[0]
mk = (((-np.arange(Nk)) % Nk)[:, None]*Nk + ((-np.arange(Nk)) % Nk)[None, :]).ravel()          # index of -k
D0inv = (J*(2 + np.cos(KX) + np.cos(KY))).ravel()
NH = 1 + P                                                                                       # holes per cell (both spins)
if VTX == "inter": Vs = [np.array([[0, 0, 0], [0, 0, 1], [0, 1, 0]], float)]; SP = -1.0
elif VTX == "intra": Vs = [np.diag([0., 1, 0]), np.diag([0., 0, 1])]; SP = +1.0
elif VTX == "cu": Vs = [np.diag([1., 0, 0])]; SP = -1.0
elif VTX.startswith("mix:"):                                  # share c of the random coupling on the O_x-O_y bond, 1-c on Cu; both spin-like
    cO = float(VTX[4:]); Vs = [np.sqrt(1-cO)*np.diag([1., 0, 0]), np.sqrt(cO)*np.array([[0, 0, 0], [0, 0, 1], [0, 1, 0]], float)]; SP = -1.0
def freqs(T):
    N = max(16, int(np.ceil(WMAX/(2*np.pi*T)))); w = np.pi*T*(2*np.arange(-N, N)+1); Om = 2*np.pi*T*np.arange(-(2*N-1), 2*N); return N, w, Om
def greens(w, mu, Sig):                                     # G(k, n) for all n: (NK2, 2N, 3, 3); G(k,-n) = G(k,n)^dagger
    N = len(w)//2
    A = (1j*w[N:] + mu)[None, :, None, None]*np.eye(3) - H[:, None] - Sig[None, N:]
    Gp = np.linalg.inv(A); Gm = np.conj(np.swapaxes(Gp, 2, 3))[:, ::-1]
    return np.concatenate([Gm, Gp], axis=1)
def density(T, w, mu, Sig):
    N = len(w)//2; St = Sig[-1].real; Ht = H + St[None]
    e = np.linalg.eigvalsh(Ht); n0 = (1/(np.exp((e - mu)/T) + 1)).sum(axis=1).mean()
    G = greens(w, mu, Sig)[:, N:]; G0 = np.linalg.inv((1j*w[N:] + mu)[None, :, None, None]*np.eye(3) - Ht[:, None])
    return 2*(n0 + 2*T*np.real(np.trace(G - G0, axis1=2, axis2=3)).sum(axis=1).mean())
def fix_mu(T, w, Sig, mu0):
    f = lambda m: density(T, w, m, Sig) - NH
    a, b = mu0 - 0.5, mu0 + 0.5
    while f(a) > 0: a -= 1
    while f(b) < 0: b += 1
    return brentq(f, a, b, xtol=1e-6)
def conv_local(D, X, N):                                    # Y(n) = T-less sum_m D(n-m) X(m); D on Om grid (4N-1), X on w grid (2N)
    from scipy.signal import fftconvolve
    return fftconvolve(D[:, None, None], X, mode="full", axes=0)[2*N-1:4*N-1]
def boson(T, Om, Gl, N, M2):
    Pi = np.zeros(4*N-1, complex)
    for V in Vs:
        VG = np.einsum("ab,mbc->mac", V, Gl)
        for a in range(3):
            for c in range(3):
                x, y = VG[:, a, c], VG[:, c, a]                       # Pi(j) = -2T sum_m sum_ac VG_ac(m) VG_ca(m+j); np.correlate conjugates its 2nd arg
                Pi += -2*T*np.correlate(y, np.conj(x), mode="full")    # index j + 2N - 1
    Pi = Pi.real; j0 = 2*N-1
    gam = (Pi[j0] - Pi[j0+1])/Om[j0+1]
    Dq = 1.0/(M2 + D0inv[:, None] + Om[None, :]**2 + Pi[j0] - Pi[None, :])
    return Dq.mean(axis=0), gam
def solve(T, g2, Sig0, mu0, M2, mix=0.5, tol=2e-5, itmax=400):
    N, w, Om = freqs(T); Sig = np.zeros((2*N, 3, 3), complex) if Sig0 is None else Sig0; mu = mu0
    mu = fix_mu(T, w, Sig, mu)
    for it in range(itmax):
        if it % 4 == 3:                                                                  # one secant step on mu every 4 iterations
            n1 = density(T, w, mu, Sig) - NH; n2 = density(T, w, mu + 1e-3, Sig) - NH; mu = mu - n1*1e-3/(n2 - n1)
        G = greens(w, mu, Sig); Gl = G.mean(axis=0)
        Dl, gam = boson(T, Om, Gl, N, M2)
        S = np.zeros_like(Sig)
        for V in Vs: S += g2*T*conv_local(Dl, np.einsum("ab,mbc,cd->mad", V, Gl, V), N)
        err = np.abs(S - Sig).max(); Sig = mix*S + (1-mix)*Sig
        if err < tol: break
    mu = fix_mu(T, w, Sig, mu); G = greens(w, mu, Sig); Gl = G.mean(axis=0); Dl, gam = boson(T, Om, Gl, N, M2)
    return dict(T=T, N=N, w=w, mu=mu, Sig=Sig, G=G, Dl=Dl, gam=gam, it=it, err=err)
def gap(st, g2, chan, Up=0.0):
    N, T, G = st["N"], st["T"], st["G"]; Dl = st["Dl"]; P0 = np.diag([0., 1, 1 if chan == "s" else -1])
    A = np.einsum("knab,bc,kncd->nad", G, P0, np.conj(G[mk]))/NK2                   # F_loc per unit amplitude, (2N,3,3)
    VAV = sum(np.einsum("ab,nbc,cd->nad", V, A, V) for V in Vs)
    a = VAV[:, 1, 1]; b = A[:, 1, 1]                                                  # O_x component (O_y follows by symmetry)
    n = np.arange(2*N); Kmat = SP*g2*T*Dl[(n[:, None] - n[None, :]) + 2*N-1]*a[None, :] - Up*T*b[None, :]
    ev = np.linalg.eigvals(Kmat); return float(np.max(ev.real))
def fs_rates(st):
    N, T = st["N"], st["T"]; Gn = st["G"][:, N]; Sn = st["Sig"][N]
    e, U = np.linalg.eigh(H + st["Sig"][-1].real[None]); psi = U[:, :, 0]
    xi = e[:, 0] - st["mu"]; wfs = np.exp(-(xi/(2*np.pi*T*2))**2)                     # Fermi-surface weight
    Gam = -np.einsum("ka,ab,kb->k", np.conj(psi), Sn, psi).imag/T
    c2 = (np.cos(KX) - np.cos(KY)).ravel()**2; an = c2 > 0.75*c2.max(); nd = c2 < 0.02*c2.max()
    av = lambda F, m: float((wfs*F)[m].sum()/wfs[m].sum())
    return float((wfs*Gam).sum()/wfs.sum()), av(Gam, an)/av(Gam, nd)
LAD = [0.16, 0.08, 0.04, 0.028, 0.02, 0.014, 0.01, 0.007]
for g2 in G2s:
    Sig, wold, mu, gam = None, None, float(np.sort(np.linalg.eigvalsh(H)[:, 0])[int(NH/2*NK2)]), 2.0*g2/12
    for T in LAD:
        t0 = time.time(); M2 = R0*gam*T
        for it in range(8):
            N, w, Om = freqs(T)
            S0 = None
            if Sig is not None:
                S0 = Sig if len(wold) == len(w) else np.array([[np.interp(w, wold, Sig[:, a, b].real) + 1j*np.interp(w, wold, Sig[:, a, b].imag) for b in range(3)] for a in range(3)]).transpose(2, 0, 1)
            st = solve(T, g2, S0, mu, M2); Sig, wold, mu, gam = st["Sig"], st["w"], st["mu"], st["gam"]
            Mn = R0*gam*T
            if abs(Mn - M2) < 0.005*M2: break
            M2 = Mn
        if T > 0.041: continue
        Gsp, anis = fs_rates(st)
        rec = dict(vtx=VTX, G2=g2, p=P, T=T, teff_tpd=TEFF, M2=M2, gam=gam, it=st["it"], err=st["err"], Gsp_over_T=Gsp, anis=anis,
                   **{f"lam_d_U{u:g}": gap(st, g2, "d", u) for u in UPS}, **{f"lam_s_U{u:g}": gap(st, g2, "s", u) for u in UPS}, sec=round(time.time()-t0, 1))
        print(json.dumps(rec), flush=True)
