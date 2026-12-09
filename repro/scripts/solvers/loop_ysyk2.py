"""Random loop-current Yukawa bath (TR-odd), one band (Nd-LSCO), same boson dynamics and mass lock as the PRB (r0 = 0.45, J = 1).
H_int = sum_r A_r phi_r O_r, A_r white noise between plaquettes, O_r = cos(a) J_circ + sin(a) J_diag (bond currents i(c_i^+ c_j - h.c.)).
Normal kernel W(k,k') = |gamma(k,k')|^2, pairing kernel W_pp(k,k') = gamma(k,k') gamma(-k,-k') (singlet, real boson field).
Sigma(k,n) = g2 T sum_m D_loc(n-m) <W(k,k') G(k',m)>_k' ;  Pi(j) = -2 g2 T sum_m <G(k,m) W(k,k') G(k',m+j)>_{k,k'}
Gap: Phi(k,n) = g2 T sum_m D_loc(n-m) <W_pp(k,k') |G(k',m)|^2 Phi(k',m)>_k'  +  V T f_k sum_m <f |G|^2 Phi>   (static AF glue, J = 8V/3)
Observables: single-particle AN/N, exact Boltzmann transport weight w (b = 1/w), d-wave lambda for several V.
usage: python3 -I loop_ysyk.py ALPHA_DEG G2[,..] V1,V2,.."""
import sys, os, json, time, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import lattice_ysyk as L
from scipy.sparse.linalg import LinearOperator, eigs
from scipy.signal import fftconvolve
AL = np.radians(float(sys.argv[1])); G2s = [float(x) for x in sys.argv[2].split(",")]; VS = [float(x) for x in sys.argv[3].split(",")]
Nk = 48; m = L.Model(Nk=Nk, J=1.0, M2=0.03, dens=0.80, wmax=12.0); R0 = 0.45
kx, ky = m.kx.ravel(), m.ky.ravel(); NK2 = kx.size; cx, cy = np.cos(m.kx), np.cos(m.ky)
mk = (((-np.arange(Nk)) % Nk)[:, None]*Nk + ((-np.arange(Nk)) % Nk)[None, :]).ravel()
def bond(u, v):                                   # gamma for i(c+_{r+u} c_{r+v} - h.c.):  i(e^{-ik.u} e^{ik'.v} - e^{-ik.v} e^{ik'.u})
    ku = np.exp(-1j*(kx*u[0] + ky*u[1])); kv = np.exp(-1j*(kx*v[0] + ky*v[1]))
    return 1j*(ku[:, None]*np.conj(kv)[None, :] - kv[:, None]*np.conj(ku)[None, :])
P = [(0, 0), (1, 0), (1, 1), (0, 1)]
Jc = sum(bond(P[i], P[(i+1) % 4]) for i in range(4))
Jd = bond((0, 0), (1, 1)) - bond((1, 0), (0, 1))
gam = np.cos(AL)*Jc + np.sin(AL)*Jd
W = np.abs(gam)**2; Wpp = (gam*gam[mk][:, mk]).real; del gam, Jc, Jd
if float(sys.argv[1]) < 0: W = np.ones_like(W); Wpp = np.ones_like(W)          # reference: local density vertex (on-site YSYK normal state)
XIS = float(os.environ.get("XI_STAG", "0")); MODE = os.environ.get("VMODE", "loop")
if XIS > 0 or MODE == "spin":                     # staggered correlation <A_r A_r'> = f(r-r')(-1)^(r-r') -> F(k - k' - Q)
    qx = kx[:, None] - kx[None, :] - np.pi; qy = ky[:, None] - ky[None, :] - np.pi; Fq = np.zeros_like(qx)
    for a_ in range(-8, 9):
        for b_ in range(-8, 9):
            fr = np.exp(-(a_*a_ + b_*b_)/(2*XIS*XIS)) if XIS > 0 else float(a_ == 0 and b_ == 0)
            if fr > 1e-8: Fq += fr*np.cos(qx*a_ + qy*b_)
    Fq = np.maximum(Fq, 0); del qx, qy
    if MODE == "spin": W = Fq.copy(); Wpp = -Fq.copy()      # spin-like (pi,pi) density vertex (repulsive singlet, as the PRB random part)
    else: W = W*Fq; Wpp = Wpp*Fq
    norm2 = W.mean(); W /= norm2; Wpp /= norm2
norm = W.mean(); W /= norm; Wpp /= norm                         # normalize so <W> = 1 (G2 is the mean coupling, as in the PRB)
f = (cx - cy).ravel()
def setM(M2): m.M2 = M2; m.D0inv = M2 + m.J*(2 + cx + cy)
def solve(T, g2, Sig0, mu0, M2, mix=0.5, tol=2e-5, itmax=500):
    N, w, Om = m.freqs(T); Sig = np.zeros((Nk, Nk, 2*N), complex) if Sig0 is None else Sig0; mu = mu0; setM(M2)
    for it in range(itmax):
        mu = m.fix_mu(T, w, Sig, mu); G = m.green(w, mu, Sig).reshape(NK2, 2*N)
        X = W @ G/NK2                                              # <W(k,k') G(k',m)>_k'
        C = G.T @ X/NK2                                            # C[m, m'] = <G(k,m) W G(k',m')>
        Pi = np.array([-2*g2*T*np.trace(C, offset=j) for j in range(-(2*N-1), 2*N)]).real
        j0 = 2*N-1; gq = (Pi[j0] - Pi[j0+1])/Om[j0+1]
        Dq = 1.0/(M2 + m.D0inv.ravel()[:, None] - M2 + Om[None, :]**2 + Pi[j0] - Pi[None, :]); Dl = Dq.mean(axis=0)
        S = g2*T*fftconvolve(Dl[None, :], X, mode="full", axes=1)[:, 2*N-1:4*N-1]
        Snew = S.reshape(Nk, Nk, 2*N); err = np.abs(Snew - Sig).max(); Sig = mix*Snew + (1-mix)*Sig
        if err < tol: break
    mu = m.fix_mu(T, w, Sig, mu); G = m.green(w, mu, Sig).reshape(NK2, 2*N)
    return dict(T=T, N=N, w=w, mu=mu, Sig=Sig, G=G, Dl=Dl, gam=gq, it=it, err=err)
def observables(st):
    N, T = st["N"], st["T"]; G0 = st["G"][:, N]; S0 = st["Sig"].reshape(NK2, -1)[:, N]
    wk = -G0.imag; wk = wk/wk.sum(); Gam = -S0.imag                              # single-particle rate at i pi T
    c2 = f**2; an = c2 > 0.75*c2.max(); nd = c2 < 0.02*c2.max(); av = lambda F, s: (wk*F)[s].sum()/wk[s].sum()
    anis = float(av(Gam, an)/av(Gam, nd))
    # exact Boltzmann weight on the Fermi shell: Gam_k Phi_k - sum_k' K(k,k') Phi_k' = v_k, K = W * (in-scattering weight)
    sel = wk > 1e-3*wk.max(); ws = wk[sel]/wk[sel].sum()
    vx = (2*np.sin(kx) + 4*(-0.1364)*np.sin(kx)*np.cos(ky) + 4*0.0682*np.sin(2*kx))[sel]
    Ws = W[np.ix_(sel, sel)]; Gs = Ws @ ws                                        # out-scattering ∝ sum_k' W ws
    A = np.diag(Gs) - Ws*ws[None, :]; Phi = np.linalg.solve(A + 1e-12*np.eye(A.shape[0]), vx)
    sig = (ws*vx*Phi).sum(); sig_sp = (ws*vx**2/Gs).sum()
    c2a = np.abs(np.cos(2*np.arctan2(np.sin(ky), np.sin(kx)) if False else np.cos(2*np.arctan2(ky - 2*np.pi*(ky > np.pi), kx - 2*np.pi*(kx > np.pi)))))
    epsb = m.eps.ravel(); xib = epsb - st["mu"] + st["Sig"].reshape(NK2, -1)[:, N].real; fsw = np.exp(-(xib/0.12)**2); fsb = fsw > 0.05
    bins = np.linspace(0, 1, 21); cg, gg = [], []
    for i in range(20):
        mm = fsb & (c2a >= bins[i]) & (c2a < bins[i+1])
        if mm.any(): cg.append(float(c2a[mm].mean())); gg.append(float(np.average(Gam[mm], weights=fsw[mm])))
    return dict(anis=anis, Gsp_over_T=float((wk*Gam).sum()/T), w=float(sig_sp/sig), Z=float((wk*(1 + Gam/(np.pi*T))).sum()), prof=[cg, gg])
def gap(st, g2, V):
    N, T = st["N"], st["T"]; G2a = np.abs(st["G"])**2; Dl = st["Dl"]
    def proj(Pm): Pm = Pm.reshape(Nk, Nk, 2*N); Pm = 0.5*(Pm + Pm[:, :, ::-1]); Pm = 0.5*(Pm - Pm.transpose(1, 0, 2)); return Pm.reshape(NK2, 2*N)
    def A(v):
        Ph = proj(v.reshape(NK2, 2*N)); F = G2a*Ph
        out = g2*T*fftconvolve(Dl[None, :], Wpp @ F/NK2, mode="full", axes=1)[:, 2*N-1:4*N-1]
        if V: out = out + V*T*f[:, None]*(f[:, None]*F).mean(axis=0).sum()
        return proj(out).ravel()
    n = NK2*2*N; v0 = (f[:, None]/(1 + st["w"][None, :]**2)).ravel().astype(complex)
    try: vals = eigs(LinearOperator((n, n), matvec=A, dtype=complex), k=1, which="LR", v0=v0, tol=1e-5, maxiter=400, ncv=8, return_eigenvectors=False)
    except Exception: return 0.0                                                    # kernel identically zero in d (local vertex)
    return float(np.max(vals.real))
LAD = [0.16, 0.08, 0.04, 0.028, 0.02, 0.014, 0.01, 0.007, 0.005]
for g2 in G2s:
    Sig, wold, mu, gq = None, None, -1.0, 8.0*g2/12
    for T in LAD:
        t0 = time.time(); M2 = R0*gq*T
        for it in range(8):
            N, w, Om = m.freqs(T)
            S0 = None if Sig is None else (Sig if len(wold) == len(w) else L.interp_sigma(Sig, wold, w))
            st = solve(T, g2, S0, mu, M2); Sig, wold, mu, gq = st["Sig"], st["w"], st["mu"], st["gam"]
            Mn = R0*gq*T
            if abs(Mn - M2) < 0.005*M2: break
            M2 = Mn
        if T > 0.041: continue
        rec = dict(alpha=float(np.degrees(AL)), G2=g2, T=T, M2=M2, gam=gq, it=st["it"], err=st["err"], **observables(st),
                   **{f"lam_V{V:g}": gap(st, g2, V) for V in VS}, sec=round(time.time()-t0, 1))
        print(json.dumps(rec), flush=True); del st
