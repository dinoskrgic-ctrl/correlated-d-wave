"""Candidate identity: d-density-wave / staggered-flux fluctuations (TR-odd, spin singlet, Q = (pi,pi)), coupled through a
random amplitude with staggered correlation <A_r A_r'> = f(r-r') (-1)^(r-r'),  f = exp(-r^2/2 xi^2).
Kernel on the Fermi surface: W(k,k') = |gamma(k,k')|^2 F(k - k' - Q), gamma = circulating plaquette bond current (alpha = 0
loop vertex), F = FT of f. Pairing kernel W_pp = -W (TR-odd). Compare: same F with a SPIN-like density vertex (gamma = 1,
the correlated AF channel of the PRB, which fits ADMR). Static (low-frequency) kernel, exact Boltzmann w, d ratio."""
import numpy as np, json, sys
tp, tpp = -0.1364, 0.0682; Nk, sm = 128, 0.05
k = 2*np.pi*np.arange(Nk)/Nk; KX, KY = np.meshgrid(k, k, indexing="ij"); kx, ky = KX.ravel(), KY.ravel()
eps = -2*(np.cos(kx)+np.cos(ky)) - 4*tp*np.cos(kx)*np.cos(ky) - 2*tpp*(np.cos(2*kx)+np.cos(2*ky))
mu = np.sort(eps)[int(0.4*eps.size)]; fs = np.exp(-((eps-mu)/sm)**2); sel = fs > 1e-3*fs.max(); x, y, ws = kx[sel], ky[sel], fs[sel]/fs[sel].sum()
vx = 2*np.sin(x) + 4*tp*np.sin(x)*np.cos(y) + 4*tpp*np.sin(2*x)
def bond(u, v):
    ku = np.exp(-1j*(x*u[0] + y*u[1])); kv = np.exp(-1j*(x*v[0] + y*v[1]))
    return 1j*(ku[:, None]*np.conj(kv)[None, :] - kv[:, None]*np.conj(ku)[None, :])
P = [(0, 0), (1, 0), (1, 1), (0, 1)]; Jc = sum(bond(P[i], P[(i+1) % 4]) for i in range(4))
qx = x[:, None] - x[None, :] - np.pi; qy = y[:, None] - y[None, :] - np.pi
def Fq(xi):                                  # lattice FT of exp(-r^2/2xi^2), periodic
    if xi <= 0: return np.ones_like(qx)
    R = np.arange(-8, 9); out = np.zeros_like(qx)
    for a in R:
        for b in R:
            fr = np.exp(-(a*a + b*b)/(2*xi*xi))
            if fr > 1e-8: out += fr*np.cos(qx*a + qy*b)
    return out
c2 = np.abs(np.cos(2*np.arctan2(y, x))); f = np.cos(x) - np.cos(y); fd = f/np.sqrt((ws*f**2).sum())
def analyse(W, Wpp, lab):
    G = W @ ws; prof = G/np.sum(G*ws)
    an = (ws*G)[c2 > 0.75].sum()/ws[c2 > 0.75].sum(); nd = (ws*G)[c2 < 0.1].sum()/ws[c2 < 0.1].sum()
    A = np.diag(G) - W*ws[None, :]; Phi = np.linalg.solve(A + 1e-12*np.eye(len(ws)), vx); w = (ws*vx**2/G).sum()/(ws*vx*Phi).sum()
    dr = float((ws*fd) @ Wpp @ (ws*fd))/float(ws @ W @ ws); sr = float(ws @ Wpp @ ws)/float(ws @ W @ ws)
    bins = np.linspace(0, 1, 41); cg = []; gg = []
    for i in range(40):
        m = (c2 >= bins[i]) & (c2 < bins[i+1])
        if m.any(): cg.append(float(c2[m].mean())); gg.append(float(np.average(prof[m], weights=ws[m])))
    mono = bool(np.all(np.diff(np.convolve(gg, np.ones(3)/3, mode='valid')) > -0.01))
    print(f"  {lab:34s} AN/N = {an/nd:5.2f}  b = 1/w = {1/w:.2f}  d-ratio = {dr:+.2f}  s-ratio = {sr:+.2f}  monotonic: {mono}  profile@|c2|=0,.4,.8,1: " + " ".join(f"{np.interp(v, cg, gg):.2f}" for v in (0, .4, .8, 1)))
    return [cg, gg]
out = {}
print("Static-kernel test of candidate identities (Nd-LSCO band, n = 0.80):")
for xi in (0.5, 0.7, 1.0, 1.5):
    F = Fq(xi); F = np.maximum(F, 0)
    Wd = np.abs(Jc)**2*F; out[f"DDW xi={xi}"] = analyse(Wd, -Wd, f"DDW / staggered flux, xi={xi}")
    Wa = F.copy();          analyse(Wa, -Wa, f"spin-like (pi,pi) density, xi={xi}")
json.dump(out, open("prof_ddw.json", "w"))
