"""Two-sector bath model scan: kappa (sector-B damping strength) x T. For each: fixed-amplitude m, local spectrum w(x), its knee x_half,
beta and C_b (v13 integrals, same code as bath_inversion/invert.py), and the electrons' share of the field damping at w = T,
eta_d = gam T / (gam T + kap tanh(1/2))  (v13 Eq. reservoir: eta = c_L/(c_L + c_R) for an Ohmic reservoir; here evaluated at w = T)."""
import numpy as np, sys, json
sys.path.insert(0, '.'); import sector_bath as C
sys.path.insert(0, '../bath_inversion')
from scipy.integrate import quad
def nB(x): return 1.0/np.expm1(x)
def f(x): return 0.5*(1 - np.tanh(x/2))
def numbers(w):
    beta = 2*quad(lambda x: w(x)/np.sinh(x), 1e-9, 60, limit=400)[0]
    es = np.linspace(0, 30, 121)
    def ImSig(e):
        g = lambda x: 0.5*np.pi*w(x)*(2*nB(x) + f(x+e) + f(x-e))
        return quad(g, 1e-9, 20, limit=400)[0] + quad(g, 20, 200, limit=400)[0]
    ims = np.array([ImSig(e) for e in es]); mf = 1/(4*np.cosh(es/2)**2)
    return beta, 1/(2*np.trapezoid(mf/(2*ims), es))
gam = 1.0; wg = np.geomspace(1e-9, C.EC, 5000)
ref = np.trapezoid(C.chiloc(wg, 1e-12, 0.0, gam, 0.0, 0.0), wg)/np.pi          # T = 0 critical amplitude (m = 0, kap = 0)
out = []
for kap_rel in (0.0, 0.1, 0.3, 1.0, 3.0):          # kap in units of gam * T_ref, T_ref = 1e-3 (13 K-ish)
    kap = kap_rel*gam*1e-3
    for T in (3e-4, 1e-3, 3e-3):
        dRg = C.chiB_dR(wg, T) if kap else 0.0
        # the T = 0 reference amplitude must include sector B too (critical point defined at T = 0 with the same kap)
        ref_k = ref if not kap else np.trapezoid(C.chiloc(wg, 1e-9, 0.0, gam, kap, C.chiB_dR(wg, 1e-9)), wg)/np.pi
        m = C.solve_m(T, gam, kap, wg, dRg, ref_k)
        xs = np.geomspace(1e-3, 200, 600); ws_ = np.interp(xs*T, wg, C.chiloc(wg, T, m, gam, kap, dRg))/(np.pi/2)
        wfun = lambda x: float(np.interp(x, xs, ws_, left=0.0, right=ws_[-1]))
        xh = float(np.interp(0.5*ws_[np.searchsorted(xs, 20)], ws_[:np.searchsorted(xs, 20)], xs[:np.searchsorted(xs, 20)]))
        b, Cb = numbers(wfun); eta_d = gam*T/(gam*T + kap*np.tanh(0.5))
        rec = dict(kap_rel=kap_rel, T=T, r=m/(gam*T), w20=float(ws_[np.searchsorted(xs, 20)]), w1=wfun(1.0), x_half=xh, beta=b, Cb=Cb, Ropt=2*Cb/np.pi, eta_d=eta_d, Q=eta_d*Cb)
        out.append(rec); print(json.dumps({k: round(v, 3) if isinstance(v, float) else v for k, v in rec.items()}), flush=True)
json.dump(out, open('scan.json', 'w'), indent=0)
