"""Two-sector bath model, large-M saddle (real frequency).
A 2D critical field phi (M components, fixed amplitude <phi^2>_T = <phi^2>_0, i.e. u -> inf as in v13 App. C), propagator
   D^R(q, w)^-1 = m(T) + eps_q + P(w),  eps_q in [0, E_L] (flat density of field modes rho = 1/E_L),
   P(w) = -i gam w  +  kap [chiB(0) - chiB^R(w)]
 - gam |w|: Landau damping by the electrons through the random Yukawa coupling (the 2D YSYK boson; v13);
 - kap term: damping/self-energy from a LOCAL conformal sector B with chi''_B(w) = tanh(w/2T) for |w| < LamB (Delta = 1/2,
   the spectrum of the measured neutron continuum).  Re part by Kramers-Kronig.
Local spectrum: chi_loc''(w) = rho [arg(a) - arg(a + E_L)] with a = m + P(w)  (Im D^R > 0 for w > 0).
Bath shape for the electrons: w(x) = chi_loc''(x T) / (pi rho / 2)   (pure YSYK: w = (2/pi) arctan(gam w / m)).
Units: E_L = 1, rho = 1.   usage: python3 sector_bath.py"""
import numpy as np
from scipy.optimize import brentq
EL, EC, LAMB = 1.0, 1.0, 1.0           # field bandwidth, frequency cutoff of the amplitude integral, sector-B cutoff
def chiB_dR(w, T, n=4000):
    """Re[chiB(0) - chiB(w)] for chi'' = tanh(w'/2T) on (0, LamB): -(2/pi) P int dw' chi''(w') w^2 / (w' (w'^2 - w^2))"""
    w = np.atleast_1d(w); out = np.zeros_like(w)
    xp = np.concatenate([np.geomspace(1e-9, LAMB, n)]); chi = np.tanh(xp/(2*T))
    for i, wi in enumerate(w):
        if wi == 0: continue
        den = xp*(xp**2 - wi**2); mask = np.abs(xp - wi) > 1e-3*wi            # principal value by symmetric exclusion of the pole
        f = np.divide(chi*wi**2, den, out=np.zeros_like(xp), where=mask & (den != 0))
        out[i] = -(2/np.pi)*np.trapezoid(f, xp)
    return out
def chiloc(w, T, m, gam, kap, dR=None):
    w = np.atleast_1d(w)
    if dR is None: dR = chiB_dR(w, T) if kap else 0.0
    chiBi = np.where(np.abs(w) < LAMB, np.tanh(w/(2*T)), 0.0)
    a = m + kap*dR - 1j*(gam*w + kap*chiBi)
    return np.angle(a + EL) - np.angle(a)
def amplitude(T, m, gam, kap, wg, dRg):
    c = chiloc(wg, T, m, gam, kap, dRg)
    with np.errstate(over="ignore"): coth = 1/np.tanh(wg/(2*T)) if T > 0 else np.ones_like(wg)
    return np.trapezoid(coth*c, wg)/np.pi
def solve_m(T, gam, kap, wg, dRg, ref):
    f = lambda lm: amplitude(T, np.exp(lm), gam, kap, wg, dRg) - ref
    return float(np.exp(brentq(f, np.log(1e-14), np.log(10.0), xtol=1e-6)))
