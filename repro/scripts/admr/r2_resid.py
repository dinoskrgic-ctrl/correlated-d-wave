"""Residuals of the joint fit M0 (r2_realdata.py) to the published Nd-LSCO ADMR: how correlated are they, and by how much must
the formal errors (which assume independent points) be inflated?  Inflation = sqrt(2 tau_int - 1)... computed per curve from the
normalized autocorrelation of the residual sequence along theta (summed until it first drops below zero).
Also draws data and fit (rho_zz(theta)/rho_zz(0)) for the supplement.
usage: python3 -I r2_resid.py DATA_DIR  -> r2_resid_output.txt, fig_admr_fit.pdf/.png"""
import sys, os, glob, re; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, chambers as C, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
from scipy.signal import savgol_filter
from scipy.interpolate import CubicSpline
HERE = os.path.dirname(os.path.abspath(__file__)); PRL = os.path.join(HERE, "..", "..", "..", "manuscript", "figures")   # the manuscript figure folder
DD = os.path.abspath(sys.argv[1]) if len(sys.argv) > 1 else os.path.join(HERE, "wrap_data"); os.chdir(HERE)
# M0 optimum (r2_M0.txt): one nu, one kappa, G_iso(T), G_an(T)
NU = 12.0978; KAP = 1.0728*np.mean([9.9344e-01, 1.1286e+00, 1.2538e+00, 1.3255e+00])
GI = {6: 9.5832, 12: 10.5819, 20: 11.8575, 25: 12.6518}; GA = {6: 58.8689, 12: 58.8242, 20: 58.9484, 25: 58.7866}
data = {}
for f in sorted(glob.glob(os.path.join(DD, "Fig2a_H45T*phi*.dat"))):
    T, ph = map(int, re.findall(r"T(\d+)phi(\d+)", f)[0]); d = np.loadtxt(f)
    sig = np.sqrt(np.mean((d[:, 1]-savgol_filter(d[:, 1], 21, 3))**2)); data[(T, ph)] = (d[:, 0], d[:, 1], sig)
TH = np.arange(0, 101, 5.0); X, Y, Z, W = C.fermi_surface(96, 12)
out = open("r2_resid_output.txt", "w"); infl = []
fig, ax = plt.subplots(1, 4, figsize=(7.2, 2.2), sharey=False); fig.subplots_adjust(left=0.07, right=0.99, bottom=0.2, top=0.88, wspace=0.35)
cols = {0: "#2a6fb0", 15: "#3a9a5b", 30: "#8a5fb0", 45: "#d6604d"}
for (T, ph), (th, r, s) in sorted(data.items()):
    g = lambda p: (GI[T] + GA[T]*np.abs(np.cos(2*p))**NU)*1e12
    model = CubicSpline(TH, [KAP/C.sigma_zz(*C.orbits(X, Y, Z, t, ph), W, g) for t in TH])(th)
    res = (r - model)/s; x = res - res.mean(); ac = np.correlate(x, x, "full")[len(x)-1:]/np.dot(x, x)
    k = int(np.argmax(ac < 0)) if np.any(ac < 0) else len(ac); tau = 0.5 + ac[1:k].sum(); f_ = np.sqrt(max(1.0, 2*tau))
    infl.append(f_); rms = np.sqrt(np.mean(((r-model)/r)**2))*1e6
    out.write(f"T={T:>2} phi={ph:>2}: rms misfit {rms:6.1f} ppm (noise {s/r[0]*1e6:5.1f} ppm), tau_int {tau:5.1f} points, inflation {f_:4.1f}\n")
    i = [6, 12, 20, 25].index(T); ax[i].plot(th, r/r[0], ".", ms=1.2, color=cols[ph]); ax[i].plot(th, model/model[0], "-", lw=0.8, color=cols[ph], label=f"$\\phi={ph}^\\circ$")
    ax[i].set_title(f"{T} K", fontsize=7); ax[i].set_xlabel(r"$\theta$ (deg)", fontsize=7); ax[i].tick_params(labelsize=6)
ax[0].set_ylabel(r"$\rho_{zz}(\theta)/\rho_{zz}(0)$", fontsize=7); ax[3].legend(fontsize=5.5, frameon=False)
for _d in (".", PRL): fig.savefig(os.path.join(_d, "fig_admr_fit.pdf")); fig.savefig(os.path.join(_d, "fig_admr_fit.png"), dpi=200)
out.write(f"\nmedian inflation factor {np.median(infl):.1f} (range {min(infl):.1f}-{max(infl):.1f}); formal errors of r2_realdata.py should be multiplied by it,\n"
          f"and chi2 differences divided by its square.\n"); out.close(); print(open("r2_resid_output.txt").read())
