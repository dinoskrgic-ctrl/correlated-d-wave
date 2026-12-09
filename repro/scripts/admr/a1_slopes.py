"""Grissonnanche et al., Nature 595, 667 (2021), arXiv:2011.13054v3, Extended Data Table 2 (cosine model, nu = 12 +- 1, t = 160 meV).
Weighted linear fits of 1/tau_iso and 1/tau_aniso against T. Errors are the authors' Hessian (statistical) errors."""
import numpy as np
T  = np.array([25., 20., 12., 6.])
gi = np.array([12.595, 11.937, 10.663, 9.628]); ei = np.array([0.002, 0.003, 0.005, 0.049])
ga = np.array([63.823, 63.565, 63.599, 63.929]); ea = np.array([0.257, 0.759, 0.235, 0.902])
def wfit(x, y, e):
    W = 1/e**2; A = np.vstack([np.ones_like(x), x]).T
    C = np.linalg.inv(A.T @ (W[:, None]*A)); p = C @ (A.T @ (W*y)); chi2 = float(((y - A @ p)/e)**2 @ np.ones_like(y))
    return p, np.sqrt(np.diag(C)), chi2
p, s, c = wfit(T, gi, ei); print(f"1/tau_iso:   slope {p[1]:.4f} +- {s[1]:.4f} ps^-1/K  (chi2 {c:.0f} for 2 dof: the statistical errors are far too small, so use the unweighted slope)")
pu = np.polyfit(T, gi, 1); print(f"             unweighted slope {pu[0]:.4f} ps^-1/K, offset {pu[1]:.2f}")
pa, sa, ca = wfit(T, ga, ea); print(f"1/tau_aniso: slope {pa[1]:.4f} +- {sa[1]:.4f} ps^-1/K (chi2 {ca:.2f}, 2 dof)")
# rescale the error by sqrt(chi2/dof) if > 1
sc = max(1.0, np.sqrt(ca/2)); print(f"             2-sigma upper bound on the antinodal T-slope: {pa[1] + 2*sa[1]*sc:.4f} ps^-1/K;  as a fraction of the isotropic slope: {(pa[1]+2*sa[1]*sc)/pu[0]:.3f}")
print(f"             2-sigma lower bound: {pa[1] - 2*sa[1]*sc:.4f} ps^-1/K = {(pa[1]-2*sa[1]*sc)/pu[0]:.3f} of the isotropic slope")
# 12 K and 25 K only (the two best-determined points)
d = ga[0]-ga[2]; e = np.hypot(ea[0], ea[2]); print(f"12 -> 25 K only: Delta = {d:.3f} +- {e:.3f} ps^-1 over 13 K -> slope {d/13:.4f} +- {e/13:.4f}; 2-sigma upper {(d+2*e)/13:.4f} = {(d+2*e)/13/pu[0]:.3f} of iso")
