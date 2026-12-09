"""Does the published per-T fit (ED Table 2: G_iso(T), G_an = 63.9/63.6/63.6/63.8, nu = 12) reproduce the measured rise of
rho_zz(theta = 0) between 6 and 25 K (data: 6.030/6.260/6.550/6.710 e-5 Ohm m, +11.3%)?  Chambers, their band, 45 T."""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, chambers as C
X, Y, Z, W = C.fermi_surface(96, 12); VZ, PH, dt = C.orbits(X, Y, Z, 0.0, 0.0)
VZ0, PH0, dt0 = C.orbits(X, Y, Z, 0.0, 0.0, B=1e-6)
gi = [9.628, 10.663, 11.937, 12.595]; ga = [63.929, 63.599, 63.565, 63.823]; rd = [6.030, 6.260, 6.550, 6.710]
for T, a, b, r in zip((6, 12, 20, 25), gi, ga, rd):
    g = lambda ph: (a + b*np.abs(np.cos(2*ph))**12)*1e12
    rho = 1/C.sigma_zz(VZ, PH, dt, W, g); rho0 = 1/C.sigma_zz(VZ0, PH0, dt0, W, g)
    print(f"T={T:>2}: model rho_zz(45T, theta 0) = {rho*1e5:.3f} e-5 Ohm m (zero field {rho0*1e5:.3f}); data {r:.3f}; ratio data/model {r/(rho*1e5):.4f}")
