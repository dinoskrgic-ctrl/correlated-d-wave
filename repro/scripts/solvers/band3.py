"""Emery three-band model (hole language): Cu d at (0,0), O_x at (1/2,0), O_y at (0,1/2). Periodic gauge.
H_dx = t_pd (1 - e^{-i kx}), H_dy = -t_pd (1 - e^{-i ky}), H_xy = t_pp (1 - e^{i kx})(1 - e^{-i ky}); eps_d = 0, eps_p = Delta.
Signs follow the usual phase convention for d_{x2-y2} and p_sigma orbitals (the lowest hole band is the Zhang-Rice-like
antibonding band of d_{x2-y2} character). Energies in units of t_pd."""
import numpy as np
def H3(kx, ky, tpd=1.0, tpp=0.5, Dl=2.5):
    z = np.zeros(np.broadcast(kx, ky).shape, complex)
    hdx = tpd*(1 - np.exp(-1j*kx)); hdy = -tpd*(1 - np.exp(-1j*ky)); hxy = tpp*(1 - np.exp(1j*kx))*(1 - np.exp(-1j*ky))
    H = np.empty(z.shape + (3, 3), complex)
    H[..., 0, 0] = 0; H[..., 1, 1] = Dl; H[..., 2, 2] = Dl
    H[..., 0, 1] = hdx; H[..., 1, 0] = np.conj(hdx); H[..., 0, 2] = hdy; H[..., 2, 0] = np.conj(hdy)
    H[..., 1, 2] = hxy; H[..., 2, 1] = np.conj(hxy)
    return H
if __name__ == "__main__":
    import sys
    tpp, Dl = (float(sys.argv[1]), float(sys.argv[2])) if len(sys.argv) > 2 else (0.5, 2.5)
    Nk = 128; k = 2*np.pi*np.arange(Nk)/Nk; KX, KY = np.meshgrid(k, k, indexing="ij")
    E, U = np.linalg.eigh(H3(KX, KY, 1.0, tpp, Dl)); E0 = E[..., 0]
    W = E0.max() - E0.min(); teff = W/8
    print(f"t_pp={tpp}, Delta={Dl}: lowest band width {W:.3f} t_pd -> t_eff = {teff:.3f} t_pd;  E(0,0)={E0[0,0]:.3f}, E(pi,0)={E0[Nk//2,0]:.3f}, E(pi,pi)={E0[Nk//2,Nk//2]:.3f}")
    for p in (0.15, 0.20, 0.24, 0.30):
        mu = np.sort(E0.ravel())[int((1+p)/2*E0.size)]          # 1+p holes per cell, two spins -> (1+p)/2 per spin in the lowest band
        fs = np.abs(E0 - mu) < 0.02*W; w = np.abs(U[..., :, 0])**2
        Ox, Oy, Cu = (w[..., 1][fs].mean(), w[..., 2][fs].mean(), w[..., 0][fs].mean())
        u = (w[..., 1] - w[..., 2])/(w[..., 1] + w[..., 2]); u2 = (u[fs]**2).mean()
        print(f"  p={p}: mu={mu:.3f} (vHs E(pi,0)={E0[Nk//2,0]:.3f} -> FS {'hole' if mu < E0[Nk//2,0] else 'electron'}-like around (pi,pi)/(0,0)); FS Cu {Cu:.2f}, O_x+O_y {Ox+Oy:.2f}; <u^2>_FS (O_x/O_y polarization) = {u2:.2f}")
