"""Chambers (Boltzmann, relaxation-time) rho_zz(theta, phi) for the Nd-LSCO p = 0.24 ADMR band of Grissonnanche et al.,
Nature 595, 667 (2021): t = 160 meV, t' = -0.1364 t, t'' = 0.0682 t, t_z = 0.0651 t, mu = -0.8243 t, B = 45 T,
eps_z = -2 t_z cos(kx a/2) cos(ky a/2) cos(kz c/2) (cos kx a - cos ky a)^2,  a = 3.75 A, c = 13.2 A.
Orbits do not depend on the scattering rate, so they are traced once per field direction and stored; sigma_zz for any
rate Gamma(phi) is then a sum over the stored orbits (phi = in-plane azimuth of k about Gamma).
sigma_zz = e^2/(4 pi^3) sum_FS dS/(hbar |v|) v_z(0) int_0^inf dt v_z(-t) exp(-int_0^t Gamma(-t') dt')."""
import numpy as np
hbar = 1.054571817e-34; e = 1.602176634e-19
a, c = 3.75e-10, 13.2e-10; t = 0.160*e
tp, tpp, tz, mu = -0.1364, 0.0682, 0.0651, -0.8243
def eps(X, Y, Z):            # X = kx a, Y = ky a, Z = kz c/2 ; in units of t
    d = np.cos(X) - np.cos(Y)
    return (-2*(np.cos(X)+np.cos(Y)) - 4*tp*np.cos(X)*np.cos(Y) - 2*tpp*(np.cos(2*X)+np.cos(2*Y))
            - 2*tz*np.cos(X/2)*np.cos(Y/2)*np.cos(Z)*d**2 - mu)
def vel(X, Y, Z):            # physical velocity (m/s)
    d = np.cos(X) - np.cos(Y); cz = np.cos(Z); cx2, cy2 = np.cos(X/2), np.cos(Y/2)
    dX = (2*np.sin(X) + 4*tp*np.sin(X)*np.cos(Y) + 4*tpp*np.sin(2*X)
          - 2*tz*cz*(-0.5*np.sin(X/2)*cy2*d**2 + cx2*cy2*2*d*np.sin(X)))
    dY = (2*np.sin(Y) + 4*tp*np.cos(X)*np.sin(Y) + 4*tpp*np.sin(2*Y)
          - 2*tz*cz*(-0.5*cx2*np.sin(Y/2)*d**2 - cx2*cy2*2*d*np.sin(Y)))
    dZ = 2*tz*np.sin(Z)*cx2*cy2*d**2
    return t*a*dX/hbar, t*a*dY/hbar, t*(c/2)*dZ/hbar
def fermi_surface(nphi=120, nz=16):
    """points on the electron-like FS (closed about Gamma) at nz kz slices; weights dS/|v| (physical units)"""
    phis = (np.arange(nphi)+0.5)/nphi*2*np.pi; Zs = (np.arange(nz)+0.5)/nz*2*np.pi - np.pi
    P, Zg = np.meshgrid(phis, Zs, indexing="ij"); cp, sp = np.cos(P), np.sin(P)
    lo = np.zeros_like(P); hi = np.pi/np.maximum(np.abs(cp), np.abs(sp))
    for _ in range(60):
        m = 0.5*(lo+hi); f = eps(m*cp, m*sp, Zg); lo = np.where(f < 0, m, lo); hi = np.where(f < 0, hi, m)
    R = 0.5*(lo+hi); X, Y = R*cp, R*sp
    # area element: dS = |dk_par x dk_z|; parametrize by (phi, Z): k = (R cos phi/a, R sin phi/a, Z 2/c)
    dphi = 2*np.pi/nphi; dZ = 2*np.pi/nz
    h = 1e-5
    def Rof(p, z):
        lo = np.zeros_like(p); hi = np.pi/np.maximum(np.abs(np.cos(p)), np.abs(np.sin(p)))
        for _ in range(60):
            m = 0.5*(lo+hi); f = eps(m*np.cos(p), m*np.sin(p), z); lo = np.where(f < 0, m, lo); hi = np.where(f < 0, hi, m)
        return 0.5*(lo+hi)
    Rp = (Rof(P+h, Zg) - Rof(P-h, Zg))/(2*h); Rz = (Rof(P, Zg+h) - Rof(P, Zg-h))/(2*h)
    tphi = np.stack([(Rp*cp - R*sp)/a, (Rp*sp + R*cp)/a, 0*P], -1)
    tzz = np.stack([Rz*cp/a, Rz*sp/a, 2/c*np.ones_like(P)], -1)
    dS = np.linalg.norm(np.cross(tphi, tzz), axis=-1)*dphi*dZ
    vx, vy, vz = vel(X, Y, Zg); vv = np.sqrt(vx**2+vy**2+vz**2)
    return X.ravel(), Y.ravel(), Zg.ravel(), (dS/vv).ravel()/hbar
def orbits(X, Y, Z, theta, phi, B=45.0, tmax=1.2e-12, nt=600):
    """trace k(-t) backwards in time for field at polar theta, azimuth phi (degrees). returns vz(t) and in-plane phi_k(t)."""
    th, ph = np.radians(theta), np.radians(phi)
    Bv = B*np.array([np.sin(th)*np.cos(ph), np.sin(th)*np.sin(ph), np.cos(th)])
    dt = tmax/nt
    def rhs(X, Y, Z):              # d/dt of (X, Y, Z) for k(-t): +e/hbar v x B (sign flipped for backward time)
        vx, vy, vz = vel(X, Y, Z)
        fx = vy*Bv[2] - vz*Bv[1]; fy = vz*Bv[0] - vx*Bv[2]; fz = vx*Bv[1] - vy*Bv[0]
        s = e/hbar
        return s*fx*a, s*fy*a, s*fz*c/2
    VZ = np.empty((nt+1, X.size), np.float32); PH = np.empty((nt+1, X.size), np.float32)
    x, y, z = X.copy(), Y.copy(), Z.copy()
    for n in range(nt+1):
        VZ[n] = vel(x, y, z)[2]; PH[n] = np.arctan2(y, x)
        if n == nt: break
        k1 = rhs(x, y, z); k2 = rhs(x+0.5*dt*k1[0], y+0.5*dt*k1[1], z+0.5*dt*k1[2])
        k3 = rhs(x+0.5*dt*k2[0], y+0.5*dt*k2[1], z+0.5*dt*k2[2]); k4 = rhs(x+dt*k3[0], y+dt*k3[1], z+dt*k3[2])
        x = x + dt/6*(k1[0]+2*k2[0]+2*k3[0]+k4[0]); y = y + dt/6*(k1[1]+2*k2[1]+2*k3[1]+k4[1]); z = z + dt/6*(k1[2]+2*k2[2]+2*k3[2]+k4[2])
    return VZ, PH, dt
def sigma_zz(VZ, PH, dt, W, gamma_of_phi):
    G = gamma_of_phi(PH.astype(np.float64))                 # (nt+1, npts), in s^-1
    I = np.concatenate([np.zeros((1, G.shape[1])), np.cumsum(0.5*(G[1:]+G[:-1])*dt, axis=0)])
    integ = VZ*np.exp(-I)
    tint = dt*(integ.sum(0) - 0.5*(integ[0]+integ[-1]))
    return e**2/(4*np.pi**3)*np.sum(W*VZ[0]*tint)
