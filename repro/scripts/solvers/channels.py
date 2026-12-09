"""Leading linearized-gap eigenvalues in the A1g (s, extended s), B1g (d_x2-y2) and B2g (d_xy) channels on a phase-diagram saddle.
Re-solves the logged point (repro/runs/qcp/<set>/qcp.jsonl) at its final boson mass with the solver of qcp_driver.py, then runs
the same kernel as gap_d with a different symmetry projector (singlet, even frequency). Start vectors: cos kx + cos ky (A1g),
cos kx - cos ky (B1g), sin kx sin ky (B2g). An Arnoldi run returns the largest-real-part eigenvalue in that symmetry sector.
usage: python3 -I channels.py RUNS_DIR --set l1x1 --ell 1 --xi 1 --d0 0 --T 0.005"""
import sys, os, json, time, argparse, numpy as np
ap = argparse.ArgumentParser(); ap.add_argument("runs"); ap.add_argument("--set"); ap.add_argument("--ell", type=float); ap.add_argument("--xi", type=float)
ap.add_argument("--d0", type=float); ap.add_argument("--T", type=float)
c = ap.parse_args()
rec = [json.loads(l) for l in open(os.path.join(c.runs, "qcp", c.set, "qcp.jsonl"))]
rec = [r for r in rec if abs(r["d0"]-c.d0) < 1e-9 and abs(r["T"]-c.T) < 1e-9 and not r["ordered"]][-1]
src = open(os.path.join(c.runs, "qcp_driver.py")).read().split("LAD = ")[0]
src = src.replace("a = ap.parse_args()", f"a = ap.parse_args(['--ell', '{c.ell}', '--xi', '{c.xi}'])")
sys.argv = [sys.argv[0]]; exec(src)
g2, g2p = (1-c.ell)*12.0, c.ell*12.0; cl = g2p*fr(c.xi); setM(rec["M2"])
st = normal(c.T, g2, cl, None, -1.0); cr = g2 + cl
N, T = st["N"], st["T"]; G2 = np.abs(st["G"])**2; Dr = st["Dr"]
mi = (-np.arange(Nk)) % Nk                                     # k -> -k index map
def Rx(P): return P[mi, :, :]                                  # kx -> -kx
def Ry(P): return P[:, mi, :]
def Tr(P): return P.transpose(1, 0, 2)                          # kx <-> ky
def even_w(P): return 0.5*(P + P[:, :, ::-1])
PROJ = {"A1g": lambda P: (lambda Q: 0.5*(Q + Tr(Q)))(0.25*(P + Rx(P) + Ry(P) + Rx(Ry(P)))),
        "B1g": lambda P: (lambda Q: 0.5*(Q - Tr(Q)))(0.25*(P + Rx(P) + Ry(P) + Rx(Ry(P)))),
        "B2g": lambda P: (lambda Q: 0.5*(Q + Tr(Q)))(0.25*(P - Rx(P) - Ry(P) + Rx(Ry(P))))}
FORM = {"A1g": np.cos(m.kx) + np.cos(m.ky), "B1g": np.cos(m.kx) - np.cos(m.ky), "B2g": np.sin(m.kx)*np.sin(m.ky)}
out = dict(set=c.set, d0=c.d0, T=c.T, lam_d_log=rec["lam_d"])
for ch, pj in PROJ.items():
    proj = lambda P, pj=pj: pj(even_w(P))
    def A(v, proj=proj):
        P = proj(v.reshape(Nk, Nk, 2*N)); Fr = np.fft.ifft2(G2*P, axes=(0, 1))
        cc = fftconvolve(Dr, Fr, mode="full", axes=2)[:, :, 2*N-1:4*N-1]
        return proj(-T*np.fft.fft2(cr[:, :, None]*cc, axes=(0, 1))).ravel()
    n = Nk*Nk*2*N; v0 = (np.broadcast_to(FORM[ch][:, :, None], (Nk, Nk, 2*N))/(1+st["w"][None, None, :]**2)).ravel().astype(complex)
    vals = eigs(LinearOperator((n, n), matvec=A, dtype=complex), k=2, which="LR", v0=v0, tol=1e-6, maxiter=500, ncv=10, return_eigenvectors=False)
    out[ch] = float(np.max(vals.real))
print(json.dumps(out), flush=True)
