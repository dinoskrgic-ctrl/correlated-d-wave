"""Robustness of a phase-diagram saddle: re-solve one (ell, xi, d0, T) point at the logged final boson mass from scratch,
from two very different starting self-energies (zero; strongly damped -i*1.5*sgn(w)), optionally with tighter tolerance,
another lattice size or Matsubara cutoff, and compare Z, lam_d with the logged values (qcp/<set>/qcp.jsonl).
Uses the solver functions of qcp_driver.py unchanged (copied by exec, with Nk/wmax as parameters).
usage: python3 -I check_saddle.py RUNS_DIR --set l1x1 --ell 1 --xi 1 --d0 0 --T 0.01 [--Nk 64 --wmax 12 --tol 2e-5 --start zero|damped]"""
import sys, os, json, time, argparse, numpy as np
ap = argparse.ArgumentParser(); ap.add_argument("runs"); ap.add_argument("--set"); ap.add_argument("--ell", type=float); ap.add_argument("--xi", type=float)
ap.add_argument("--d0", type=float); ap.add_argument("--T", type=float); ap.add_argument("--Nk", type=int, default=64); ap.add_argument("--wmax", type=float, default=12.0)
ap.add_argument("--tol", type=float, default=2e-5); ap.add_argument("--start", default="zero"); ap.add_argument("--itmax", type=int, default=1500)
c = ap.parse_args()
rec = [json.loads(l) for l in open(os.path.join(c.runs, "qcp", c.set, "qcp.jsonl"))]
rec = [r for r in rec if abs(r["d0"]-c.d0) < 1e-9 and abs(r["T"]-c.T) < 1e-9 and not r["ordered"]][-1]
src = open(os.path.join(c.runs, "qcp_driver.py")).read().split("LAD = ")[0]
src = src.replace("a = ap.parse_args()", f"a = ap.parse_args(['--ell', '{c.ell}', '--xi', '{c.xi}'])").replace("Nk=64", f"Nk={c.Nk}").replace("wmax=12.0", f"wmax={c.wmax}").replace("[32, 32", "[Nk//2, Nk//2")
sys.argv = [sys.argv[0]]; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); exec(src)
g2, g2p = (1-c.ell)*12.0, c.ell*12.0; cl = g2p*fr(c.xi); setM(rec["M2"])
N, w, Om = m.freqs(c.T)
S0 = None if c.start == "zero" else np.broadcast_to(-1j*1.5*np.sign(w)[None, None, :], (Nk, Nk, len(w))).copy()
t0 = time.time(); st = normal(c.T, g2, cl, S0, -1.0, tol=c.tol, itmax=c.itmax)
o = obs(st); ld = gap_d(st, g2 + cl) if (g2 > 0 or c.xi > 0) else 0.0; gam = gamQ(st)
out = dict(set=c.set, d0=c.d0, T=c.T, Nk=c.Nk, wmax=c.wmax, tol=c.tol, start=c.start, iters=int(st["it"])+1, err=float(st["err"]), converged=bool(st["err"] < c.tol),
           Z=o["Z"], Z_log=rec["Z"], lam_d=ld, lam_d_log=rec["lam_d"], M2_lock_now=float(c.d0 + 0.45*gam*c.T), M2_used=rec["M2"], sec=round(time.time()-t0))
print(json.dumps(out), flush=True)
