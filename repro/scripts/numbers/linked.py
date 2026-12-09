"""Section VII: the two-sector model on the ADMR-compatible bath (ell = 1, xi_L = 0.7a, delta = 0).

Bath: the correlated random Yukawa coupling at G^2 = 3, 6, 9, 18, 36 t^2 (saddles from qcp_driver.py, unchanged).
Glue: a static d-wave attraction -V f_k f_k' (f = cos kx - cos ky) added to the gap kernel; V = 3J/8 (large-N bond singlet), t = 160 meV.
Inputs: data/glue/twosector/ts_xi07_G*.jsonl (lambda_d at V = 0.2, 0.3, 0.4, 0.5, 0.7 t on each saddle, from twosector.py)
        data/glue/twosector/q_xi07_G*.jsonl  (transport rate a(T) = hbar/(tau k_B T), Q and antinode/node on the same saddles, from q_xi.py)
Tc: lambda_d = 1, same rule as the rest of the paper. lambda_d(V) between grid values is interpolated linearly in V; outside
0.2-0.7 t nothing is extrapolated (nan). A1: linear fit of a(T) over T = 0.005-0.014 t (9-26 K), intercept.
LSCO's A1 = 5.4 (Nd-LSCO units, as in the Q paper) is reached by interpolating in ln A1.
Link: V(G^2) = V_L (G^2/G^2_L)^a, with V_L fixed by Tc = 11 K at LSCO's A1."""
import json, os, numpy as np
ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
O = os.path.join(ROOT, 'data', 'glue', 'twosector'); K = 20.2/0.0109; TMEV = 160.0
def tc(Ts, lam):
    x = np.log(1/np.array(Ts)); lam = np.array(lam)
    if not np.all(np.isfinite(lam)): return np.nan, False
    if lam.max() >= 1:
        i = int(np.argmax(lam >= 1))
        if i == 0: return np.nan, True
        return float(np.exp(-(x[i-1] + (1-lam[i-1])*(x[i]-x[i-1])/(lam[i]-lam[i-1])))), False
    if lam.max() < 0.05 or len(Ts) < 4: return np.nan, False
    c = np.polyfit(x[-4:], lam[-4:], 2); ro = np.roots([c[0], c[1], c[2]-1]); ro = ro[np.isreal(ro)].real; ro = ro[ro > x[-1]]
    return (float(np.exp(-ro.min())) if len(ro) else np.nan), True
G = [3, 6, 9, 18, 36]; Vg = [0.2, 0.3, 0.4, 0.5, 0.7]
A1, Q13, AN, lam = {}, {}, {}, {}
for g in G:
    R = sorted([json.loads(l) for l in open(f'{O}/q_xi07_G{g}.jsonl')], key=lambda r: r['T'])
    A1[g] = float(np.polyfit([r['T'] for r in R], [r['a'] for r in R], 1)[1])
    r13 = [r for r in R if abs(r['T'] - 0.007) < 1e-9][0]; Q13[g] = r13['Q_once']; AN[g] = r13['an_rand']
    S = sorted([json.loads(l) for l in open(f'{O}/ts_xi07_G{g}.jsonl')], key=lambda r: -r['T'])
    lam[g] = (np.array([r['T'] for r in S]), np.array([[r[f'lam_V{v:g}'] for v in Vg] for r in S]))
def TcK(g, V):
    Ts, L = lam[g]
    if not (Vg[0] - 1e-12 <= V <= Vg[-1] + 1e-12): return np.nan, False
    t, ex = tc(Ts, [np.interp(V, Vg, row) for row in L]); return t*K, ex
print("bath: ell = 1, xi_L = 0.7a, delta = 0 (Nd-LSCO band, n = 0.80)")
V11 = {}
for g in G:
    tcs = [TcK(g, v)[0] for v in Vg]; ok = [i for i, t in enumerate(tcs) if t == t]
    V11[g] = float(np.interp(11, [tcs[i] for i in ok], [Vg[i] for i in ok]))
    print(f"  G2={g:3d}: A1={A1[g]:5.2f}  Q(13K)={Q13[g]:5.2f}  AN/N={AN[g]:.2f} | Tc(K) at V/t = " + "  ".join(f"{v}:{t:.1f}" for v, t in zip(Vg, tcs))
          + f" | V for 11 K = {V11[g]:.3f} t (J = {8*V11[g]/3*TMEV:.0f} meV)")
lA = np.log([A1[g] for g in G])
def at(x, ys): return float(np.interp(np.log(x), lA, ys))
G2L = float(np.exp(at(5.4, np.log(G)))); VL = at(5.4, [V11[g] for g in G])
print(f"\nLSCO point (A1 = 5.4): G2 = {G2L:.2f} t^2; Tc = 11 K needs V = {VL:.3f} t, J = {8*VL/3*TMEV:.0f} meV")
out = dict(A1=A1, Q13=Q13, AN=AN, V11=V11, G2L=G2L, VL=VL, links={}, J={})
print("\nTc(A1) with the glue linked to the bath coupling, V = V_L (G2/G2_L)^a:")
for a in [0, 0.5, 0.75, 1.0]:
    T = [TcK(g, VL*(g/G2L)**a)[0] for g in G]
    lp = [(np.log(T[i+1]) - np.log(T[i]))/(lA[i+1] - lA[i]) for i in range(len(G)-1)]
    out['links'][a] = dict(A1=[A1[g] for g in G], Tc=T)
    print(f"  a = {a:<4}: " + "  ".join(f"A1={A1[g]:.1f}: {t:.1f} K" for g, t in zip(G, T)) + " | local p: " + " ".join(f"{p:.2f}" for p in lp if p == p))
print("\nTc at LSCO's A1 for a fixed exchange J (V = 3J/8):")
for J in [100, 106, 110, 120, 130, 140, 143]:
    V = 3*J/8/TMEV; T = [TcK(g, V)[0] for g in G]
    out['J'][J] = float(np.exp(at(5.4, np.log(T))))
    print(f"  J = {J} meV (V = {V:.3f} t): Tc = {out['J'][J]:.1f} K   [Tc(A1): " + " ".join(f"{A1[g]:.1f}:{t:.1f}" for g, t in zip(G, T)) + "]")
Js = np.linspace(60, 300, 49); curve = []
for J in Js:
    V = 3*J/8/TMEV; T = [TcK(g, V)[0] for g in G]; curve.append(float(np.exp(at(5.4, np.log(T)))) if all(t == t for t in T[1:3]) else np.nan)
out['curve'] = dict(J=Js.tolist(), Tc=curve)
json.dump(out, open(os.path.join(ROOT, 'outputs', 'linked.json'), 'w'), default=float, indent=0)
# --- the same glue on the bath detuned to delta = 0.02, where Q(13 K) = 10.0 matches the measured 9.6 +- 1.4
print("\nbath at delta = 0.02 (G2 = 12, A1 = 5.93): lambda_d at V = 0.25, 0.5 t interpolated linearly in V")
Dd = {}
for l in open(os.path.join(O, 'det_l1x0.7.jsonl')):
    try: r = json.loads(l)
    except ValueError: continue
    if abs(r['d0'] - 0.02) < 1e-9: Dd[r['T']] = r
Ts = sorted(Dd, reverse=True)
def Tc_d(V):
    w = (V - 0.25)/0.25; t, ex = tc(Ts, [(1-w)*Dd[T]['lam_V0.25'] + w*Dd[T]['lam_V0.5'] for T in Ts]); return t*K
lo, hi = 0.25, 0.5
for _ in range(60):
    mid = 0.5*(lo + hi); lo, hi = (mid, hi) if Tc_d(mid) < 11 else (lo, mid)
print(f"  Tc(V = 0.25 t) = {Tc_d(0.25):.1f} K, Tc(V = 0.5 t) = {Tc_d(0.5):.1f} K; Tc = 11 K at V = {lo:.3f} t, J = {8*lo/3*TMEV:.0f} meV")
print(f"  LSCO's J = 130 meV (V = {3*130/8/TMEV:.3f} t): Tc = {Tc_d(3*130/8/TMEV):.1f} K")
# --- sensitivity to LSCO's transport slope: the Q paper gives alpha = 4.1-4.7 (optical, inelastic), 5.0 (optical, total)
#     and 5.5-5.7 (resistivity slope); A1 = 5.4 is used as the reference point above
print("\nsensitivity to LSCO's A1 (Q paper v15: 4.1-4.7 inelastic optical, 5.0 optical, 5.5-5.7 resistivity slope):")
for a1 in (4.1, 4.7, 5.0, 5.4, 5.7):
    V = at(a1, [V11[g] for g in G]); T130 = float(np.exp(at(a1, np.log([TcK(g, 3*130/8/TMEV)[0] for g in G]))))
    print(f"  A1 = {a1}: Tc = 11 K needs J = {8*V/3*TMEV:.0f} meV; J = 130 meV gives Tc = {T130:.1f} K")
