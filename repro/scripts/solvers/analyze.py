"""Tc overview across every correlated-YSYK saddle, with Q (and the ADMR anisotropy) as the benchmark.
Inputs: q_saddles.jsonl (q_xi.py on every saddle: a, an_rand, Q_once, lam_d, ...), lambda_d ladders from the npz files
(and qcp/*/qcp.jsonl for the detuning families, which carry the 'ordered' flag and T = 0.02, 0.04).
Tc: lambda_d = 1, interpolated in ln T or extrapolated with a quadratic in ln(1/T) over the lowest 4 T (identical to the
PRB scripts phase_diagram.py / qcp_phase.py). Kelvin: Tc0 = 0.0109 t = 20.2 K (t = 160 meV, ADMR band).
A1: Gamma_tr(T) = a(T) T fitted as A1 T + A2 T^2 over the saddle temperatures <= 0.014 t (9-26 K), in units of k_B/hbar
(the model is clean, no rho0). Benchmarks: Q = 9.4-9.8 +- 1.4 -> [8.0, 11.2]; ADMR random-part antinode/node
1.32 +- 0.23 -> [1.09, 1.55]; Tc = 11 K."""
import json, glob, os, re, sys, numpy as np
R = os.environ.get('SADDLES', os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'saddles'))  # folder of the .npz saddles (not in the repository)
O = os.path.dirname(os.path.abspath(__file__))
K = 20.2 / 0.0109
def meta(path):
    top = path.split('/')[0]
    G2 = 6.0 if top == 'g6' else 12.0; n = 0.9 if top == 'n90' else 0.8
    r0 = {'r1p8': 1.8, 'r0p9': 0.9, 'r0p15': 0.15}.get(path.split('/')[1], 0.45) if top == 'r0scan' else 0.45
    fam = path.split('/')[1] if top == 'qcp' else None
    m = re.search(r'd(-?[0-9.]+)_T', os.path.basename(path)); d0 = float(m.group(1)) if m else 0.0
    T = float(re.search(r'_T([0-9.]+)_R', path).group(1))
    return G2, n, r0, fam, d0, T
def tc(Ts, lam):                                    # PRB method; Ts descending
    x = np.log(1/np.array(Ts)); lam = np.array(lam)
    if lam.max() >= 1:
        i = int(np.argmax(lam >= 1))
        if i == 0: return Ts[0], False
        return float(np.exp(-(x[i-1] + (1-lam[i-1])*(x[i]-x[i-1])/(lam[i]-lam[i-1])))), False
    if lam.max() < 0.05 or len(Ts) < 4: return np.nan, False
    c = np.polyfit(x[-4:], lam[-4:], 2); ro = np.roots([c[0], c[1], c[2]-1]); ro = ro[np.isreal(ro)].real; ro = ro[ro > x[-1]]
    return (float(np.exp(-ro.min())) if len(ro) else np.nan), True
# --- per-saddle Q results
Qr = {}
for l in open(os.path.join(O, 'q_saddles.jsonl')):
    r = json.loads(l); Qr[r['file']] = r
# --- lambda_d ladders
lad = {}
for p in open(os.path.join(O, 'saddles.txt')).read().split():
    G2, n, r0, fam, d0, T = meta(p); d = np.load(os.path.join(R, p))
    ell, xi = round(float(d['ell']), 3), round(float(d['xi']), 3)
    key = (G2, n, r0, ell, xi, d0)
    lad.setdefault(key, {})[T] = dict(lam=float(d['lam_d']), file=p, ordered=False)
for f in glob.glob(os.path.join(R, 'qcp/*/qcp.jsonl')):
    for l in open(f):
        r = json.loads(l); key = (12.0, 0.8, 0.45, round(r['ell'], 3), round(r['xi'], 3), r['d0'])
        e = lad.setdefault(key, {}).setdefault(r['T'], dict(lam=r.get('lam_d', np.nan), file=None)); e['ordered'] = r['ordered']; e['lam'] = r.get('lam_d', e['lam'])
rows = []
for key, L in sorted(lad.items()):
    if any(v['ordered'] for v in L.values()): continue          # ordered side: no strange metal
    Ts = sorted(L, reverse=True); t, ex = tc(Ts, [L[T]['lam'] for T in Ts])
    q = {T: Qr.get(L[T]['file']) for T in Ts if L[T]['file'] and Qr.get(L[T]['file'])}
    Tf = sorted(T for T in q if T <= 0.0141)
    A1 = A2 = np.nan
    if len(Tf) >= 2:
        X = np.array(Tf); G = np.array([q[T]['a'] * T for T in Tf])
        if len(Tf) >= 3: A1, A2 = np.linalg.lstsq(np.c_[X, X**2], G, rcond=None)[0]
        else: A1 = q[Tf[0]]['a']
    g = lambda T, k: (q[T][k] if T in q else np.nan)
    rows.append(dict(G2=key[0], n=key[1], r0=key[2], ell=key[3], xi=key[4], d0=key[5], Tc_K=t*K if t == t else np.nan, extrap=ex,
                     A1=float(A1), A2=float(A2), a007=g(0.007, 'a'), Q005=g(0.005, 'Q_once'), Q007=g(0.007, 'Q_once'), Q01=g(0.01, 'Q_once'),
                     an007=g(0.007, 'an_rand'), slog007=g(0.007, 's_log'), nT=len(q)))
json.dump(rows, open(os.path.join(O, 'configs.json'), 'w'), indent=0, default=float)
print(f"{len(Qr)} saddles with Q; {len(rows)} configurations (non-ordered)")
hdr = f"{'G2':>3} {'n':>4} {'r0':>4} {'ell':>5} {'xi':>5} {'d0':>5} | {'Tc(K)':>6} {'A1':>6} {'Q(13K)':>6} {'Q(9K)':>6} {'an':>5} {'s_log':>5}"
print(hdr)
for r in rows:
    print(f"{r['G2']:3.0f} {r['n']:4.2f} {r['r0']:4.2f} {r['ell']:5.2f} {r['xi']:5.2f} {r['d0']:5.2f} | {r['Tc_K']:6.1f}{'x' if r['extrap'] else ' '}{r['A1']:6.2f} {r['Q007']:6.2f} {r['Q005']:6.2f} {r['an007']:5.2f} {r['slog007']:5.2f}")
# --- benchmark: Q and ADMR
print("\nConfigurations passing Q (13 K) in [8.0, 11.2]:")
P = [r for r in rows if 8.0 <= (r['Q007'] if r['Q007'] == r['Q007'] else -1) <= 11.2]
for r in P: print(f"  G2={r['G2']:.0f} n={r['n']} r0={r['r0']} ell={r['ell']} xi={r['xi']} d0={r['d0']}: Tc={r['Tc_K']:.1f}{'x' if r['extrap'] else ''} K, an={r['an007']:.2f}, A1={r['A1']:.2f}")
PA = [r for r in P if 1.09 <= (r['an007'] if r['an007'] == r['an007'] else -1) <= 1.55]
print(f"\n... and ADMR an in [1.09, 1.55]: {len(PA)}; Tc range {min([r['Tc_K'] for r in PA], default=np.nan):.1f}-{max([r['Tc_K'] for r in PA], default=np.nan):.1f} K")
for r in PA: print(f"  G2={r['G2']:.0f} n={r['n']} r0={r['r0']} ell={r['ell']} xi={r['xi']} d0={r['d0']}: Tc={r['Tc_K']:.1f}{'x' if r['extrap'] else ''} K, Q={r['Q007']:.2f}, an={r['an007']:.2f}")
# --- Yuan test: Tc vs A1 along the detuning ("doping") families
print("\nTc vs A1 along the detuning families (d0 >= 0), fit Tc ~ A1^p:")
yuan = {}
for fam, (ell, xi) in {'l0x0': (0, 0), 'l0.5x0.7': (0.5, 0.7), 'l1x0.7': (1, 0.7), 'l1x1': (1, 1)}.items():
    F = sorted([r for r in rows if r['G2'] == 12 and r['n'] == 0.8 and r['r0'] == 0.45 and r['ell'] == ell and r['xi'] == xi and r['d0'] >= 0
                and r['Tc_K'] == r['Tc_K'] and r['Tc_K'] > 0 and r['A1'] == r['A1'] and r['A1'] > 0], key=lambda r: r['d0'])
    if len(F) < 3: print(f"  {fam}: {len(F)} points, skipped"); continue
    x = np.log([r['A1'] for r in F]); y = np.log([r['Tc_K'] for r in F])
    c, cov = np.polyfit(x, y, 1, cov=True); ni = [r for r in F if not r['extrap']]
    pn = np.polyfit(np.log([r['A1'] for r in ni]), np.log([r['Tc_K'] for r in ni]), 1)[0] if len(ni) >= 3 else np.nan
    yuan[fam] = dict(p=float(c[0]), dp=float(np.sqrt(cov[0, 0])), p_nonextrap=float(pn), n=len(F),
                     pts=[(r['d0'], r['A1'], r['Tc_K'], r['extrap'], r['Q007']) for r in F])
    print(f"  {fam}: p = {c[0]:.2f} +- {np.sqrt(cov[0,0]):.2f} over {len(F)} detunings (non-extrapolated Tc only: p = {pn:.2f}, {len(ni)} pts)")
    for d0, A1, T, ex, Q in yuan[fam]['pts']: print(f"      d0={d0:5.2f}  A1={A1:6.2f}  Tc={T:6.2f}{'x' if ex else ' '}K  Q(13K)={Q:.2f}")
json.dump(yuan, open(os.path.join(O, 'yuan.json'), 'w'), indent=1, default=float)
