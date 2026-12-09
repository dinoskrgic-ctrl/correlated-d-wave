# Copied unchanged from the analysis folder except for the input/output paths.
"""Option 1: coupling-strength scan at the critical point (ell = 1, xi = 0, O_x/O_y kernel). Tc(c) vs A1 and lambda; Q check."""
import json, glob, os, numpy as np
ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))); O = os.path.join(ROOT, 'data', 'glue', 'gscan'); K = 20.2/0.0109
def tc(Ts, lam):
    x = np.log(1/np.array(Ts)); lam = np.array(lam)
    if lam.max() >= 1:
        i = int(np.argmax(lam >= 1))
        if i == 0: return np.nan, True                                  # above the ladder (> 74 K): flag
        return float(np.exp(-(x[i-1] + (1-lam[i-1])*(x[i]-x[i-1])/(lam[i]-lam[i-1])))), False
    if lam.max() < 0.05 or len(Ts) < 4: return np.nan, False
    c = np.polyfit(x[-4:], lam[-4:], 2); ro = np.roots([c[0], c[1], c[2]-1]); ro = ro[np.isreal(ro)].real; ro = ro[ro > x[-1]]
    return (float(np.exp(-ro.min())) if len(ro) else np.nan), True
lad = {}
for f in glob.glob(f'{O}/scan_*.jsonl') + [f'{O}/check_G12.jsonl']:
    for l in open(f):
        try: r = json.loads(l)
        except ValueError: continue
        lad.setdefault(r['G2'], {})[r['T']] = r['lam_d_c1']
Qr = {}
for l in open(f'{O}/q_gscan.jsonl'):
    r = json.loads(l); G = float(os.path.basename(r['file']).split('_')[0][1:]); Qr.setdefault(G, {})[r['T']] = r
cs = [0.4, 0.5, 0.574, 0.7, 1.0]; rows = []
for G in sorted(lad):
    Ts = sorted(lad[G], reverse=True); q = Qr.get(G, {})
    Tf = sorted(T for T in q if T <= 0.0141); A1 = np.nan
    if len(Tf) >= 3:
        X = np.array(Tf); Gm = np.array([q[T]['a']*T for T in Tf]); A1 = float(np.linalg.lstsq(np.c_[X, X**2], Gm, rcond=None)[0][0])
    r7 = q.get(0.007, {})
    row = dict(G2=G, A1=A1, a13=r7.get('a', np.nan), lam=r7.get('lam_leak', np.nan), Q13=r7.get('Q_once', np.nan), Tc={})
    for c in cs: t, ex = tc(Ts, [c*lad[G][T] for T in Ts]); row['Tc'][c] = (t*K if t == t else np.nan, ex)
    rows.append(row)
print("G2    lambda   A1     Q(13K) |  Tc (K) at c = " + "  ".join(f"{c:g}" for c in cs))
for r in rows:
    print(f"{r['G2']:4g}  {r['lam']:6.2f}  {r['A1']:6.2f}  {r['Q13']:6.2f} | " + "  ".join(f"{r['Tc'][c][0]:6.1f}{'x' if r['Tc'][c][1] else ' '}" for c in cs))
print("\nFits along the coupling scan (directly solved Tc, 9-74 K, only):")
fits = {}
for c in cs:
    P = [r for r in rows if r['Tc'][c][0] == r['Tc'][c][0] and not r['Tc'][c][1] and r['A1'] == r['A1']]
    if len(P) < 3: print(f"  c={c:g}: {len(P)} direct points"); continue
    pA = np.polyfit(np.log([r['A1'] for r in P]), np.log([r['Tc'][c][0] for r in P]), 1)[0]
    pL = np.polyfit(np.log([r['lam'] for r in P]), np.log([r['Tc'][c][0] for r in P]), 1)[0]
    fits[c] = dict(p_A1=float(pA), p_lam=float(pL), G2=[r['G2'] for r in P])
    print(f"  c={c:g}: Tc ~ A1^{pA:.2f}, Tc ~ lambda^{pL:.2f}  over G2 = {[r['G2'] for r in P]}")
pAL = np.polyfit(np.log([r['lam'] for r in rows if r['A1'] == r['A1']]), np.log([r['A1'] for r in rows if r['A1'] == r['A1']]), 1)[0]
print(f"\nA1 ~ lambda^{pAL:.2f} across the scan")
json.dump(dict(rows=rows, fits=fits, A1_vs_lam=pAL), open(os.path.join(ROOT, 'outputs', 'gscan_results.json'), 'w'), indent=0, default=float)
