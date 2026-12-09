# Copied unchanged from the analysis folder except for the input/output paths.
"""Shape of Tc(A1) for three pairing variants and three boson stiffnesses; Q check; detuning with critical weighting."""
import json, glob, os, re, numpy as np
ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))); O = os.path.join(ROOT, 'data', 'glue', 'shape'); K = 20.2/0.0109; T11 = 11/K
def tc(Ts, lam):
    x = np.log(1/np.array(Ts)); lam = np.array(lam)
    if lam.max() >= 1:
        i = int(np.argmax(lam >= 1))
        if i == 0: return np.nan, True
        return float(np.exp(-(x[i-1] + (1-lam[i-1])*(x[i]-x[i-1])/(lam[i]-lam[i-1])))), False
    if lam.max() < 0.05 or len(Ts) < 4: return np.nan, False
    c = np.polyfit(x[-4:], lam[-4:], 2); ro = np.roots([c[0], c[1], c[2]-1]); ro = ro[np.isreal(ro)].real; ro = ro[ro > x[-1]]
    return (float(np.exp(-ro.min())) if len(ro) else np.nan), True
lad = {}
for f in glob.glob(f'{O}/s_*.jsonl'):
    for l in open(f):
        try: r = json.loads(l)
        except ValueError: continue
        lad.setdefault((r['J'], r['G2'], r['d0']), {})[r['T']] = r
Qr = {}
for l in open(f'{O}/q_shape.jsonl'):
    r = json.loads(l); mt = re.search(r'J([0-9.]+)_G([0-9.]+)_d([0-9.]+)_T', r['file'])
    Qr.setdefault((float(mt.group(1)), float(mt.group(2)), float(mt.group(3))), {})[r['T']] = r
rows = []
for key in sorted(lad):
    L = lad[key]; Ts = sorted(L, reverse=True); q = Qr.get(key, {}); Tf = sorted(T for T in q if T <= 0.0141); A1 = np.nan
    if len(Tf) >= 3:
        X = np.array(Tf); G = np.array([q[T]['a']*T for T in Tf]); A1 = float(np.linalg.lstsq(np.c_[X, X**2], G, rcond=None)[0][0])
    row = dict(J=key[0], G2=key[1], d0=key[2], A1=A1, Q13=q.get(0.007, {}).get('Q_once', np.nan), lam=q.get(0.007, {}).get('lam_leak', np.nan), lad={})
    for v, k in (('plain', 'lam_d_c1'), ('crit', 'lam_d_crit'), ('nostatic', 'lam_d_nostatic')): row['lad'][v] = [L[T][k] for T in Ts]
    row['Ts'] = Ts; rows.append(row)
def Tc_at(row, v, c): t, ex = tc(row['Ts'], [c*x for x in row['lad'][v]]); return (t*K if t == t else np.nan), ex
def c_for_11(row, v):
    x = np.log(1/np.array(row['Ts'])); lam = np.array(row['lad'][v])
    return 1/float(np.interp(np.log(1/T11), x, lam)) if np.log(1/T11) <= x[-1] else np.nan
out = {}
for J in sorted({r['J'] for r in rows}):
    R = sorted([r for r in rows if r['J'] == J and r['d0'] == 0], key=lambda r: r['G2'])
    if not R: continue
    A = np.array([r['A1'] for r in R])
    print(f"\n=== J = {J:g}  (d0 = 0)   Q(13K): " + ", ".join(f"{r['G2']:g}:{r['Q13']:.1f}" for r in R))
    print("    A1:   " + ", ".join(f"{r['G2']:g}:{r['A1']:.2f}" for r in R))
    for v in ('plain', 'crit', 'nostatic'):
        cs = [1.0] if v == 'nostatic' else None
        if cs is None:                                                  # c fixed by Tc = 11 K at LSCO's A1 = 5.4
            c11 = [c_for_11(r, v) for r in R]; cstar = float(np.interp(5.4, A, c11)) if np.all(np.isfinite(A)) else np.nan
            cs = [cstar] if cstar == cstar and cstar <= 1.0 else [1.0]
        for c in cs:
            T = np.array([Tc_at(r, v, c)[0] for r in R]); ex = np.array([Tc_at(r, v, c)[1] for r in R])
            ok = np.isfinite(T) & (T > 0) & np.isfinite(A)
            loc = np.diff(np.log(T[ok]))/np.diff(np.log(A[ok]))
            pd = np.polyfit(np.log(A[ok & ~ex]), np.log(T[ok & ~ex]), 1)[0] if (ok & ~ex).sum() >= 3 else np.nan
            print(f"  {v:9s} c={c:.3f}: Tc(K) = " + " ".join(f"{t:5.1f}{'x' if e else ' '}" for t, e in zip(T, ex)) +
                  f" | local p: " + " ".join(f"{p:.2f}" for p in loc) + f" | p(direct) = {pd:.2f}")
            out[f"J{J:g}_{v}"] = dict(c=c, A1=A.tolist(), Tc=T.tolist(), extrap=ex.tolist(), local_p=loc.tolist(), p_direct=pd, Q=[r['Q13'] for r in R], G2=[r['G2'] for r in R])
D = sorted([r for r in rows if r['J'] == 1.0 and r['G2'] == 12.0], key=lambda r: r['d0'])
if D:
    print("\n=== detuning, J = 1, G2 = 12 (c fixed by 11 K at d0 = 0 for each variant)")
    for v in ('plain', 'crit'):
        c = c_for_11(D[0], v); T = [Tc_at(r, v, min(c, 1.0)) for r in D]
        print(f"  {v:6s} c={c:.3f}: " + "  ".join(f"d0={r['d0']:g}: A1={r['A1']:.2f} Q={r['Q13']:.1f} Tc={t[0]:.1f}{'x' if t[1] else ''}" for r, t in zip(D, T)))
        out[f"det_{v}"] = dict(c=c, d0=[r['d0'] for r in D], A1=[r['A1'] for r in D], Tc=[t[0] for t in T], extrap=[t[1] for t in T])
json.dump(out, open(os.path.join(ROOT, 'outputs', 'shape_results.json'), 'w'), indent=0, default=float)
