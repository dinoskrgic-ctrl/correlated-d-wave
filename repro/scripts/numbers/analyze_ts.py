# Copied unchanged from the analysis folder except for the input/output paths.
"""Two-sector results: V (J = 8V/3, t = 160 meV) needed for Tc = 11 K; Tc(A1) at fixed V; Tc along detuning."""
import json, os, numpy as np
ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))); O = os.path.join(ROOT, 'data', 'glue', 'twosector'); K = 20.2/0.0109; T11 = 11/K; TMEV = 160.0
def tc(Ts, lam):
    x = np.log(1/np.array(Ts)); lam = np.array(lam)
    if lam.max() >= 1:
        i = int(np.argmax(lam >= 1))
        if i == 0: return np.nan, True
        return float(np.exp(-(x[i-1] + (1-lam[i-1])*(x[i]-x[i-1])/(lam[i]-lam[i-1])))), False
    if lam.max() < 0.05 or len(Ts) < 4: return np.nan, False
    c = np.polyfit(x[-4:], lam[-4:], 2); ro = np.roots([c[0], c[1], c[2]-1]); ro = ro[np.isreal(ro)].real; ro = ro[ro > x[-1]]
    return (float(np.exp(-ro.min())) if len(ro) else np.nan), True
def load(f):
    D = {}
    for l in open(f'{O}/{f}'):
        try: r = json.loads(l)
        except ValueError: continue
        D.setdefault((r['G2'], r['d0']), {})[r['T']] = r
    return D
A1g = {r['G2']: r['A1'] for r in json.load(open(f'{O}/../gscan/gscan_results.json'))['rows']}
cfg = {(r['ell'], r['xi'], r['d0']): r for r in json.load(open(f'{O}/../tcscan/configs.json')) if r['G2'] == 12 and r['n'] == 0.8 and r['r0'] == 0.45}
out = {}
print("== coupling scan at the critical point (ell = 1, xi = 0); lam_d = V * lam(V=1) exactly")
D = load('gscan.jsonl'); rows = []
for (G, d0), L in sorted(D.items()):
    Ts = sorted(L, reverse=True); x = np.log(1/np.array(Ts)); l1 = np.array([L[T]['lam_V1'] for T in Ts])
    V11 = 1/float(np.interp(np.log(1/T11), x, l1)) if np.log(1/T11) <= x[-1] else np.nan
    rows.append(dict(G2=G, A1=A1g.get(G), V11=V11, J11_meV=8*V11/3*TMEV, lam1_9K=float(l1[-1])))
for r in rows: print(f"  G2={r['G2']:4g} A1={r['A1']:5.2f}: V for 11 K = {r['V11']:.3f} t -> J = {r['J11_meV']:.0f} meV")
V0 = float(np.interp(5.4, [r['A1'] for r in rows], [r['V11'] for r in rows])); print(f"  at LSCO's A1 = 5.4: V = {V0:.3f} t, J = {8*V0/3*TMEV:.0f} meV")
print(f"  Tc(A1) at that fixed V (the glue strength does not change with the bath):")
TcA = []
for (G, d0), L in sorted(D.items()):
    Ts = sorted(L, reverse=True); t, ex = tc(Ts, [V0*L[T]['lam_V1'] for T in Ts]); TcA.append((A1g.get(G), t*K if t == t else np.nan, ex))
print("   " + "  ".join(f"A1={a:.1f}: {t:.1f}{'x' if e else ''} K" for a, t, e in TcA))
A = np.array([a for a, t, e in TcA]); T = np.array([t for a, t, e in TcA]); ok = np.isfinite(T)
print("   local p: " + " ".join(f"{p:.2f}" for p in np.diff(np.log(T[ok]))/np.diff(np.log(A[ok]))))
out['gscan'] = dict(rows=rows, V_LSCO=V0, Tc_vs_A1=TcA)
for f, lab, xi in (('det_l1x0.jsonl', 'xi = 0', 0.0), ('det_l1x0.7.jsonl', 'xi = 0.7a', 0.7)):
    D = load(f); print(f"\n== detuning family ell = 1, {lab}, G2 = 12")
    Vk = sorted(float(k[5:]) for k in next(iter(next(iter(D.values())).values())) if k.startswith('lam_V'))
    for (G, d0), L in sorted(D.items(), key=lambda kv: kv[0][1]):
        Ts = sorted(L, reverse=True); c = cfg.get((1.0, xi, d0), {}); s = []
        Vlist = [V0] if xi == 0 else Vk
        for V in Vlist:
            lam = [V*L[T]['lam_V1'] for T in Ts] if xi == 0 else [L[T][f'lam_V{V:g}'] for T in Ts]
            t, ex = tc(Ts, lam); s.append(f"V={V:.3g}: {t*K:.1f}{'x' if ex else ''} K" if t == t else f"V={V:.3g}: none")
        print(f"  d0={d0:5.2f} A1={c.get('A1', np.nan):5.2f} Q={c.get('Q007', np.nan):5.2f} an={c.get('an007', np.nan):.2f} | " + "; ".join(s))
json.dump(out, open(os.path.join(ROOT, 'outputs', 'twosector_results.json'), 'w'), indent=0, default=float)
