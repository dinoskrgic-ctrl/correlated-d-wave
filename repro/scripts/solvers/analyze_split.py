"""Tc(A1) and rate anisotropy for the frequency-split coupling. A1 proxy: single-particle Gamma/T on the Fermi surface at 13 K,
converted to the transport A1 scale with the xi_s = 0 ratio from the earlier gscan (isotropic case, transport = single-particle up to a constant)."""
import json, glob, os, numpy as np
O = os.path.dirname(os.path.abspath(__file__)); K = 20.2/0.0109
def tc(Ts, lam):
    x = np.log(1/np.array(Ts)); lam = np.array(lam)
    if lam.max() >= 1:
        i = int(np.argmax(lam >= 1))
        if i == 0: return np.nan, True
        return float(np.exp(-(x[i-1] + (1-lam[i-1])*(x[i]-x[i-1])/(lam[i]-lam[i-1])))), False
    if lam.max() < 0.05 or len(Ts) < 4: return np.nan, False
    c = np.polyfit(x[-4:], lam[-4:], 2); ro = np.roots([c[0], c[1], c[2]-1]); ro = ro[np.isreal(ro)].real; ro = ro[ro > x[-1]]
    return (float(np.exp(-ro.min())) if len(ro) else np.nan), True
D = {}
for f in glob.glob(f'{O}/s_x*.jsonl'):
    for l in open(f):
        try: r = json.loads(l)
        except ValueError: continue
        D.setdefault((r['xis'], r['G2']), {})[r['T']] = r
g = json.load(open(f'{O}/../gscan/gscan_results.json'))['rows']; A1g = {r['G2']: r['A1'] for r in g}
cal = np.mean([A1g[G]/D[(0.0, G)][0.007]['Gsp_over_T'] for G in (2.0, 4.5, 9.0, 18.0, 36.0) if (0.0, G) in D and G in A1g])
print(f"calibration A1 / (Gamma_sp/T at 13 K) on xi_s = 0: {cal:.3f}")
res = {}
for xs in sorted({k[0] for k in D}):
    print(f"\n== xi_s = {xs:g} a")
    for lab, key in (('O_x/O_y c = 0.6', 'lam_d'), ('no O_x/O_y (c = 0)', 'lam_d_c0')):
        if xs == 0 and key == 'lam_d_c0': continue
        rows = []
        for G in sorted({k[1] for k in D if k[0] == xs}):
            L = D[(xs, G)]; Ts = sorted(L, reverse=True); t, ex = tc(Ts, [L[T][key] for T in Ts])
            rows.append((G, cal*L[0.007]['Gsp_over_T'], L[0.007]['anis'], t*K if t == t else np.nan, ex))
        A = np.array([r[1] for r in rows]); Tc = np.array([r[3] for r in rows]); ok = np.isfinite(Tc) & (Tc > 0)
        loc = np.diff(np.log(Tc[ok]))/np.diff(np.log(A[ok]))
        print(f"  {lab:20s}: " + "  ".join(f"G2={G:g}: A1={a:.1f} an/nd={an:.2f} Tc={t:.1f}{'x' if e else ('>' if t != t else '')}" for G, a, an, t, e in rows) + "  | local p: " + " ".join(f"{p:.2f}" for p in loc))
        res[f"xs{xs:g}_{key}"] = dict(rows=rows, local_p=loc.tolist())
json.dump(res, open(f'{O}/split_results.json', 'w'), indent=0, default=float)
