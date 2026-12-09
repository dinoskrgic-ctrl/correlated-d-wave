"""3-band scan: Tc (d and s) vs Gamma/T, anisotropy, per vertex and U_p. Temperature unit t_eff (lowest band) = 160 meV as in the one-band runs."""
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
for f in sorted(glob.glob(f'{O}/r_*.jsonl')):
    for l in open(f):
        try: r = json.loads(l)
        except ValueError: continue
        D.setdefault((r['vtx'], r['G2']), {})[r['T']] = r
UPS = sorted({float(k[7:]) for r in D[next(iter(D))].values() for k in r if k.startswith('lam_d_U')})
out = {}
for vtx in ['cu', 'mix:0.3', 'mix:0.6', 'inter']:
    keys = sorted(k for k in D if k[0] == vtx)
    if not keys: continue
    print(f"\n== {vtx}")
    rows = []
    for k in keys:
        L = D[k]; Ts = sorted(L, reverse=True); r7 = L[min(Ts)]
        row = dict(G2=k[1], GT=r7['Gsp_over_T'], anis=r7['anis'], ld13=r7['lam_d_U0'], ls13=r7['lam_s_U0'])
        for u in UPS:
            for ch in 'ds':
                t, ex = tc(Ts, [L[T][f'lam_{ch}_U{u:g}'] for T in Ts]); row[f'Tc_{ch}_U{u:g}'] = (t*K if t == t else np.nan, ex)
        rows.append(row)
        print(f"  G2={k[1]:4g}: Gamma/T(13K)={row['GT']:5.2f} an/nd={row['anis']:.2f} lam_d(13K)={row['ld13']:.2f} lam_s(13K)={row['ls13']:.2f} | Tc_d(K) at U_p=" +
              " ".join(f"{u:g}:{row[f'Tc_d_U{u:g}'][0]:.1f}{'x' if row[f'Tc_d_U{u:g}'][1] else ''}" for u in UPS) + f" | Tc_s(U=0)={row['Tc_s_U0'][0]:.1f}")
    out[vtx] = rows
json.dump(out, open(f'{O}/threeband_results.json', 'w'), indent=0, default=float)
