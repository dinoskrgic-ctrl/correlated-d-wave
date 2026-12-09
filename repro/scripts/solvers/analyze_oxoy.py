"""Tc of the O_x/O_y model along the detuning families; Q, ADMR and Yuan tests. Reads *.jsonl here and ../tcscan/configs.json."""
import json, glob, os, numpy as np
O = os.path.dirname(os.path.abspath(__file__)); K = 20.2/0.0109
cfg = {(r['ell'], r['xi'], r['d0']): r for r in json.load(open(f'{O}/../tcscan/configs.json')) if r['G2'] == 12 and r['n'] == 0.8 and r['r0'] == 0.45}
def tc(Ts, lam):
    x = np.log(1/np.array(Ts)); lam = np.array(lam)
    if lam.max() >= 1:
        i = int(np.argmax(lam >= 1))
        if i == 0: return Ts[0], False
        return float(np.exp(-(x[i-1] + (1-lam[i-1])*(x[i]-x[i-1])/(lam[i]-lam[i-1])))), False
    if lam.max() < 0.05 or len(Ts) < 4: return np.nan, False
    c = np.polyfit(x[-4:], lam[-4:], 2); ro = np.roots([c[0], c[1], c[2]-1]); ro = ro[np.isreal(ro)].real; ro = ro[ro > x[-1]]
    return (float(np.exp(-ro.min())) if len(ro) else np.nan), True
L = {}
for f in glob.glob(f'{O}/l*.jsonl'):
    for l in open(f):
        try: r = json.loads(l)
        except ValueError: continue
        L.setdefault((r['fam'], r['ell'], r['xi'], r['d0']), []).append(r)
out, chk = [], []
for (fam, ell, xi, d0), rs in sorted(L.items()):
    rs = sorted(rs, key=lambda r: -r['T']); Ts = [r['T'] for r in rs]
    chk.append(max(r['sig_check'] for r in rs))
    cs = sorted(float(k[7:]) for k in rs[0] if k.startswith('lam_d_c'))
    if fam == 'qcp/l1x0': cs = [0.3, 0.4, 0.5, 0.57, 0.6, 0.7, 0.8, 1.0]          # lam_d = c * lam_d(c=1) exactly here
    c0 = cfg.get((ell, xi, d0), {})
    row = dict(fam=fam, ell=ell, xi=xi, d0=d0, Q13=c0.get('Q007'), an=c0.get('an007'), A1=c0.get('A1'), u2=rs[-1]['u2_FS'], Tc={})
    for c in cs:
        lam = [c*r['lam_d_c1'] for r in rs] if fam == 'qcp/l1x0' else [r[f'lam_d_c{c:g}'] for r in rs]
        t, ex = tc(Ts, lam); row['Tc'][c] = (t*K if t == t else np.nan, ex)
    if fam == 'qcp/l1x0':                                                           # c needed for 11 K
        T11 = 11/K; lam1 = np.array([r['lam_d_c1'] for r in rs]); x = np.log(1/np.array(Ts))
        l11 = float(np.interp(np.log(1/T11), x, lam1)) if np.log(1/T11) <= x[-1] else np.nan
        row['c_for_11K'] = 1/l11 if l11 == l11 else np.nan
    out.append(row)
print(f"normal-state reproduction: max |Sigma - saved| / |saved| = {max(chk):.1e}")
for fam in ['qcp/l1x0', 'qcp/l1x0.7', 'qcp/l1x1', 'qcp/l0.5x0.7']:
    R = [r for r in out if r['fam'] == fam]
    if not R: continue
    cs = sorted(R[0]['Tc']); print(f"\n== {fam}  (ell={R[0]['ell']}, xi={R[0]['xi']})   Tc in K (x = extrapolated below 9 K)")
    print("   d0     Q13    an     A1   <u2>  | " + "  ".join(f"c={c:<4g}" for c in cs) + ("  | c for 11 K" if fam == 'qcp/l1x0' else ""))
    for r in R:
        s = "  ".join(f"{r['Tc'][c][0]:5.1f}{'x' if r['Tc'][c][1] else ' '}" for c in cs)
        print(f"  {r['d0']:5.2f}  {r['Q13'] or np.nan:5.2f}  {r['an'] or np.nan:5.2f}  {r['A1'] or np.nan:5.2f}  {r['u2']:.2f} | {s}" + (f"  | {r['c_for_11K']:.3f}" if 'c_for_11K' in r else ""))
print("\nYuan test, Tc ~ A1^p along detuning (directly solved Tc only, and all):")
yu = {}
for fam in ['qcp/l1x0', 'qcp/l1x0.7', 'qcp/l1x1']:
    R = [r for r in out if r['fam'] == fam and r['A1'] and r['A1'] > 0]
    for c in sorted(R[0]['Tc']) if R else []:
        P = [(r['A1'], r['Tc'][c][0], r['Tc'][c][1], r['d0']) for r in R if r['Tc'][c][0] == r['Tc'][c][0] and r['Tc'][c][0] > 0]
        ni = [p for p in P if not p[2]]
        pa = np.polyfit(np.log([p[0] for p in P]), np.log([p[1] for p in P]), 1)[0] if len(P) >= 3 else np.nan
        pn = np.polyfit(np.log([p[0] for p in ni]), np.log([p[1] for p in ni]), 1)[0] if len(ni) >= 3 else np.nan
        yu[f"{fam} c={c:g}"] = dict(p_all=pa, p_direct=pn, n_direct=len(ni), pts=P)
        print(f"  {fam:14s} c={c:<4g}: p(all) = {pa:5.2f}  p(direct, {len(ni)} pts) = {pn:5.2f}   Tc range {min(p[1] for p in P):.1f}-{max(p[1] for p in P):.1f} K")
json.dump(dict(rows=out, yuan=yu), open(f'{O}/oxoy_results.json', 'w'), indent=0, default=lambda o: float(o) if isinstance(o, (np.floating,)) else str(o))
