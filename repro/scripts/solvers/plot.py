"""Figure: (a) Tc vs T-linear slope A1 along the detuning families (Yuan-type test); (b) Tc vs Q at 13 K for every
configuration at the critical point, with the measured Q band, the measured Tc and the ADMR-passing points."""
import json, os, numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
O = os.path.dirname(os.path.abspath(__file__)); rows = json.load(open(f'{O}/configs.json')); yuan = json.load(open(f'{O}/yuan.json'))
C = ['#2a78d6', '#eb6834', '#1baf7a', '#eda100', '#e87ba4']
plt.rcParams.update({'font.size': 10, 'axes.spines.top': False, 'axes.spines.right': False, 'axes.edgecolor': '#888', 'axes.labelcolor': '#222'})
fig, ax = plt.subplots(1, 2, figsize=(11, 4.6), dpi=200)
labels = {'l0x0': 'ℓ = 0 (uniform only)', 'l0.5x0.7': 'ℓ = 0.5, ξ = 0.7a', 'l1x0.7': 'ℓ = 1, ξ = 0.7a', 'l1x1': 'ℓ = 1, ξ = a'}
for i, (fam, lab) in enumerate(labels.items()):
    if fam not in yuan: continue
    P = yuan[fam]['pts']; A = np.array([p[1] for p in P]); T = np.array([p[2] for p in P]); ex = np.array([p[3] for p in P])
    ax[0].plot(A, T, '-', color=C[i], lw=2, label=f"{lab}: p = {yuan[fam]['p']:.2f}")
    ax[0].scatter(A[~ex], T[~ex], s=28, color=C[i], edgecolor='white', linewidth=1.5, zorder=3)
    ax[0].scatter(A[ex], T[ex], s=28, facecolor='white', edgecolor=C[i], linewidth=1.5, zorder=3)
a0 = np.array([1.5, 12]); ax[0].plot(a0, 6 * (a0 / 4) ** 0.5, ':', color='#555', lw=1.5, label='slope 0.5 (Yuan et al. 2022)')
ax[0].axhline(11, color='#999', lw=1, ls='--'); ax[0].text(1.2e-3, 12.5, 'measured Tc = 11 K', color='#555', fontsize=8)
ax[0].set_xscale('log'); ax[0].set_yscale('log'); ax[0].set_xlabel('T-linear slope A₁ of the transport rate (k_B/ħ), 9–26 K')
ax[0].set_ylabel('d-wave Tc (K)'); ax[0].set_title('(a) Tuning away from the critical point', loc='left', fontsize=10)
ax[0].legend(frameon=False, fontsize=7.5, loc='lower right')
crit = [r for r in rows if 0 <= r['d0'] <= 0.04 and r['Q007'] == r['Q007'] and r['Tc_K'] == r['Tc_K'] and r['xi'] < 100]
ax[1].axvspan(8.0, 11.2, color='#2a78d6', alpha=0.08, lw=0); ax[1].axvspan(9.4, 9.8, color='#2a78d6', alpha=0.18, lw=0)
ax[1].axhline(11, color='#999', lw=1, ls='--')
for i, ell in enumerate([0, 0.25, 0.5, 0.75, 1.0]):
    S = [r for r in crit if r['ell'] == ell]
    if not S: continue
    q = np.array([r['Q007'] for r in S]); t = np.array([r['Tc_K'] for r in S]); ex = np.array([r['extrap'] for r in S])
    ax[1].scatter(q[~ex], t[~ex], s=26, color=C[i], edgecolor='white', linewidth=1.2, zorder=3, label=f'ℓ = {ell}')
    ax[1].scatter(q[ex], t[ex], s=26, facecolor='white', edgecolor=C[i], linewidth=1.2, zorder=3)
PA = [r for r in crit if 8.0 <= r['Q007'] <= 11.2 and r['an007'] == r['an007'] and 1.09 <= r['an007'] <= 1.55]
# narrow-term test (admr_narrow.txt): every ell < 1 configuration fails (slope 1.6-127 vs -0.01 +- 0.20); ell = 1 passes (0.26)
ok = [r for r in PA if r['ell'] == 1.0]; bad = [r for r in PA if r['ell'] < 1.0]
if bad: ax[1].scatter([r['Q007'] for r in bad], [r['Tc_K'] for r in bad], s=120, facecolor='none', edgecolor='#222', linewidth=1.0, ls='--', zorder=4, label='passes Q + anisotropy, fails narrow term')
if ok: ax[1].scatter([r['Q007'] for r in ok], [r['Tc_K'] for r in ok], s=170, marker='*', color='#222', zorder=5, label='passes Q + all ADMR tests')
ax[1].set_yscale('log'); ax[1].set_ylim(0.3, 45); ax[1].set_xlabel('Q at 13 K (model)'); ax[1].set_ylabel('d-wave Tc (K)')
ax[1].set_title('(b) Every near-critical configuration (δ ≤ 0.04): Tc against Q', loc='left', fontsize=10)
ax[1].text(9.6, 33, 'measured Q', ha='center', color='#2a78d6', fontsize=8); ax[1].legend(frameon=False, fontsize=7.5, loc='lower left', ncol=2)
fig.text(0.01, 0.005, 'Open symbols: Tc extrapolated below 9 K. (b) includes G² = 6/12, n = 0.80/0.90, r0 = 0.15–1.8. Model: correlated Yukawa-SYK (Skrgic–Stojkovic), t = 160 meV, Tc0 = 20.2 K. Bands: Q = 9.4–9.8 (dark), ±1.4 (light).', fontsize=7, color='#555')
fig.tight_layout(rect=(0, 0.03, 1, 1)); fig.savefig(f'{O}/tc_overview.png'); print('saved')
