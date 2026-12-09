import json, numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
d = json.load(open('gscan_results.json')); rows = d['rows']; C = ['#2a78d6', '#eb6834', '#1baf7a', '#eda100', '#e87ba4']
plt.rcParams.update({'font.size': 10, 'axes.spines.top': False, 'axes.spines.right': False})
fig, ax = plt.subplots(1, 2, figsize=(10.5, 4.3), dpi=200)
for i, c in enumerate(['0.4', '0.5', '0.574', '0.7', '1.0']):
    A = np.array([r['A1'] for r in rows]); T = np.array([r['Tc'][c][0] for r in rows]); ex = np.array([r['Tc'][c][1] for r in rows])
    ax[0].plot(A, T, '-', color=C[i], lw=2, label=f'c = {float(c):g}')
    ax[0].scatter(A[~ex], T[~ex], s=26, color=C[i], edgecolor='white', lw=1.2, zorder=3); ax[0].scatter(A[ex], T[ex], s=26, facecolor='white', edgecolor=C[i], lw=1.2, zorder=3)
a = np.array([1.5, 20]); ax[0].plot(a, 4*(a/1.5)**0.5, ':', color='#555', lw=1.5, label='slope 0.5 (Yuan)')
ax[0].axhline(11, color='#999', ls='--', lw=1); ax[0].axvspan(4.5, 6.5, color='#2a78d6', alpha=0.08, lw=0); ax[0].text(5.3, 0.13, 'LSCO A₁\n(≈ 5.4)', ha='center', fontsize=7.5, color='#2a78d6')
ax[0].set_xscale('log'); ax[0].set_yscale('log'); ax[0].set_ylim(0.1, 90); ax[0].set_xlabel('T-linear slope A₁ (k_B/ħ, band mass)'); ax[0].set_ylabel('d-wave Tc (K)')
ax[0].set_title('(a) Coupling scan at the critical point, O_x/O_y pairing', loc='left', fontsize=10); ax[0].legend(frameon=False, fontsize=8, loc='lower right')
G = [r['G2'] for r in rows]; ax[1].plot(G, [r['Q13'] for r in rows], 'o-', color='#2a78d6', lw=2, ms=5); ax[1].axhspan(8.0, 11.2, color='#2a78d6', alpha=0.08, lw=0); ax[1].axhspan(9.4, 9.8, color='#2a78d6', alpha=0.18, lw=0)
ax[1].set_xscale('log'); ax[1].set_ylim(0, 14); ax[1].set_xlabel('coupling G² (A₁ from 1.2 to 22)'); ax[1].set_ylabel('Q at 13 K')
ax[1].set_title('(b) Q stays put while the coupling changes 18×', loc='left', fontsize=10)
from matplotlib.ticker import NullFormatter, FixedLocator, FixedFormatter
for a_, t in ((ax[0], [1, 2, 5, 10, 20]), (ax[1], [2, 3, 6, 12, 24, 36])):
    a_.xaxis.set_major_locator(FixedLocator(t)); a_.xaxis.set_major_formatter(FixedFormatter([f'{v:g}' for v in t])); a_.xaxis.set_minor_formatter(NullFormatter())
fig.text(0.01, 0.005, 'ℓ = 1, ξ = 0, δ = 0, PRB constants. Open symbols: Tc extrapolated below 9 K. Band: measured Q 9.4–9.8 (dark), ±1.4 (light).', fontsize=7, color='#555')
fig.tight_layout(rect=(0, 0.03, 1, 1)); fig.savefig('gscan.png'); print('saved')
