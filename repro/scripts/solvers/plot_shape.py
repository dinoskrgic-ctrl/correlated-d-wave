import json, numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.ticker import FixedLocator, FixedFormatter, NullFormatter
d = json.load(open('shape_results.json')); C = {'1': '#2a78d6', '0.5': '#1baf7a', '0.25': '#eda100'}
plt.rcParams.update({'font.size': 10, 'axes.spines.top': False, 'axes.spines.right': False})
fig, ax = plt.subplots(1, 2, figsize=(11, 4.4), dpi=200)
def draw(a, key, col, lab, ls='-'):
    r = d[key]; A = np.array(r['A1']); T = np.array(r['Tc'], float); ex = np.array(r['extrap'], bool); ok = np.isfinite(T)
    a.plot(A[ok], T[ok], ls, color=col, lw=2, label=lab)
    a.scatter(A[ok & ~ex], T[ok & ~ex], s=24, color=col, edgecolor='white', lw=1.2, zorder=3); a.scatter(A[ok & ex], T[ok & ex], s=24, facecolor='white', edgecolor=col, lw=1.2, zorder=3)
for J in ('1', '0.5', '0.25'): draw(ax[0], f'J{J}_plain', C[J], f'O_x/O_y, J = {J}t (c = {d[f"J{J}_plain"]["c"]:.2f})')
draw(ax[0], 'J1_crit', '#e87ba4', 'critical part only, J = t, c = 1', '--')
draw(ax[0], 'J1_nostatic', '#eb6834', 'diagnostic: static part not pair-breaking, c = 1', ':')
a = np.array([1.5, 40]); ax[0].plot(a, 11*(a/5.4)**0.5, color='#555', lw=1, ls=(0, (1, 3)), label='slope 0.5 through LSCO (Yuan)')
ax[0].axvline(5.4, color='#999', lw=1, ls='--'); ax[0].axhline(11, color='#999', lw=1, ls='--')
ax[0].set_xscale('log'); ax[0].set_yscale('log'); ax[0].set_ylim(0.8, 80); ax[0].set_xlabel('T-linear slope A₁ (k_B/ħ)'); ax[0].set_ylabel('d-wave Tc (K)')
ax[0].set_title('(a) Coupling scans at the critical point', loc='left', fontsize=10); ax[0].legend(frameon=False, fontsize=7, loc='lower right')
for k, col, lab in (('det_plain', '#2a78d6', 'O_x/O_y (c = 0.57)'), ('det_crit', '#e87ba4', 'critical part only (c = 1)')):
    r = d[k]; x = np.array(r['d0']) + 0.005; T = np.array(r['Tc'], float); ex = np.array(r['extrap'], bool)
    ax[1].plot(x, T, '-', color=col, lw=2, label=lab); ax[1].scatter(x[~ex], T[~ex], s=24, color=col, edgecolor='white', zorder=3); ax[1].scatter(x[ex], T[ex], s=24, facecolor='white', edgecolor=col, zorder=3)
ax[1].set_xscale('log'); ax[1].set_xlabel('detuning δ + 0.005 (A₁ falls 7.3 → 0.02)'); ax[1].set_ylabel('d-wave Tc (K)'); ax[1].axhline(11, color='#999', lw=1, ls='--')
ax[1].set_title('(b) Moving away from the critical point (J = t, G² = 12)', loc='left', fontsize=10); ax[1].legend(frameon=False, fontsize=8)
for a_, t in ((ax[0], [1, 2, 5, 10, 20, 50]),):
    a_.xaxis.set_major_locator(FixedLocator(t)); a_.xaxis.set_major_formatter(FixedFormatter([f'{v:g}' for v in t])); a_.xaxis.set_minor_formatter(NullFormatter())
fig.text(0.01, 0.005, 'ℓ = 1, ξ = 0, PRB constants. c of the O_x/O_y curves set so Tc = 11 K at LSCO\'s A₁ = 5.4. Open: Tc extrapolated below 9 K. Q = 10.8–12.1 on every critical-point ladder.', fontsize=7, color='#555')
fig.tight_layout(rect=(0, 0.03, 1, 1)); fig.savefig('shape.png'); print('saved')
