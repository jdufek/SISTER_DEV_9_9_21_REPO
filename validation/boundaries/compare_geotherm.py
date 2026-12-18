"""compare_geotherm.py -- drift of the starting geotherm in the no-intrusion 55 km runs (boundary options).

Usage: python3 compare_geotherm.py CASE_DIR ...   (run from SURFACE_DEV/geotherm55)
Reads each case's SPHERE_PROFILES (y profile through the domain center, every 100 steps), SPHERE_MELT and
BOUNDARY_INFO. Writes GEOTHERM_COMPARE.txt and fig_geotherm_drift.png.
"""
import sys
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

DY, HEIGHT, DT = 225.0, 55125.0, 50.0
cases = sys.argv[1:]
depths_km = [1, 5, 10, 20, 30, 40, 44, 46, 50, 54]
out = open('GEOTHERM_COMPARE.txt', 'w')
fig, axes = plt.subplots(1, 2, figsize=(11, 6), sharey=True)
colors = ['#7a7a7a', '#2a6fb0', '#d0782a', '#3a9a5a', '#9a4ab0']
for ci, c in enumerate(cases):
    p = np.loadtxt(f'{c}/SPHERE_PROFILES')
    y = p[p[:, 1] == 2]
    steps = np.unique(y[:, 0])
    def prof(st):
        q = y[y[:, 0] == st]
        q = q[np.argsort(q[:, 2])]
        return HEIGHT - (q[:, 2] - 0.5) * DY, q[:, 3]
    d0, t0 = prof(0)
    last = steps.max()
    d1, t1 = prof(last)
    m = np.loadtxt(f'{c}/SPHERE_MELT')
    info = open(f'{c}/BOUNDARY_INFO').read().strip().replace('\n', '; ')
    out.write(f'== {c}  ({last:.0f} steps = {last*DT/1000:.0f} kyr)\n   {info}\n')
    out.write('   depth km   T start    T end   change\n')
    for dk in depths_km:
        i = np.argmin(abs(d0 - dk * 1000))
        out.write(f'   {d0[i]/1000:7.2f} {t0[i]:9.1f} {t1[i]:9.1f} {t1[i]-t0[i]:+8.2f}\n')
    out.write(f'   host melt volume at the end: {m[-1, 3]/1e9:.3f} km3 (max {m[:, 3].max()/1e9:.3f})\n')
    crust = d0 < 44500
    out.write(f'   largest change in the crust (0-44.5 km): {np.max(abs(t1-t0)[crust]):.2f} C;'
              f' whole column: {np.max(abs(t1-t0)):.2f} C\n\n')
    axes[0].plot(t1, d1 / 1000, color=colors[ci % 5], lw=1.8, label=c)
    axes[1].plot(t1 - t0, d1 / 1000, color=colors[ci % 5], lw=1.8, label=c)
    if ci == 0:
        axes[0].plot(t0, d0 / 1000, color='k', lw=1, ls='--', label='start (all cases)')
for a in axes:
    a.axhline(45, color='#999999', lw=0.8, ls=':')
axes[0].set_ylim(HEIGHT / 1000, 0)
axes[0].set_xlabel('temperature (°C) at the end')
axes[0].set_ylabel('depth (km)')
axes[1].set_xlabel('change from the start (°C)')
axes[0].text(880, 44.6, 'Moho', color='#777777', fontsize=9)
fig.legend(*axes[0].get_legend_handles_labels(), fontsize=8, loc='upper left', bbox_to_anchor=(0.56, 0.95), frameon=False)
fig.tight_layout()
fig.savefig('fig_geotherm_drift.png', dpi=150)
out.close()
print(open('GEOTHERM_COMPARE.txt').read())
