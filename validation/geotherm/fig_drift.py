"""fig_drift.py CASE ... -- no-intrusion runs (geo_run.sh, 2000 steps of 50 yr): starting temperature of the center
column and its change after 5, 25 and 100 kyr (SPHERE_PROFILES, axis 2), against depth below that column's ground."""
import sys, numpy as np, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
cases = sys.argv[1:]
lab = {'d_legacy': 'original options: GEOTHERM 0, BOTTOM_BC 0, RADIOGENIC 0',
       'd_flat0': 'new defaults, flat, no air', 'd_air': 'new defaults, flat, 2.25 km air',
       'd_cone': 'new defaults, cone relief, 2.25 km air (center column, under the peak)'}
dy = 225.0
fig, ax = plt.subplots(1, len(cases) + 1, figsize=(4.2 * (len(cases) + 1), 7), sharey=True)
cols = {100: '#9ecae1', 500: '#4292c6', 2000: '#08306b'}
for a, c in zip(ax[1:], cases):
    p = np.loadtxt(f'{c}/SPHERE_PROFILES'); p = p[p[:, 1] == 2]
    get = lambda s: p[p[:, 0] == s]
    s0 = get(0); M = s0[:, 5].astype(int); rock = M != 20; js = s0[rock, 2].max()
    z = (js - s0[:, 2] + 0.5) * dy / 1e3
    ax[0].plot(s0[rock, 3], z[rock], lw=1.8, label=lab.get(c, c))
    for s, col in cols.items():
        d = get(s)[:, 3] - s0[:, 3]
        a.plot(d[rock], z[rock], color=col, lw=1.6, label=f'{s * 50 / 1000:.0f} kyr')
    e = get(2000)[:, 3] - s0[:, 3]
    a.set_title(f'{lab.get(c, c)}\nmax |change| at 100 kyr: {np.abs(e[rock]).max():.2f} °C', fontsize=9, loc='left')
    a.axvline(0, color='#999999', lw=0.6); a.set_xlabel('change from the start (°C)'); a.legend(fontsize=8, frameon=False)
    print(c, 'max |dT| (C) at 5/25/100 kyr:', [round(float(np.abs(get(s)[:, 3] - s0[:, 3])[rock].max()), 3) for s in cols],
          ' T at 10/30/45 km start:', [round(float(np.interp(d, z[rock][::-1], s0[rock, 3][::-1]))) for d in (10, 30, 45)])
ax[0].set_ylabel('depth below the ground (km)'); ax[0].set_xlabel('starting temperature (°C)')
ax[0].set_title('starting temperature, center column', fontsize=9, loc='left'); ax[0].legend(fontsize=7.5, frameon=False, loc='lower left')
ax[0].invert_yaxis()
for a in ax:
    a.grid(color='#eeeeee', lw=0.6)
    for sp in ('top', 'right'):
        a.spines[sp].set_visible(False)
fig.suptitle('Starting geotherm with no intrusions: does it stay put? (one conductivity, 3.0 W/m/K)', fontsize=11)
fig.tight_layout(rect=(0, 0, 1, 0.94)); fig.savefig('fig_drift.png', dpi=130)
