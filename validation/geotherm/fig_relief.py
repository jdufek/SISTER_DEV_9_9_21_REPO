"""fig_relief.py -- starting geotherm under the d_cone relief (4.5 km cone, 2.25 km air; 40x255x40 cells of 225 m):
depth-built columns, the direct 3-D steady state (geotherm_3d) and a 2 Myr spin-up (2000-yr steps). Slice x-y through
the domain center (TEMP record 1); right panel: center column, and its change over 100 kyr afterward (SPHERE_PROFILES)."""
import numpy as np, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
NX, NY, NZ, dy = 40, 255, 40, 0.225
n = NX * NY * NZ
def rec(d, f, r):
    with open(f'{d}/{f}', 'rb') as h:
        h.seek(r * (8 * n + 8) + 4); return np.frombuffer(h.read(8 * n), '>f8').reshape(NZ, NY, NX)
cases = [('a_cols', 'depth-built columns (before)'), ('c3_side1', 'direct 3-D steady state (default)'),
         ('s_2My_2k', 'spin-up 2 Myr from the columns')]
m = rec('c3_side1', 'COMPOSITION', 0)[NZ // 2]
x = (np.arange(NX) + 0.5) * dy; z = (np.arange(NY) + 0.5) * dy
fig = plt.figure(figsize=(15, 6.2)); gs = fig.add_gridspec(1, 4, width_ratios=[1, 1, 1, 1.15])
lev = np.arange(100, 1000, 100)
for i, (d, t) in enumerate(cases):
    a = fig.add_subplot(gs[i]); T = rec(d, 'TEMP', 1)[NZ // 2]; T = np.where(m == 20, np.nan, T)
    a.pcolormesh(x, z, np.where(m == 20, 1, np.nan), cmap='Greys', vmin=0, vmax=8, shading='auto')
    cs = a.contour(x, z, T, levels=lev, colors='#08306b', linewidths=1.1)
    a.clabel(cs, fmt='%d', fontsize=7)
    a.set_title(t, fontsize=10, loc='left'); a.set_xlabel('x (km)')
    a.set_ylim(0, NY * dy); a.set_aspect(0.25)
    if i == 0: a.set_ylabel('height above the bottom (km)')
a = fig.add_subplot(gs[3])
cols = {'a_cols': '#bdbdbd', 'c3_side1': '#08306b', 's_2My_2k': '#e6550d'}
for d, t in cases:
    T = rec(d, 'TEMP', 1)[NZ // 2, :, NX // 2]; r = m[:, NX // 2] != 20
    a.plot(T[r], z[r], color=cols[d], lw=1.8, label=t)
a.set_xlabel('temperature, center column (°C)'); a.legend(fontsize=8, frameon=False, loc='upper right')
a.set_ylim(0, NY * dy); a.grid(color='#eeeeee')
for s in ('top', 'right'): a.spines[s].set_visible(False)
fig.suptitle('Starting geotherm under a 4.5 km cone: isotherms every 100 °C (air in gray)', fontsize=11)
fig.tight_layout(rect=(0, 0, 1, 0.95)); fig.savefig('fig_relief.png', dpi=130)
