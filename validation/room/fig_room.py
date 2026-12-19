"""fig_room.py -- x-y section of the final material at the center z of four room_run.sh runs."""
import sys
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap, BoundaryNorm

def section(d):
    L = open(f'{d}/INPUT').read().split('\n')
    nx, ny, nz = int(L[1]), int(L[3]), int(L[5])
    b = open(f'{d}/COMPOSITION', 'rb').read(); n = nx * ny * nz
    m = np.frombuffer(b[4:4 + 8 * n], '>f8').reshape((nz, ny, nx))
    return m[nz // 2]          # (ny, nx)

runs = [('r_down', 'down'), ('r_up40', 'up'), ('r_mix', 'up 0.5 + down 0.5'), ('r_side', 'side (x)')]
codes = [1, 2, 3, 4, 5, 6, 20]
names = ['1 amphibolite', '2 mantle and sills', '3', '4', '5', '6', 'air']
cols = ['#8c8c8c', '#c0392b', '#a6a6a6', '#bfbfbf', '#d4d4d4', '#e6e6e6', '#ffffff']
cmap = ListedColormap(cols); norm = BoundaryNorm([0.5, 1.5, 2.5, 3.5, 4.5, 5.5, 6.5, 25], cmap.N)
fig, ax = plt.subplots(1, 4, figsize=(13, 5.2), sharey=True)
for a, (d, t) in zip(ax, runs):
    s = section(d)
    ny, nx = s.shape
    a.imshow(s, origin='lower', cmap=cmap, norm=norm, extent=[0, nx * 0.225, 0, ny * 0.225], aspect='auto',
             interpolation='nearest')
    a.set_title(t, fontsize=11); a.set_xlabel('x (km)')
    for sp in ('top', 'right'):
        a.spines[sp].set_visible(False)
ax[0].set_ylabel('height above the bottom (km)')
h = [plt.Rectangle((0, 0), 1, 1, fc=c, ec='#666666', lw=0.5) for c in cols]
fig.legend(h, names, loc='lower center', ncol=7, frameon=False, fontsize=9)
fig.tight_layout(rect=(0, 0.07, 1, 1))
fig.savefig('fig_room.png', dpi=150)
