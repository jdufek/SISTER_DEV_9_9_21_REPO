"""fig_erupt.py -- step 6 eruption tests (erupt_run.sh, 20 air rows): for each run, row 1 the final material in the
x-y section through the center (z = 40), row 2 the final temperature there, row 3 the plan view of the ground
change (rows, MOHO_MAP JSRF minus the starting ground). All zoomed on the eruption zone."""
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap, BoundaryNorm, TwoSlopeNorm

runs = [('e_floor', 'floor up'), ('e_roof', 'roof down (default)'), ('e_side', 'sides in'),
        ('e_mix', 'mix 1/3 each'), ('e_eff', 'roof down + effusive')]
nx = ny0 = nz = 80; nair = 20; ny = ny0 + nair; dy = 0.5625; n = nx * ny * nz; rec = 8 * n + 8
I1, I2, J1 = 28, 52, 56            # zoom: x cells I1..I2, rows J1..ny (1-based)

def last(d, f):
    b = open(f'{d}/{f}', 'rb').read(); m = len(b) // rec
    return np.frombuffer(b[(m - 1) * rec + 4:(m - 1) * rec + 4 + 8 * n], '>f8').reshape((nz, ny, nx))

def ground(d):
    g = np.zeros((nz, nx))
    for l in open(f'{d}/MOHO_MAP'):
        if not l.startswith('#'):
            v = l.split(); g[int(v[1]) - 1, int(v[0]) - 1] = int(v[2]) - ny0
    return g

codes = [2, 3, 4, 5, 6, 7, 11, 20]
names = ['2 sill basalt', '3 plutons', '4 metavolcanics', '5', '6 neovolcanics', '7 mantle', '11 lava / mush', '20 air']
cols = ['#b2182b', '#7f7f7f', '#a3a3a3', '#c4c4c4', '#dedede', '#3f3f3f', '#f28e2b', '#eaf3fb']
cmap = ListedColormap(cols); norm = BoundaryNorm([1.5, 2.5, 3.5, 4.5, 5.5, 6.5, 8, 15, 25], cmap.N)
ext = [(I1 - 1) * dy, I2 * dy, (J1 - 1 - ny0) * dy, nair * dy]     # y: height above the starting ground (km)
fig, ax = plt.subplots(3, len(runs), figsize=(15, 10.5), gridspec_kw={'height_ratios': [1.25, 1.25, 1]})
gn = TwoSlopeNorm(vcenter=0, vmin=-4, vmax=4)
for c, (d, t) in enumerate(runs):
    m = last(d, 'COMPOSITION')[nz // 2, J1 - 1:, I1 - 1:I2]
    T = last(d, 'TEMP')[nz // 2, J1 - 1:, I1 - 1:I2]
    a = ax[0, c]
    a.imshow(m, origin='lower', cmap=cmap, norm=norm, extent=ext, aspect='auto', interpolation='nearest')
    a.axhline(0, color='#333333', lw=0.6, ls=':')
    a.set_title(t, fontsize=11)
    a = ax[1, c]
    Tm = np.ma.masked_where(m == 20, T)
    im = a.imshow(Tm, origin='lower', cmap='OrRd', vmin=0, vmax=1250, extent=ext, aspect='auto',
                  interpolation='nearest')
    a.set_facecolor('#eaf3fb'); a.axhline(0, color='#333333', lw=0.6, ls=':')
    g = ground(d)[I1 - 1:I2, I1 - 1:I2]
    a = ax[2, c]
    ig = a.imshow(g, origin='lower', cmap='RdBu_r', norm=gn, extent=[(I1 - 1) * dy, I2 * dy] * 2, aspect='equal',
                  interpolation='nearest')
    a.set_xlabel('x (km)')
    a.text(0.02, 0.97, f'ground change {int(g.min())}..{int(g.max())} rows', transform=a.transAxes, va='top',
           fontsize=8.5, color='#333333')
    for r in range(3):
        for sp in ('top', 'right'):
            ax[r, c].spines[sp].set_visible(False)
        if c:
            ax[r, c].set_yticklabels([])
ax[0, 0].set_ylabel('height above the starting ground (km)')
ax[1, 0].set_ylabel('height above the starting ground (km)')
ax[2, 0].set_ylabel('z (km)')
h = [plt.Rectangle((0, 0), 1, 1, fc=c, ec='#666666', lw=0.5) for c in cols]
fig.legend(h, names, loc='upper center', ncol=8, frameon=False, fontsize=9, bbox_to_anchor=(0.5, 0.995))
cb = fig.colorbar(im, ax=ax[1, :], fraction=0.015, pad=0.01); cb.set_label('T (°C)')
cb = fig.colorbar(ig, ax=ax[2, :], fraction=0.015, pad=0.01); cb.set_label('ground change (rows of 562.5 m)')
fig.suptitle('Eruption room tests (n_er, 150 steps, 33 eruptions, 6 km³): section z = 22.5 km and plan view of the ground',
             y=0.955, fontsize=11)
fig.subplots_adjust(left=0.06, right=0.9, top=0.92, bottom=0.05, hspace=0.25, wspace=0.08)
fig.savefig('fig_erupt.png', dpi=140)
