"""fig_flex.py: flexural isostasy of a rift neck (flex_examples.sh, 2026-12-20).
fig_flex_profiles.png: after 4 Myr across x (middle K), for elastic thickness Te 0 (local Airy), 5, 15, 30 km:
ground elevation, Moho depth (below the starting ground) and crustal thickness.
fig_flex_sections.png: x-depth sections after 4 Myr (materials, isotherms, Moho and upper/lower crust boundary at
the start (gray) and end (black)) for Te 0, 15 and 30 km and the narrow-mantle rift with Te 15 km."""
import numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap, BoundaryNorm
from matplotlib.patches import Patch
NX, NY, NZ, DX, DY = 150, 255, 4, 1000.0, 225.0
J0 = 235
def records(f):
    b = open(f, 'rb').read(); out = []; i = 0
    while i < len(b):
        L = int.from_bytes(b[i:i + 4], 'big'); a = np.frombuffer(b[i + 4:i + 4 + L], '>f8')
        out.append(a.reshape(NZ, NY, NX).transpose(2, 1, 0)); i += L + 8
    return out
def prof(d): return np.loadtxt(f'{d}/TECTONICS_PROFILE', comments='#', ndmin=2)
def depth(row): return (J0 - row) * DY / 1e3
x = (np.arange(NX) + 0.5) * DX / 1e3
SER = [('fx_te0', 'Te 0 (Airy)', '#c6dbef'), ('fx_te5', 'Te 5 km', '#6baed6'),
       ('fx_te15', 'Te 15 km', '#2171b5'), ('fx_te30', 'Te 30 km', '#08306b')]
fig, ax = plt.subplots(1, 3, figsize=(14, 3.8))
for d, lab, c in SER:
    p = prof(d); q = p[p[:, 0] == p[:, 0].max()]
    ax[0].plot(x, (q[:, 7] - J0) * DY / 1e3, color=c, lw=1.8, drawstyle='steps-mid', label=lab)
    ax[1].plot(x, depth(q[:, 8] + 0.5), color=c, lw=1.8, drawstyle='steps-mid', label=lab)
    ax[2].plot(x, (q[:, 4] + q[:, 5]) * DY / 1e3, color=c, lw=1.8, drawstyle='steps-mid', label=lab)
for a, t, yl in zip(ax, ('ground elevation (change from the start)', 'Moho depth below the starting ground', 'crustal thickness'),
                    ('elevation (km)', 'depth (km)', 'thickness (km)')):
    a.set_title(t, loc='left', fontsize=9); a.set_ylabel(yl); a.set_xlabel('x (km)'); a.grid(color='#eeeeee', lw=0.6)
    for sp in ('top', 'right'): a.spines[sp].set_visible(False)
ax[1].invert_yaxis(); ax[0].legend(fontsize=8, frameon=False)
fig.suptitle('Rift neck (Gaussian zones 15 km in every layer, 5 mm/yr, 4 Myr): local vs flexural isostasy', x=0.01, ha='left', fontsize=10)
fig.tight_layout(rect=(0, 0, 1, 0.95)); fig.savefig('fig_flex_profiles.png', dpi=120)
codes = [0, 6, 5, 4, 3, 7]; cols = ['#ffffff', '#f6e8c3', '#dfc27d', '#bf812d', '#8c510a', '#80cdc1']
cmap = ListedColormap(cols); norm = BoundaryNorm(np.arange(len(codes) + 1) - 0.5, len(codes))
def midx(m):
    o = np.zeros(m.shape, int)
    for i, c in enumerate(codes): o[m == c] = i
    return o
CASES = [('fx_te0', 'same zone in every layer (15/15/15 km), Te 0 (local Airy)'),
         ('fx_te15', 'same zone in every layer (15/15/15 km), Te 15 km'),
         ('fx_te30', 'same zone in every layer (15/15/15 km), Te 30 km'),
         ('fx_narrow15', 'mantle zone narrower than the crust\'s (20/20/8 km), Te 15 km')]
fig, ax = plt.subplots(len(CASES), 1, figsize=(13, 3.1 * len(CASES)), sharex=True)
for a, (d, lab) in zip(ax, CASES):
    T = records(f'{d}/TEMP')[-1][:, :, 1]; M = np.rint(records(f'{d}/COMPOSITION')[-1][:, :, 1]).astype(int)
    a.pcolormesh(np.arange(NX + 1) * DX / 1e3, depth(np.arange(NY + 1) + 0.5), midx(M).T, cmap=cmap, norm=norm)
    cs = a.contour(x, depth(np.arange(NY) + 1), np.ma.masked_where(M == 0, T).T, levels=np.arange(200, 1400, 200),
                   colors='#333333', linewidths=0.7)
    a.clabel(cs, fmt='%d', fontsize=6)
    p = prof(d)
    for s, col in ((0, '#888888'), (p[:, 0].max(), 'k')):
        q = p[p[:, 0] == s]
        a.plot(q[:, 3] / 1e3, depth(q[:, 7] - q[:, 4] + 0.5), color=col, ls='--', lw=1.1)
        a.plot(q[:, 3] / 1e3, depth(q[:, 8] + 0.5), color=col, lw=1.3)
    a.set_ylim(depth(0.5), -4.5); a.set_ylabel('depth (km)')
    a.set_title(lab + ', 5 mm/yr, 4 Myr', loc='left', fontsize=9)
ax[-1].set_xlabel('x (km)')
fig.legend([Patch(color=c, ec='#999') for c in cols[1:]] + [plt.Line2D([], [], color='k', ls='--'), plt.Line2D([], [], color='k'),
           plt.Line2D([], [], color='#888888')],
           ['material 6', 'material 5', 'material 4', 'material 3', 'mantle (7)', 'upper/lower crust boundary', 'Moho', 'start'],
           loc='lower center', ncol=8, fontsize=8, frameon=False)
fig.suptitle('Rift neck with flexural isostasy: sections through the middle after 4 Myr, isotherms (C)', x=0.01, ha='left', fontsize=10)
fig.tight_layout(rect=(0, 0.03, 1, 0.97)); fig.savefig('fig_flex_sections.png', dpi=120)
