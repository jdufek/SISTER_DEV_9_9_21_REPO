"""fig_caldera.py: caldera sediment examples (cal_examples.sh, 2026-12-20): 18 x 18 km, 225 m cells, a 6 x 6 x 2 km
mush body (top 4 km deep) fed by sills, explosive eruptions closed roof down, 100 kyr.
fig_caldera_sections.png: x-depth sections through the center at 100 kyr (materials, sediment, isotherms).
fig_caldera_maps.png: plan maps of the ground change (no sediment) and sediment thickness (fills).
fig_caldera_time.png: center column ground and basement vs time; cumulative erupted melt."""
import numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap, BoundaryNorm
from matplotlib.patches import Patch
NX, NY, NZ, D, J0 = 80, 255, 80, 0.225, 244
def records(f):
    b = open(f, 'rb').read(); out = []; i = 0
    while i < len(b):
        L = int.from_bytes(b[i:i + 4], 'big'); a = np.frombuffer(b[i + 4:i + 4 + L], '>f8')
        out.append(a.reshape(NZ, NY, NX).transpose(2, 1, 0)); i += L + 8
    return out
CASES = [('cal_none', 'no sediment', '#555555'), ('cal_half', 'fill 0.5, 0.02 m/yr, local Airy', '#d95f02'),
         ('cal_half_te10', 'fill 0.5, 0.02 m/yr, flexure Te 10 km', '#1b9e77'), ('cal_full_te10', 'fill 1, 0.02 m/yr, flexure Te 10 km', '#7570b3')]
codes = [0, 6, 5, 4, 3, 7, 2, 11, 99]
cols = ['#ffffff', '#f6e8c3', '#dfc27d', '#bf812d', '#8c510a', '#80cdc1', '#35978f', '#d6604d', '#7570b3']
cmap = ListedColormap(cols); norm = BoundaryNorm(np.arange(len(codes) + 1) - 0.5, len(codes))
def midx(m, s):
    out = np.zeros(m.shape, int)
    for i, c in enumerate(codes): out[m == c] = i
    out[(s == 1) & (m == 6)] = len(codes) - 1
    return out
ground = lambda M: NY - 1 - np.argmax(M[:, ::-1, :] != 20, axis=1)   # top non-air row (0-based) per (x, z)
x = (np.arange(NX) + 0.5) * D; K = NZ // 2
fig, ax = plt.subplots(2, 2, figsize=(13, 7.5), sharex=True, sharey=True); ax = ax.ravel()
res = {}
for a, (d, lab, c) in zip(ax, CASES):
    M = np.rint(records(d + '/COMPOSITION')[-1]).astype(int); T = records(d + '/TEMP')[-1]
    try: S = np.rint(records(d + '/SEDIMENT')[-1]).astype(int)
    except FileNotFoundError: S = np.zeros_like(M)
    m2 = M[:, :, K].copy(); m2[m2 == 20] = 0
    a.pcolormesh(np.arange(NX + 1) * D, (J0 - np.arange(NY + 1) + 0.5) * D, midx(m2, S[:, :, K]).T, cmap=cmap, norm=norm)
    cs = a.contour(x, (J0 - np.arange(NY)) * D, np.ma.masked_where(m2 == 0, T[:, :, K]).T, levels=[100, 200, 400, 600, 800], colors='#333', linewidths=0.6)
    a.clabel(cs, fmt='%d', fontsize=6); a.axhline(0, color='#888', lw=0.8, ls=':')
    a.set_xlim(2, 16); a.set_ylim(9, -0.6); a.set_title(lab, loc='left', fontsize=9)
    g = ground(M); sed = ((S == 1) & (M == 6)).sum(axis=1)
    res[d] = (g, sed, M, T, S)
for a in ax[2:]: a.set_xlabel('x (km)')
for a in ax[::2]: a.set_ylabel('depth below the starting ground (km)')
fig.legend([Patch(color=cols[i], ec='#999') for i in (8, 1, 2, 6, 7)], ['sediment', 'material 6', 'material 5', 'material 2 (sills)', 'material 11 (mush)'],
           loc='lower center', ncol=5, fontsize=8, frameon=False)
fig.suptitle('Caldera after 100 kyr: section through the center (z = 9 km); dotted: starting ground; isotherms (C)', x=0.01, ha='left', fontsize=10)
fig.tight_layout(rect=(0, 0.04, 1, 0.96)); fig.savefig('fig_caldera_sections.png', dpi=120)
# maps
fig, ax = plt.subplots(1, 4, figsize=(15, 3.9))
g0 = res['cal_none'][0]
im = ax[0].pcolormesh(np.arange(NX + 1) * D, np.arange(NZ + 1) * D, ((g0 - J0) * D).T, cmap='Greys_r', vmin=-2.5, vmax=0)
fig.colorbar(im, ax=ax[0], shrink=0.8, label='ground change (km)'); ax[0].set_title('no sediment: ground change', loc='left', fontsize=9)
for a, (d, lab, c) in zip(ax[1:], CASES[1:]):
    im = a.pcolormesh(np.arange(NX + 1) * D, np.arange(NZ + 1) * D, (res[d][1] * D).T, cmap='Purples', vmin=0, vmax=1.5)
    fig.colorbar(im, ax=a, shrink=0.8, label='sediment (km)'); a.set_title(lab, loc='left', fontsize=8)
for a in ax:
    a.set_aspect('equal'); a.set_xlim(3, 15); a.set_ylim(3, 15); a.set_xlabel('x (km)')
ax[0].set_ylabel('z (km)')
fig.tight_layout(); fig.savefig('fig_caldera_maps.png', dpi=120)
# time series
fig, ax = plt.subplots(1, 2, figsize=(13, 4.2))
print('caldera examples at 100 kyr:')
for d, lab, c in CASES:
    e = np.loadtxt(d + '/ERUPTION_REMOVED', comments='#', ndmin=2)
    ax[1].plot(e[:, 0] * 50 / 1e3, np.cumsum(e[:, 5]) / 1e9, color=c, lw=1.6, label=lab, drawstyle='steps-post')
    if d != 'cal_none':
        s = np.loadtxt(d + '/SEDIMENT_INFO', comments='#'); t = s[:, 1] / 1e3
        ax[0].plot(t, (s[:, 4] - 1 - J0) * D, color=c, lw=1.8, label=lab)
        ax[0].plot(t, (s[:, 4] - 1 - s[:, 3] - J0) * D, color=c, lw=1.1, ls='--')
        sl = s[-1]
    g, sed, M, T, S = res[d]
    dep = (J0 - g) * D; cal = dep > 0.01
    line = f'  {d:14s} erupted {e[:, 5].sum() / 1e9:6.1f} km3 in {len(e)} eruptions; floor below start: max {dep.max():.2f} km, area {cal.sum() * D * D:.1f} km2'
    if d != 'cal_none':
        line += f'; sediment {sed.sum() * D ** 3:.1f} km3, thickest {sed.max() * D:.2f} km; grains {sl[7]:.3f} = {sl[8]:.3f} km3; rows removed {int(sl[9])}'
    print(line)
    jc = g[NX // 2, K]; print('      center T (C) at 1, 2, 4 km below the starting ground:', [round(float(T[NX // 2, J0 - int(round(z / D)), K])) for z in (1, 2, 4)])
ax[0].set_xlabel('time (kyr)'); ax[0].set_ylabel('elevation (km, from the starting ground)')
ax[0].set_title('center column: ground (solid) and basement (dashed)', loc='left', fontsize=9); ax[0].legend(fontsize=7, frameon=False)
ax[1].set_xlabel('time (kyr)'); ax[1].set_ylabel('melt erupted (km3)'); ax[1].set_title('cumulative erupted melt', loc='left', fontsize=9)
ax[1].legend(fontsize=7, frameon=False, loc='lower right')
for a in ax:
    a.grid(color='#eeeeee', lw=0.6)
    for sp in ('top', 'right'): a.spines[sp].set_visible(False)
fig.tight_layout(); fig.savefig('fig_caldera_time.png', dpi=120)
