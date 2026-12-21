"""fig_caldera.py: caldera sediment examples (cal_examples.sh, 2026-12-20): 18 x 18 km, 225 m cells, a 6 x 6 x 2 km
mush body (top 4 km deep) fed by sills, explosive eruptions closed roof down, 100 kyr.
fig_caldera_sections.png: x-depth sections through the center at 100 kyr (materials, sediment, isotherms).
fig_caldera_maps.png: plan maps of the ground and the rock top (basement) relative to the starting ground.
fig_caldera_compare.png: no sediment before (v1: per-column collapse) and now (block collapse); half fill with the local Airy
sediment load (v2_airy) and now (Te 0: the sediment load on a SEDIMENT_TE_MIN 1 km plate).
Roughness printed: in the caldera block (the 27 x 27 columns of the eruption zone), the std of the ground and the largest step between
x-z neighbors, for the ground and the rock top.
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
CASES = [('cal_none', 'no sediment', '#555555'), ('cal_half', 'fill 0.5, Te 0 (1 km sediment plate)', '#d95f02'),
         ('cal_half_te10', 'fill 0.5, Te 10 km', '#1b9e77'), ('cal_full_te10', 'fill 1, Te 10 km', '#7570b3')]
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
def load(d):
    M = np.rint(records(d + '/COMPOSITION')[-1]).astype(int); T = records(d + '/TEMP')[-1]
    try: S = np.rint(records(d + '/SEDIMENT')[-1]).astype(int)
    except FileNotFoundError: S = np.zeros_like(M)
    return M, T, S
def section(a, M, T, S, lab):
    m2 = M[:, :, K].copy(); m2[m2 == 20] = 0
    a.pcolormesh(np.arange(NX + 1) * D, (J0 - np.arange(NY + 1) + 0.5) * D, midx(m2, S[:, :, K]).T, cmap=cmap, norm=norm)
    cs = a.contour(x, (J0 - np.arange(NY)) * D, np.ma.masked_where(m2 == 0, T[:, :, K]).T, levels=[100, 200, 400, 600, 800], colors='#333', linewidths=0.6)
    a.clabel(cs, fmt='%d', fontsize=6); a.axhline(0, color='#888', lw=0.8, ls=':')
    a.set_xlim(2, 16); a.set_ylim(9, -0.6); a.set_title(lab, loc='left', fontsize=9)
CAL = np.zeros((NX, NZ), bool); CAL[26:53, 26:53] = True   # the caldera block (eruption zone, 6 x 6 km); the wall and the flexural moat outside are left out
def rough(M, S):
    g = ground(M); ns = np.zeros_like(g)          # sediment rows on top of each column
    for i in range(NX):
        for k in range(NZ):
            j = g[i, k]
            while j >= 0 and S[i, j, k] == 1 and M[i, j, k] == 6: ns[i, k] += 1; j -= 1
    out = []
    for h in (g, g - ns):
        cal = CAL
        st = np.std(h[cal]) * D if cal.any() else 0.0
        dx = np.abs(np.diff(h, axis=0))[cal[1:] & cal[:-1]]; dz = np.abs(np.diff(h, axis=1))[cal[:, 1:] & cal[:, :-1]]
        out.append((st, max(dx.max(initial=0), dz.max(initial=0)) * D, np.mean(np.r_[dx, dz]) * D if dx.size + dz.size else 0.0))
    return out, g, ns
fig, ax = plt.subplots(2, 2, figsize=(13, 7.5), sharex=True, sharey=True); ax = ax.ravel()
res = {}
for a, (d, lab, c) in zip(ax, CASES):
    M, T, S = load(d); section(a, M, T, S, lab)
    m2 = M[:, :, K].copy(); m2[m2 == 20] = 0
    g = ground(M); sed = ((S == 1) & (M == 6)).sum(axis=1)
    res[d] = (g, sed, M, T, S)
for a in ax[2:]: a.set_xlabel('x (km)')
for a in ax[::2]: a.set_ylabel('depth below the starting ground (km)')
fig.legend([Patch(color=cols[i], ec='#999') for i in (8, 1, 2, 6, 7)], ['sediment', 'material 6', 'material 5', 'material 2 (sills)', 'material 11 (mush)'],
           loc='lower center', ncol=5, fontsize=8, frameon=False)
fig.suptitle('Caldera after 100 kyr (block collapse, lowest-first fill): section through the center (z = 9 km); dotted: starting ground; isotherms (C)', x=0.01, ha='left', fontsize=10)
fig.tight_layout(rect=(0, 0.04, 1, 0.96)); fig.savefig('fig_caldera_sections.png', dpi=120)
# before / after
fig, ax = plt.subplots(2, 2, figsize=(13, 7.5), sharex=True, sharey=True)
for r, (d, old, lb0, lb1) in enumerate([('cal_none', 'v1/', 'before (per-column collapse and fill): no sediment', 'now (block collapse): no sediment'),
                                        ('cal_half', 'v2_airy/', 'lowest-first fill, local Airy load: fill 0.5, Te 0', 'now (sediment load on a 1 km plate): fill 0.5, Te 0')]):
    M, T, S = load(old + d); section(ax[r, 0], M, T, S, lb0)
    M, T, S = load(d); section(ax[r, 1], M, T, S, lb1)
for a in ax[1]: a.set_xlabel('x (km)')
for a in ax[:, 0]: a.set_ylabel('depth below the starting ground (km)')
fig.legend([Patch(color=cols[i], ec='#999') for i in (8, 1, 2, 6, 7)], ['sediment', 'material 6', 'material 5', 'material 2 (sills)', 'material 11 (mush)'],
           loc='lower center', ncol=5, fontsize=8, frameon=False)
fig.suptitle('Caldera after 100 kyr, before and after the changes: section at z = 9 km', x=0.01, ha='left', fontsize=10)
fig.tight_layout(rect=(0, 0.04, 1, 0.96)); fig.savefig('fig_caldera_compare.png', dpi=120)
# maps
fig, ax = plt.subplots(2, 4, figsize=(15, 7.4))
RO = {}
for j, (d, lab, c) in enumerate(CASES):
    M, S = res[d][2], res[d][4]; RO[d], g, ns = rough(M, S)
    for r, (h, nm) in enumerate([(g, 'ground'), (g - ns, 'rock top')]):
        im = ax[r, j].pcolormesh(np.arange(NX + 1) * D, np.arange(NZ + 1) * D, ((h - J0) * D).T, cmap='Greys_r', vmin=-5, vmax=0)
        ax[r, j].set_title(f'{lab}: {nm}', loc='left', fontsize=7.5)
fig.colorbar(im, ax=ax, shrink=0.6, label='elevation relative to the starting ground (km)')
for a in ax.ravel():
    a.set_aspect('equal'); a.set_xlim(3, 15); a.set_ylim(3, 15)
for a in ax[1]: a.set_xlabel('x (km)')
for a in ax[:, 0]: a.set_ylabel('z (km)')
fig.savefig('fig_caldera_maps.png', dpi=120)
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
    for nm, (st, mx, mn) in zip(('ground', 'rock top'), RO[d]):
        rv = rough(*[load('v1/' + d)[i] for i in (0, 2)])[0][0 if nm == 'ground' else 1]
        print(f'      {nm:8s} roughness in the caldera: std {st:.2f} km, neighbor step mean {mn:.2f} max {mx:.2f} km'
              f'   (before: std {rv[0]:.2f}, step mean {rv[2]:.2f} max {rv[1]:.2f})')
        if d == 'cal_half':
            ra = rough(*[load('v2_airy/' + d)[i] for i in (0, 2)])[0][0 if nm == 'ground' else 1]
            print(f'               local Airy load (v2_airy): std {ra[0]:.2f}, step mean {ra[2]:.2f} max {ra[1]:.2f}')
    jc = g[NX // 2, K]; print('      center T (C) at 1, 2, 4 km below the starting ground:', [round(float(T[NX // 2, J0 - int(round(z / D)), K])) for z in (1, 2, 4)])
ax[0].set_xlabel('time (kyr)'); ax[0].set_ylabel('elevation (km, from the starting ground)')
ax[0].set_title('center column: ground (solid) and basement (dashed)', loc='left', fontsize=9); ax[0].legend(fontsize=7, frameon=False)
ax[1].set_xlabel('time (kyr)'); ax[1].set_ylabel('melt erupted (km3)'); ax[1].set_title('cumulative erupted melt', loc='left', fontsize=9)
ax[1].legend(fontsize=7, frameon=False, loc='lower right')
for a in ax:
    a.grid(color='#eeeeee', lw=0.6)
    for sp in ('top', 'right'): a.spines[sp].set_visible(False)
fig.tight_layout(); fig.savefig('fig_caldera_time.png', dpi=120)
