"""fig_updown.py -- 1500-step eruption tests (erupt_run.sh with NSTEP=1500 NOUT=300, 40 air rows, explosive,
ERUPT_ROOM 0 1 0): u_ud_roof (SILL_ROOM 1 1 0) and u_d_roof (SILL_ROOM 0 1 0).
fig_updown_time.png: u_ud_roof, x-y section through the center (z = 40) at the 5 writeouts: material,
temperature, melt fraction (MELT_FRACTION = TOTAL_MELT).
fig_updown_compare.png: both runs at the end, and through time the ground of the eruption zone and the
cumulative erupted volume."""
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap, BoundaryNorm

nx, nz, ny0, nair = 80, 80, 80, 40; ny = ny0 + nair; dy = 0.5625; n = nx * ny * nz; rec = 8 * n + 8
I1, I2, J1, J2 = 25, 56, 36, 100          # zoom (1-based cells)
steps = [300, 600, 900, 1200, 1500]; DT = 50.0

def rec_(d, f, r):
    b = open(f'{d}/{f}', 'rb').read()
    return np.frombuffer(b[r * rec + 4:r * rec + 4 + 8 * n], '>f8').reshape((nz, ny, nx))

def snap(d, r):        # r = 0..4 writeouts; TEMP has the record before init_geotherm first
    sl = (nz // 2, slice(J1 - 1, J2), slice(I1 - 1, I2))
    return rec_(d, 'COMPOSITION', r)[sl], rec_(d, 'TEMP', r + 1)[sl], rec_(d, 'MELT_FRACTION', r)[sl]

cols = ['#b2182b', '#7f7f7f', '#a3a3a3', '#c4c4c4', '#dedede', '#3f3f3f', '#f28e2b', '#eaf3fb']
names = ['2 sill basalt', '3 plutons', '4 metavolcanics', '5', '6 neovolcanics', '7 mantle', '11 mush', '20 air']
cmap = ListedColormap(cols); norm = BoundaryNorm([1.5, 2.5, 3.5, 4.5, 5.5, 6.5, 8, 15, 25], cmap.N)
ext = [(I1 - 1) * dy, I2 * dy, (J1 - 1 - ny0) * dy, (J2 - ny0) * dy]

def draw(ax3, m, T, f):
    a = ax3[0]; a.imshow(m, origin='lower', cmap=cmap, norm=norm, extent=ext, aspect='auto', interpolation='nearest')
    a = ax3[1]; it = a.imshow(np.ma.masked_where(m == 20, T), origin='lower', cmap='OrRd', vmin=0, vmax=1200,
                              extent=ext, aspect='auto', interpolation='nearest')
    a = ax3[2]; im = a.imshow(np.ma.masked_where(m == 20, f), origin='lower', cmap='Purples', vmin=0, vmax=1,
                              extent=ext, aspect='auto', interpolation='nearest')
    for a in ax3:
        a.set_facecolor('#eaf3fb'); a.axhline(0, color='#333333', lw=0.6, ls=':')
        for sp in ('top', 'right'):
            a.spines[sp].set_visible(False)
    return it, im

def finish(fig, ax, it, im):
    h = [plt.Rectangle((0, 0), 1, 1, fc=c, ec='#666666', lw=0.5) for c in cols]
    fig.legend(h, names, loc='upper center', ncol=8, frameon=False, fontsize=9, bbox_to_anchor=(0.47, 0.995))
    fig.colorbar(it, ax=ax[1, :], fraction=0.015, pad=0.01).set_label('T (°C)')
    fig.colorbar(im, ax=ax[2, :], fraction=0.015, pad=0.01).set_label('melt fraction')

# --- time evolution of u_ud_roof
fig, ax = plt.subplots(3, 5, figsize=(16, 11), sharex=True, sharey=True)
for c, s in enumerate(steps):
    it, im = draw(ax[:, c], *snap('u_ud_roof', c))
    ax[0, c].set_title(f'{s * DT / 1000:.0f} kyr (step {s})', fontsize=11)
    ax[2, c].set_xlabel('x (km)')
for r, t in enumerate(['material', 'temperature', 'melt fraction']):
    ax[r, 0].set_ylabel(f'{t}\nheight above the starting ground (km)')
finish(fig, ax, it, im)
fig.suptitle('Sills: room up 0.5 + down 0.5; eruptions: roof down. Section z = 22.5 km through the intrusion zone',
             y=0.955, fontsize=11)
fig.subplots_adjust(left=0.07, right=0.9, top=0.92, bottom=0.05, hspace=0.12, wspace=0.06)
fig.savefig('fig_updown_time.png', dpi=130)

# --- comparison at the end and through time
fig = plt.figure(figsize=(16, 11.5))
gs = fig.add_gridspec(3, 4, width_ratios=[1, 1, 0.04, 1.2], hspace=0.14, wspace=0.1)
ax = np.array([[fig.add_subplot(gs[r, c]) for c in range(2)] for r in range(3)])
for c, (d, t) in enumerate([('u_d_roof', 'sills down (default)'), ('u_ud_roof', 'sills up 0.5 + down 0.5')]):
    it, im = draw(ax[:, c], *snap(d, 4))
    ax[0, c].set_title(f'{t}, 75 kyr', fontsize=11); ax[2, c].set_xlabel('x (km)')
    if c:
        for a in ax[:, c]:
            a.set_yticklabels([])
for r, t in enumerate(['material', 'temperature', 'melt fraction']):
    ax[r, 0].set_ylabel(f'{t}\nheight above the starting ground (km)')
h = [plt.Rectangle((0, 0), 1, 1, fc=c, ec='#666666', lw=0.5) for c in cols]
fig.legend(h, names, loc='upper center', ncol=8, frameon=False, fontsize=9, bbox_to_anchor=(0.5, 0.995))
fig.colorbar(it, cax=fig.add_subplot(gs[1, 2])).set_label('T (°C)')
fig.colorbar(im, cax=fig.add_subplot(gs[2, 2])).set_label('melt fraction')
ink = {'u_d_roof': '#2a78b5', 'u_ud_roof': '#d1495b'}
lab = {'u_d_roof': 'sills down', 'u_ud_roof': 'sills up + down'}
g0 = fig.add_gridspec(3, 4, width_ratios=[1, 1, 0.04, 1.2], hspace=0.38, wspace=0.42)
A = [fig.add_subplot(g0[r, 3]) for r in range(3)]
for d in ink:
    g = []
    for r in range(5):
        m = rec_(d, 'COMPOSITION', r)[37:42, :, 37:42]          # the 5 x 5 eruption-zone columns
        g.append(((m != 20).sum(axis=1).mean() - ny0) * dy)
    A[0].plot([0] + [s * DT / 1000 for s in steps], [0] + g, '-o', color=ink[d], lw=2, ms=8, label=lab[d])
    tt = np.loadtxt(f'{d}/ERUPTION_TIME') * DT / 1000; v = np.cumsum(np.loadtxt(f'{d}/ERUPTION_VOLUME')) / 1e9
    A[1].plot(tt, v, color=ink[d], lw=2)
    A[1].text(tt[-1], v[-1], f' {lab[d]}\n {v[-1]:.0f} km³, {len(v)} eruptions', color='#333333', fontsize=9, va='center')
A[0].axhline(0, color='#999999', lw=0.8); A[0].set_ylabel('ground change (km)')
A[0].set_title('mean ground change of the 5 x 5 eruption columns', fontsize=10, loc='left')
A[0].legend(frameon=False, fontsize=9); A[0].set_xlabel('time (kyr)')
A[1].set_title('cumulative erupted melt (km³)', fontsize=10, loc='left'); A[1].set_xlabel('time (kyr)'); A[1].set_xlim(0, 105)
rows = []
for d in ink:
    up = dn = 0
    for l in open(f'{d}/SILL_ROOM_SUMMARY'):
        if l.startswith('cells up down side'):
            up, dn = map(int, l.split()[4:6])
    roof = sum(int(l.split()[3]) for l in open(f'{d}/ERUPT_ROOM_MAP') if not l.startswith('#'))
    rows += [('sill up', up, ink[d]), ('sill down', dn, ink[d]), ('eruption roof', roof, ink[d])]
y = np.arange(len(rows))[::-1]
A[2].barh(y, [r[1] for r in rows], color=[r[2] for r in rows], height=0.6)
A[2].set_yticks(y); A[2].set_yticklabels([r[0] for r in rows], fontsize=9)
for yy, r in zip(y, rows):
    A[2].text(r[1], yy, f' {r[1]}', va='center', fontsize=9, color='#333333')
A[2].set_title('cells moved, whole run (colors as above)', fontsize=10, loc='left')
for a in A:
    for sp in ('top', 'right'):
        a.spines[sp].set_visible(False)
fig.suptitle('Sills down vs up + down, eruptions roof down (1500 steps of 50 yr). Sections z = 22.5 km', y=0.955,
             fontsize=11)
fig.subplots_adjust(left=0.07, right=0.98, top=0.92, bottom=0.05)
fig.savefig('fig_updown_compare.png', dpi=130)
