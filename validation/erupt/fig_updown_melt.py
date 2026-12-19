"""fig_updown_melt.py -- melt in u_ud_roof_f (u_ud_roof rerun with a writeout every 20 steps = 1 kyr; identical
physics). Top: melt volume through time in the intrusion zone (rows above 20, columns 33..47 in x and z) and at the
base of the crust (rows 2..10); erupted melt per kyr. Middle: the four snapshots with the most melt in the zone
(material, temperature, melt fraction; section z = 40). Bottom: the largest temperature and melt fraction reached at
any snapshot in the section."""
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap, BoundaryNorm

d = 'u_ud_roof_f'
nx, nz, ny0, nair = 80, 80, 80, 40; ny = ny0 + nair; dy = 0.5625; n = nx * ny * nz; rec = 8 * n + 8
cv = (562.5 ** 3) / 1e9                              # km3 per cell
I1, I2, J1, J2 = 25, 56, 50, 90
ext = [(I1 - 1) * dy, I2 * dy, (J1 - 1 - ny0) * dy, (J2 - ny0) * dy]
F = open(f'{d}/MELT_FRACTION', 'rb').read(); T = open(f'{d}/TEMP', 'rb').read(); C = open(f'{d}/COMPOSITION', 'rb').read()
nr = len(F) // rec
get = lambda b, r: np.frombuffer(b[r * rec + 4:r * rec + 4 + 8 * n], '>f8').reshape((nz, ny, nx))
t = np.arange(1, nr + 1) * 20 * 50 / 1000            # kyr
zone, base, fmax, tmax, secs = [], [], None, None, []
for r in range(nr):
    f = get(F, r); tt = get(T, r + 1); m = get(C, r)
    zone.append(f[32:47, 19:, 32:47].sum() * cv); base.append(f[:, 1:10, :].sum() * cv)
    sf, st, sm = f[nz // 2, J1 - 1:J2, I1 - 1:I2], tt[nz // 2, J1 - 1:J2, I1 - 1:I2], m[nz // 2, J1 - 1:J2, I1 - 1:I2]
    fmax = sf if fmax is None else np.maximum(fmax, sf); tmax = st if tmax is None else np.maximum(tmax, np.where(sm == 20, 0, st))
    secs.append((sm, st, sf))
zone = np.array(zone); base = np.array(base)
et = np.loadtxt(f'{d}/ERUPTION_TIME') * 50 / 1000; ev = np.loadtxt(f'{d}/ERUPTION_VOLUME') / 1e9

cols = ['#b2182b', '#7f7f7f', '#a3a3a3', '#c4c4c4', '#dedede', '#3f3f3f', '#f28e2b', '#eaf3fb']
names = ['2 sill basalt', '3 plutons', '4 metavolcanics', '5', '6 neovolcanics', '7 mantle', '11 mush', '20 air']
cmap = ListedColormap(cols); norm = BoundaryNorm([1.5, 2.5, 3.5, 4.5, 5.5, 6.5, 8, 15, 25], cmap.N)
fig = plt.figure(figsize=(16, 13.5))
gs = fig.add_gridspec(4, 5, height_ratios=[0.8, 1, 1, 1], hspace=0.42, wspace=0.08)
ink = '#5b3a8c'
a = fig.add_subplot(gs[0, 0:2]); a.plot(t, zone, color=ink, lw=2)
a.set_title('melt in the intrusion zone (km³)', fontsize=10, loc='left'); a.set_xlabel('time (kyr)')
a = fig.add_subplot(gs[0, 2:4]); a.plot(t, base, color='#7f7f7f', lw=2)
a.set_title('melt at the base of the crust, rows 2-10, whole domain (km³)', fontsize=10, loc='left'); a.set_xlabel('time (kyr)')
a = fig.add_subplot(gs[0, 4]); h, e = np.histogram(et, bins=np.arange(0, 76, 1), weights=ev)
a.bar(e[:-1] + 0.5, h, width=0.8, color='#d1495b'); a.set_title('erupted melt per kyr (km³)', fontsize=10, loc='left')
a.set_xlabel('time (kyr)')
for a in fig.axes:
    for sp in ('top', 'right'):
        a.spines[sp].set_visible(False)
top = np.sort(np.argsort(zone)[-4:])
for c, r in enumerate(top):
    sm, st, sf = secs[r]
    ax = [fig.add_subplot(gs[k, c]) for k in (1, 2, 3)]
    ax[2].set_xlabel('x (km)')
    ax[0].imshow(sm, origin='lower', cmap=cmap, norm=norm, extent=ext, aspect='auto', interpolation='nearest')
    ax[0].set_title(f'{t[r]:.0f} kyr: zone melt {zone[r]:.2f} km³', fontsize=10)
    it = ax[1].imshow(np.ma.masked_where(sm == 20, st), origin='lower', cmap='OrRd', vmin=0, vmax=1250, extent=ext,
                      aspect='auto', interpolation='nearest')
    im = ax[2].imshow(np.ma.masked_where(sm == 20, sf), origin='lower', cmap='Purples', vmin=0, vmax=1, extent=ext,
                      aspect='auto', interpolation='nearest')
    for a in ax:
        a.set_facecolor('#eaf3fb'); a.axhline(0, color='#333333', lw=0.6, ls=':')
        if c:
            a.set_yticklabels([])
        for sp in ('top', 'right'):
            a.spines[sp].set_visible(False)
    if c == 0:
        for a, l in zip(ax, ['material', 'temperature', 'melt fraction']):
            a.set_ylabel(f'{l}\nheight (km)')
ax = [fig.add_subplot(gs[k, 4]) for k in (2, 3)]
ax[1].set_xlabel('x (km)')
ax[0].imshow(np.ma.masked_where(tmax == 0, tmax), origin='lower', cmap='OrRd', vmin=0, vmax=1250, extent=ext,
             aspect='auto', interpolation='nearest'); ax[0].set_title('highest T, any snapshot', fontsize=10)
ax[1].imshow(fmax, origin='lower', cmap='Purples', vmin=0, vmax=1, extent=ext, aspect='auto', interpolation='nearest')
ax[1].set_title('highest melt fraction, any snapshot', fontsize=10)
for a in ax:
    a.set_facecolor('#eaf3fb'); a.set_yticklabels([]); a.axhline(0, color='#333333', lw=0.6, ls=':')
    for sp in ('top', 'right'):
        a.spines[sp].set_visible(False)

y0 = ax[1].get_position().y0
h = [plt.Rectangle((0, 0), 1, 1, fc=c, ec='#666666', lw=0.5) for c in cols]
fig.legend(h, names, loc='upper center', ncol=8, frameon=False, fontsize=9, bbox_to_anchor=(0.5, y0 - 0.035))
cax1 = fig.add_axes([0.22, y0 - 0.085, 0.22, 0.01]); fig.colorbar(it, cax=cax1, orientation='horizontal').set_label('T (°C)')
cax2 = fig.add_axes([0.56, y0 - 0.085, 0.22, 0.01]); fig.colorbar(im, cax=cax2, orientation='horizontal').set_label('melt fraction')
fig.suptitle('Sills up 0.5 + down 0.5, eruptions roof down: melt (snapshots every 1 kyr; sections z = 22.5 km, '
             'height above the starting ground)', y=0.915, fontsize=11)
fig.savefig('fig_updown_melt.png', dpi=120, bbox_inches='tight')
print('zone melt max %.3f km3 at %.0f kyr; mean %.3f; snapshots with zone melt > 0.01 km3: %d of %d'
      % (zone.max(), t[zone.argmax()], zone.mean(), (zone > 0.01).sum(), nr))
print('base melt %.1f -> %.1f km3' % (base[0], base[-1]))
