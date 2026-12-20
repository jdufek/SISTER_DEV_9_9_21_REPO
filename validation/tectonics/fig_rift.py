"""fig_rift.py: localized (rift-neck) extension without intrusions (rift_examples.sh, 2026-12-19).
fig_rift_sections.png: x-depth sections (middle K) after 4 Myr: materials, isotherms, the upper/lower crust boundary
(dashed) and the Moho (solid) at the start (gray) and end (black).
fig_rift_thickness.png: thickness of the upper crust, lower crust and whole crust across x at 1, 2, 3, 4 Myr against
the pure-shear prediction H0 exp(-v t g(x)) (dashed; g the normalized Gaussian of the layer, no lateral advection)."""
import numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap, BoundaryNorm
from matplotlib.patches import Patch
NX, NY, NZ, DX, DY = 150, 255, 4, 1000.0, 225.0
J0 = 235                                    # starting ground row
CASES = [('rf_same', 'same zone in every layer', (15, 15, 15)),
         ('rf_mantle_narrow', 'mantle zone narrower than the crust\'s', (20, 20, 8)),
         ('rf_mantle_wide', 'mantle zone wider than the crust\'s', (15, 15, 40)),
         ('rf_lower_wide', 'lower crust zone wider than the upper crust\'s', (15, 35, 15))]
V = 0.005
def records(f):
    b = open(f, 'rb').read(); out = []; i = 0
    while i < len(b):
        L = int.from_bytes(b[i:i + 4], 'big'); a = np.frombuffer(b[i + 4:i + 4 + L], '>f8')
        out.append(a.reshape(NZ, NY, NX).transpose(2, 1, 0)); i += L + 8
    return out
codes = [0, 6, 5, 4, 3, 7]; cols = ['#ffffff', '#f6e8c3', '#dfc27d', '#bf812d', '#8c510a', '#80cdc1']
cmap = ListedColormap(cols); norm = BoundaryNorm(np.arange(len(codes) + 1) - 0.5, len(codes))
def midx(m):
    out = np.zeros(m.shape, int)
    for i, c in enumerate(codes): out[m == c] = i
    return out
def prof(d):
    p = np.loadtxt(f'{d}/TECTONICS_PROFILE', comments='#'); return p
def depth(row): return (J0 - row) * DY / 1e3
x = (np.arange(NX) + 0.5) * DX / 1e3
fig, ax = plt.subplots(len(CASES), 1, figsize=(13, 3.1 * len(CASES)), sharex=True)
for a, (d, lab, w) in zip(ax, CASES):
    T = records(f'{d}/TEMP')[-1][:, :, 1]; M = np.rint(records(f'{d}/COMPOSITION')[-1][:, :, 1]).astype(int)
    a.pcolormesh(np.arange(NX + 1) * DX / 1e3, depth(np.arange(NY + 1) + 0.5), midx(M).T, cmap=cmap, norm=norm)
    zc = depth(np.arange(NY) + 1)
    cs = a.contour(x, zc, np.ma.masked_where(M == 0, T).T, levels=np.arange(200, 1400, 200), colors='#333333', linewidths=0.7)
    a.clabel(cs, fmt='%d', fontsize=6)
    p = prof(d)
    for s, col in ((0, '#888888'), (p[:, 0].max(), 'k')):
        q = p[p[:, 0] == s]
        a.plot(q[:, 3] / 1e3, depth(q[:, 7] - q[:, 4] + 0.5), color=col, ls='--', lw=1.1)   # upper/lower boundary
        a.plot(q[:, 3] / 1e3, depth(q[:, 8] + 0.5), color=col, lw=1.3)                       # Moho
    a.set_ylim(depth(0.5), -4.5); a.set_ylabel('depth (km)')
    a.set_title(f'{lab}: Gaussian widths {w[0]}/{w[1]}/{w[2]} km (upper crust/lower crust/mantle), 5 mm/yr, 4 Myr',
                loc='left', fontsize=9)
ax[-1].set_xlabel('x (km)')
fig.legend([Patch(color=c, ec='#999') for c in cols[1:]] + [plt.Line2D([], [], color='k', ls='--'), plt.Line2D([], [], color='k'),
           plt.Line2D([], [], color='#888888')],
           ['material 6', 'material 5', 'material 4', 'material 3', 'mantle (7)', 'upper/lower crust boundary', 'Moho', 'start'],
           loc='lower center', ncol=8, fontsize=8, frameon=False)
fig.suptitle('Localized extension without intrusions: sections through the middle after 4 Myr, isotherms (C)', x=0.01, ha='left', fontsize=10)
fig.tight_layout(rect=(0, 0.03, 1, 0.97)); fig.savefig('fig_rift_sections.png', dpi=120)
# thickness across x
fig, ax = plt.subplots(len(CASES), 3, figsize=(14, 2.9 * len(CASES)), sharex=True)
tc = ['#c6dbef', '#6baed6', '#2171b5', '#08306b']
for r, (d, lab, w) in enumerate(CASES):
    p = prof(d); q0 = p[p[:, 0] == 0]
    for i, s in enumerate((2000, 4000, 6000, 8000)):
        q = p[p[:, 0] == s]; t = q[0, 1]
        for c, (hm, h0, ws) in enumerate(((q[:, 4], q0[:, 4], [w[0]]), (q[:, 5], q0[:, 5], [w[1]]), (q[:, 4] + q[:, 5], q0[:, 4] + q0[:, 5], None))):
            a = ax[r, c]; a.plot(x, hm * DY / 1e3, color=tc[i], lw=1.6, drawstyle='steps-mid', label=f'{t / 1e6:.0f} Myr')
            if ws:
                g = np.exp(-0.5 * ((x - 75) / ws[0]) ** 2); g /= g.sum() * DX
                a.plot(x, h0 * DY / 1e3 * np.exp(-V * t * g), color=tc[i], lw=0.9, ls='--')
    for c, n in enumerate(('upper crust', 'lower crust', 'whole crust')):
        ax[r, c].set_title(f'{n}' + (f' ({lab})' if c == 0 else ''), loc='left', fontsize=8)
        ax[r, c].grid(color='#eeeeee', lw=0.6)
        for sp in ('top', 'right'): ax[r, c].spines[sp].set_visible(False)
    ax[r, 0].set_ylabel('thickness (km)')
ax[0, 0].legend(fontsize=7, frameon=False)
for a in ax[-1]: a.set_xlabel('x (km)')
fig.suptitle('Layer thickness across x (solid: model, dashed: H0 exp(-v t g(x)))', x=0.01, ha='left', fontsize=10)
fig.tight_layout(rect=(0, 0, 1, 0.97)); fig.savefig('fig_rift_thickness.png', dpi=120)
