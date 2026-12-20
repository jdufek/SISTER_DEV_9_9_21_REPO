"""fig_compress.py: localized compression without intrusions (compress_examples.sh, 2026-12-20), as fig_rift.py.
fig_compress_sections.png: x-depth sections (middle K) after 4 Myr: materials, isotherms, the upper/lower crust boundary
(dashed) and the Moho (solid) at the start (gray) and end (black).
fig_compress_thickness.png: thickness of the upper crust, lower crust and whole crust across x at 1, 2, 3, 4 Myr against
the pure-shear prediction H0 exp(v t g(x)) (v = 2.5 mm/yr of shortening) (dashed; g the normalized Gaussian of the layer, no lateral advection)."""
import numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap, BoundaryNorm
from matplotlib.patches import Patch
NX, NY, NZ, DX, DY = 150, 300, 4, 1000.0, 225.0
J0 = 280                                    # starting ground row
CASES = [('cp_same', 'same zone in every layer', (15, 15, 15), 'local Airy'),
         ('cp_same_te15', 'same zone in every layer', (15, 15, 15), 'flexure, Te 15 km'),
         ('cp_lower_wide', 'lower crust zone wider than the upper crust\'s', (15, 35, 15), 'local Airy'),
         ('cp_mantle_narrow', 'mantle zone narrower than the crust\'s', (20, 20, 8), 'local Airy')]
V = 0.0025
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
for a, (d, lab, w, iso) in zip(ax, CASES):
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
    a.set_ylim(depth(0.5), -4.5 - 0.0); a.set_ylabel('depth (km)')
    a.set_title(f'{lab}, {iso}: Gaussian widths {w[0]}/{w[1]}/{w[2]} km (upper crust/lower crust/mantle), 2.5 mm/yr shortening, 4 Myr',
                loc='left', fontsize=9)
ax[-1].set_xlabel('x (km)')
fig.legend([Patch(color=c, ec='#999') for c in cols[1:]] + [plt.Line2D([], [], color='k', ls='--'), plt.Line2D([], [], color='k'),
           plt.Line2D([], [], color='#888888')],
           ['material 6', 'material 5', 'material 4', 'material 3', 'mantle (7)', 'upper/lower crust boundary', 'Moho', 'start'],
           loc='lower center', ncol=8, fontsize=8, frameon=False)
fig.suptitle('Localized compression without intrusions: sections through the middle after 4 Myr, isotherms (C)', x=0.01, ha='left', fontsize=10)
fig.tight_layout(rect=(0, 0.03, 1, 0.97)); fig.savefig('fig_compress_sections.png', dpi=120)
# thickness across x
fig, ax = plt.subplots(len(CASES), 3, figsize=(14, 2.9 * len(CASES)), sharex=True)
tc = ['#c6dbef', '#6baed6', '#2171b5', '#08306b']
for r, (d, lab, w, iso) in enumerate(CASES):
    p = prof(d); q0 = p[p[:, 0] == 0]
    for i, s in enumerate((2000, 4000, 6000, 8000)):
        q = p[p[:, 0] == s]; t = q[0, 1]
        for c, (hm, h0, ws) in enumerate(((q[:, 4], q0[:, 4], [w[0]]), (q[:, 5], q0[:, 5], [w[1]]), (q[:, 4] + q[:, 5], q0[:, 4] + q0[:, 5], None))):
            a = ax[r, c]; a.plot(x, hm * DY / 1e3, color=tc[i], lw=1.6, drawstyle='steps-mid', label=f'{t / 1e6:.0f} Myr')
            if ws:
                g = np.exp(-0.5 * ((x - 75) / ws[0]) ** 2); g /= g.sum() * DX
                a.plot(x, h0 * DY / 1e3 * np.exp(V * t * g), color=tc[i], lw=0.9, ls='--')
    for c, n in enumerate(('upper crust', 'lower crust', 'whole crust')):
        ax[r, c].set_title(f'{n}' + (f' ({lab}, {iso})' if c == 0 else ''), loc='left', fontsize=8)
        ax[r, c].grid(color='#eeeeee', lw=0.6)
        for sp in ('top', 'right'): ax[r, c].spines[sp].set_visible(False)
    ax[r, 0].set_ylabel('thickness (km)')
ax[0, 0].legend(fontsize=7, frameon=False)
for a in ax[-1]: a.set_xlabel('x (km)')
fig.suptitle('Layer thickness across x under compression (solid: model, dashed: H0 exp(v t g(x)), no lateral advection)', x=0.01, ha='left', fontsize=10)
fig.tight_layout(rect=(0, 0, 1, 0.97)); fig.savefig('fig_compress_thickness.png', dpi=120)
# ground elevation and Moho depth across x at 4 Myr
fig, ax = plt.subplots(1, 2, figsize=(13, 3.8))
SC = ['#c6dbef', '#6baed6', '#2171b5', '#08306b']
for (d, lab, w, iso), c in zip(CASES, SC):
    p = prof(d); q = p[p[:, 0] == p[:, 0].max()]; l = f'{w[0]}/{w[1]}/{w[2]} km, {iso}'
    ax[0].plot(x, (q[:, 7] - J0) * DY / 1e3, color=c, lw=1.8, drawstyle='steps-mid', label=l)
    ax[1].plot(x, depth(q[:, 8] + 0.5), color=c, lw=1.8, drawstyle='steps-mid', label=l)
for a, t, yl in zip(ax, ('ground elevation (change from the start)', 'Moho depth below the starting ground'), ('elevation (km)', 'depth (km)')):
    a.set_title(t, loc='left', fontsize=9); a.set_ylabel(yl); a.set_xlabel('x (km)'); a.grid(color='#eeeeee', lw=0.6)
    for sp in ('top', 'right'): a.spines[sp].set_visible(False)
ax[1].invert_yaxis(); ax[0].legend(fontsize=8, frameon=False)
fig.suptitle('Localized compression (2.5 mm/yr, 4 Myr, 10 km shortening): surface uplift and crustal root', x=0.01, ha='left', fontsize=10)
fig.tight_layout(rect=(0, 0, 1, 0.94)); fig.savefig('fig_compress_profiles.png', dpi=120)
for d, lab, w, iso in CASES:
    p = prof(d); q = p[p[:, 0] == p[:, 0].max()]; q0 = p[p[:, 0] == 0]
    print(f'{d:17s} t {q[0,1]/1e6:.1f} Myr  center crust {(q0[74,4]+q0[74,5])*DY/1e3:.1f} -> {(q[74,4]+q[74,5])*DY/1e3:.1f} km '
          f'(upper {q[74,4]*DY/1e3:.1f}, lower {q[74,5]*DY/1e3:.1f}); ground +{(q[:,7].max()-J0)*DY/1e3:.2f} km; '
          f'Moho {depth(q[74,8]+0.5):.1f} km; mantle rows left {q[:,6].min():.0f}')
