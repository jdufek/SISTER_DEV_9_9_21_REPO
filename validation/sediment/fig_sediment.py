"""fig_sediment.py: sedimentation tests (2026-12-20, sediment.f90).
fig_sediment_rift.png: the localized rift rf_same (5 mm/yr, Gaussian 15 km in every layer, 4 Myr, no intrusions) with
no sediment, a slow supply (fill 1, 0.2 mm/yr), half fill (0.5, 1 mm/yr), full fill (1, 1 mm/yr) and half fill with
flexure (Te 15 km): x-depth sections near the basin after 4 Myr, sediment hatched over its material color, isotherms.
fig_sediment_time.png: center column ground and basement (top of the pre-sediment rock) vs time; across x at 4 Myr.
fig_sediment_caldera.png: roof-down explosive eruption test (562.5 m cells, 30 kyr) without and with half fill
(0.05 m/yr; local Airy and Te 10 km): sections through the caldera."""
import numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap, BoundaryNorm
from matplotlib.patches import Patch
G = '../geotherm/'
def records(f, nx, ny, nz):
    b = open(f, 'rb').read(); out = []; i = 0
    while i < len(b):
        L = int.from_bytes(b[i:i + 4], 'big'); a = np.frombuffer(b[i + 4:i + 4 + L], '>f8')
        out.append(a.reshape(nz, ny, nx).transpose(2, 1, 0)); i += L + 8
    return out
codes = [0, 6, 5, 4, 3, 7, 2, 11, 99]
cols = ['#ffffff', '#f6e8c3', '#dfc27d', '#bf812d', '#8c510a', '#80cdc1', '#35978f', '#d6604d', '#7570b3']
cmap = ListedColormap(cols); norm = BoundaryNorm(np.arange(len(codes) + 1) - 0.5, len(codes))
def midx(m, s):
    out = np.zeros(m.shape, int)
    for i, c in enumerate(codes): out[m == c] = i
    out[(s == 1) & (m != 20)] = len(codes) - 1
    return out
RIFT = [('rs_none', 'no sediment', '#555555'), ('rs_slow', 'fill 1, supply 0.2 mm/yr', '#1b9e77'),
        ('rs_half', 'fill 0.5, supply 1 mm/yr', '#d95f02'), ('rs_full', 'fill 1, supply 1 mm/yr', '#7570b3'),
        ('rs_half_te15', 'fill 0.5, supply 1 mm/yr, flexure Te 15 km', '#e7298a')]
NX, NY, NZ, DX, DY, J0 = 150, 255, 4, 1.0, 0.225, 235
x = (np.arange(NX) + 0.5) * DX
dep = lambda row: (J0 - row) * DY
fig, ax = plt.subplots(len(RIFT), 1, figsize=(12, 2.35 * len(RIFT)), sharex=True)
for a, (d, lab, c) in zip(ax, RIFT):
    M = np.rint(records(G + d + '/COMPOSITION', NX, NY, NZ)[-1][:, :, 1]).astype(int); M[M == 20] = 0
    try: S = np.rint(records(G + d + '/SEDIMENT', NX, NY, NZ)[-1][:, :, 1]).astype(int)
    except FileNotFoundError: S = np.zeros_like(M)
    T = records(G + d + '/TEMP', NX, NY, NZ)[-1][:, :, 1]
    a.pcolormesh(np.arange(NX + 1) * DX, dep(np.arange(NY + 1) + 0.5), midx(M, S).T, cmap=cmap, norm=norm)
    cs = a.contour(x, dep(np.arange(NY) + 1), np.ma.masked_where(M == 0, T).T, levels=[100, 200, 300, 400], colors='#333', linewidths=0.6)
    a.clabel(cs, fmt='%d', fontsize=6)
    a.axhline(0, color='#888', lw=0.8, ls=':')
    a.set_xlim(35, 115); a.set_ylim(14, -1.5); a.set_ylabel('depth (km)')
    ns = S.sum(axis=1).max()
    a.set_title(f'{lab}: thickest sediment {ns * DY:.2f} km', loc='left', fontsize=9)
ax[-1].set_xlabel('x (km)')
fig.legend([Patch(color=cols[i], ec='#999') for i in (8, 1, 2, 3)], ['sediment (material 6, porosity 0.30)', 'material 6', 'material 5', 'material 4'],
           loc='lower center', ncol=4, fontsize=8, frameon=False)
fig.suptitle('Rift basin fill after 4 Myr (5 mm/yr, Gaussian zone 15 km, no intrusions); dotted: starting ground; isotherms (C)', x=0.01, ha='left', fontsize=10)
fig.tight_layout(rect=(0, 0.03, 1, 0.97)); fig.savefig('fig_sediment_rift.png', dpi=120)
# time series and profiles
fig, ax = plt.subplots(1, 2, figsize=(13, 4.2))
print('rift, center column at 4 Myr (km below the starting ground; sediment km):')
for d, lab, c in RIFT:
    p = np.loadtxt(G + d + '/TECTONICS_PROFILE', comments='#'); q = p[p[:, 2] == 75]
    if d == 'rs_none':
        t, g, b = q[:, 1] / 1e6, q[:, 7], q[:, 7]
    else:
        s = np.loadtxt(G + d + '/SEDIMENT_INFO', comments='#'); t, g, b = s[:, 1] / 1e6, s[:, 4], s[:, 4] - s[:, 3]
    ax[0].plot(t, -dep(g), color=c, lw=1.8, label=lab); ax[0].plot(t, -dep(b), color=c, lw=1.1, ls='--')
    print(f'  {d:14s} ground {dep(g[-1]):5.2f}  basement {dep(b[-1]):5.2f}  sediment {dep(b[-1]) - dep(g[-1]):5.2f}')
    M = np.rint(records(G + d + '/COMPOSITION', NX, NY, NZ)[-1][:, :, 1]).astype(int)
    try: S = np.rint(records(G + d + '/SEDIMENT', NX, NY, NZ)[-1][:, :, 1]).astype(int)
    except FileNotFoundError: S = np.zeros_like(M)
    gr = np.array([np.where(M[i] != 20)[0].max() for i in range(NX)])
    ax[1].plot(x, -dep(gr), color=c, lw=1.8, drawstyle='steps-mid'); ax[1].plot(x, -dep(gr - S.sum(axis=1)), color=c, lw=1.1, ls='--', drawstyle='steps-mid')
    if d in ('rs_slow', 'rs_half', 'rs_full'):   # basement roughness in the basin (x 40-110 km): now vs the local Airy load (v4_airy)
        for tag, root in (('now', G), ('local Airy', 'v4_airy/')):
            Mo = np.rint(records(root + d + '/COMPOSITION', NX, NY, NZ)[-1][:, :, 1]).astype(int)
            So = np.rint(records(root + d + '/SEDIMENT', NX, NY, NZ)[-1][:, :, 1]).astype(int)
            go = np.array([np.where(Mo[i] != 20)[0].max() for i in range(NX)]); bo = go - So.sum(axis=1)
            st = np.abs(np.diff(bo[40:110])) * DY; sg = np.abs(np.diff(go[40:110])) * DY
            print(f'      {tag:10s} basement step mean {st.mean():.2f} max {st.max():.2f} km; ground step max {sg.max():.2f} km; '
                  f'deepest basement {dep(bo.min()):.2f} km')
ax[0].set_xlabel('time (Myr)'); ax[0].set_ylabel('elevation (km, from the starting ground)')
ax[0].set_title('center column: ground (solid) and basement, the top of the pre-sediment rock (dashed)', loc='left', fontsize=9)
ax[1].set_xlabel('x (km)'); ax[1].set_xlim(20, 130); ax[1].set_title('across x at 4 Myr: ground (solid), basement (dashed)', loc='left', fontsize=9)
ax[0].legend(fontsize=8, frameon=False, loc='lower left', title='Te 0 runs: sediment load on a 1 km plate', title_fontsize=8)
for a in ax:
    a.grid(color='#eeeeee', lw=0.6)
    for sp in ('top', 'right'): a.spines[sp].set_visible(False)
fig.tight_layout(); fig.savefig('fig_sediment_time.png', dpi=120)
# caldera
CAL = [('c_none', 'no sediment'), ('c_half', 'fill 0.5, supply 0.05 m/yr, local Airy'), ('c_half_te10', 'fill 0.5, supply 0.05 m/yr, flexure Te 10 km')]
NX, NY, NZ, DX, DY, J0, K = 80, 100, 80, 0.5625, 0.5625, 80, 37
fig, ax = plt.subplots(1, 3, figsize=(14, 3.6), sharey=True)
print('caldera, 30 kyr:')
for a, (d, lab) in zip(ax, CAL):
    M = np.rint(records(d + '/COMPOSITION', NX, NY, NZ)[-1][:, :, K]).astype(int); M[M == 20] = 0
    try: S = np.rint(records(d + '/SEDIMENT', NX, NY, NZ)[-1][:, :, K]).astype(int); Sa = np.rint(records(d + '/SEDIMENT', NX, NY, NZ)[-1]).sum()
    except FileNotFoundError: S = np.zeros_like(M); Sa = 0
    a.pcolormesh(np.arange(NX + 1) * DX, (J0 - np.arange(NY + 1) - 0.5) * DY, midx(M, S).T, cmap=cmap, norm=norm)
    a.axhline(0, color='#888', lw=0.8, ls=':'); a.set_xlim(15, 30); a.set_ylim(12, -1.5)
    a.set_title(lab, loc='left', fontsize=9); a.set_xlabel('x (km)')
    print(f'  {d:12s} sediment {Sa * DX ** 3:.1f} km3')
ax[0].set_ylabel('depth (km)')
fig.legend([Patch(color=cols[i], ec='#999') for i in (8, 1, 2, 3, 6)], ['sediment', 'material 6', 'material 5', 'material 4', 'material 2 (sills)'],
           loc='lower center', ncol=5, fontsize=8, frameon=False)
fig.suptitle(f'Caldera fill: roof-down explosive eruption test, section through the caldera (k={K + 1}), 30 kyr; dotted: starting ground',
             x=0.01, ha='left', fontsize=10)
fig.tight_layout(rect=(0, 0.06, 1, 0.95)); fig.savefig('fig_sediment_caldera.png', dpi=120)
