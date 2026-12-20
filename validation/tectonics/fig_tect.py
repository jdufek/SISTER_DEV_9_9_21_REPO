"""fig_tect.py: extension/compression examples without intrusions (tect_examples.sh, 2026-12-19).
fig_tect_sections.png: x-depth sections through the middle (K) at the start and after 1 Myr: material and isotherms.
fig_tect_profiles.png: center-column geotherm at 1 Myr against the start; layer thickness (center column, from
TECTONICS_INFO) against time with the pure-shear prediction H0*exp(-opening/W)."""
import os, sys, numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap, BoundaryNorm
NX, NY, NZ, D = 40, 255, 40, 225.0
CASES = [('tx_none', 'no tectonics'), ('tx_uniform', 'uniform extension\n1.5/1.5/1.5 mm/yr'),
         ('tx_mantle', 'mantle stretches more\n1.5/1.5/3 mm/yr'), ('tx_lower', 'lower crust stretches more\n0.75/2.25/1.5 mm/yr'),
         ('tx_compr', 'uniform compression\n-0.5/-0.5/-0.5 mm/yr')]
def records(f):
    b = open(f, 'rb').read(); out = []; i = 0; n = NX * NY * NZ
    while i < len(b):
        L = int.from_bytes(b[i:i + 4], 'big'); a = np.frombuffer(b[i + 4:i + 4 + L], '>f8')
        out.append(a.reshape(NZ, NY, NX).transpose(2, 1, 0)); i += L + 8
    return out
def start_fields(d):
    p = np.loadtxt(f'{d}/SPHERE_PROFILES'); return p
MATS = {0: ('air', '#ffffff'), 6: ('6', '#f6e8c3'), 5: ('5', '#dfc27d'), 4: ('4', '#bf812d'), 3: ('3', '#8c510a'), 7: ('mantle', '#80cdc1'), 2: ('sill', '#d73027')}
codes = [0, 6, 5, 4, 3, 7, 2]; cmap = ListedColormap([MATS[c][1] for c in codes]); norm = BoundaryNorm(np.arange(len(codes) + 1) - 0.5, len(codes))
def midx(m):
    out = np.zeros_like(m, dtype=int)
    for i, c in enumerate(codes): out[np.isin(m, [c])] = i
    out[(m != 6) & (m != 5) & (m != 4) & (m != 3) & (m != 7) & (m != 2)] = 0
    return out
fig, ax = plt.subplots(1, 2 * len(CASES), figsize=(17, 8.2), sharey=True)
x = (np.arange(NX) + 0.5) * D / 1e3
for c, (d, lab) in enumerate(CASES):
    if not os.path.exists(f'{d}/TEMP'): continue
    T = records(f'{d}/TEMP'); M = records(f'{d}/COMPOSITION')
    gs = np.loadtxt(f'{d}/SURFACE_INFO', skiprows=7)
    jtop0 = int(np.max(gs[:, 2]))                          # starting ground row (flat)
    z = (jtop0 - (np.arange(NY) + 1) + 0.5) * D / 1e3      # depth below the starting ground
    p = np.loadtxt(f'{d}/SPHERE_PROFILES'); p0 = p[(p[:, 0] == 0) & (p[:, 1] == 2)]
    for k, (TT, MM, ttl) in enumerate(((None, None, 'start'), (T[-1], M[-1], 'end'))):
        a = ax[2 * c + k]
        if TT is None:          # start: horizontally uniform, from the center profile
            m2 = np.tile(p0[:, 5], (NX, 1)); t2 = np.tile(p0[:, 3], (NX, 1))
        else:
            m2 = MM[:, :, NZ // 2]; t2 = TT[:, :, NZ // 2]
        a.pcolormesh(np.arange(NX + 1) * D / 1e3, (jtop0 - np.arange(NY + 1) ) * D / 1e3, midx(np.rint(m2)).T, cmap=cmap, norm=norm, shading='flat')
        air = np.rint(m2) == 0
        tm = np.ma.masked_where(air | (np.rint(m2) > 90), t2)
        cs = a.contour(x, z, tm.T, levels=np.arange(200, 1400, 200), colors='k', linewidths=0.7)
        a.clabel(cs, fmt='%d', fontsize=6)
        a.set_title(f'{lab}\n{ttl}' if k == 0 else ttl, loc='left', fontsize=8)
        a.set_xticks([0, 4.5, 9]); a.set_xlabel('x (km)', fontsize=8); a.tick_params(labelsize=7)
ax[0].set_ylim(235 * D / 1e3, -4.5); ax[0].set_ylabel('depth below the starting ground (km)')
from matplotlib.patches import Patch
fig.legend([Patch(color=MATS[c][1], ec='#999') for c in codes[1:6]], [f'material {MATS[c][0]}' if c != 7 else 'mantle (7)' for c in codes[1:6]],
           loc='lower center', ncol=5, fontsize=8, frameon=False)
fig.suptitle('Extension and compression without intrusions: section through the middle, materials and isotherms (C), start and end (2 Myr)', fontsize=10, x=0.01, ha='left')
fig.tight_layout(rect=(0, 0.04, 1, 0.96)); fig.savefig('fig_tect_sections.png', dpi=120)
# profiles and thickness
fig, ax = plt.subplots(1, 3, figsize=(15, 5.4))
cols = ['#7f7f7f', '#d62728', '#1f77b4', '#2ca02c', '#9467bd']
W = NX * D
for (d, lab), col in zip(CASES, cols):
    if not os.path.exists(f'{d}/TECTONICS_INFO'): continue
    p = np.loadtxt(f'{d}/SPHERE_PROFILES'); y = p[p[:, 1] == 2]
    jtop0 = int(np.max(np.loadtxt(f'{d}/SURFACE_INFO', skiprows=7)[:, 2]))
    for s, ls in ((0, ':'), (int(y[:, 0].max()), '-')):
        q = y[y[:, 0] == s]; rock = q[:, 5] != 0
        ax[0].plot(q[rock, 3], (jtop0 - q[rock, 2] + 0.5) * D / 1e3, color=col, ls=ls, lw=1.6 if ls == '-' else 1,
                   label=lab.replace('\n', ', ') if ls == '-' else None)
    t = np.loadtxt(f'{d}/TECTONICS_INFO', comments='#', ndmin=2)
    for L, mk in ((0, 'upper crust'), (1, 'lower crust')):
        h = t[:, 13 + L] * D / 1e3; h0 = h[0]
        ax[1 + L].plot(t[:, 1] / 1e6, h, color=col, lw=1.8, drawstyle='steps-post', label=lab.replace('\n', ', '))
        ax[1 + L].plot(t[:, 1] / 1e6, h0 * np.exp(-t[:, 2 + L] / W), color=col, lw=1, ls='--')
ax[0].invert_yaxis(); ax[0].set_xlabel('temperature (C)'); ax[0].set_ylabel('depth below the starting ground (km)')
ax[0].set_title('Center geotherm: start (dotted) and 2 Myr', loc='left', fontsize=10); ax[0].legend(fontsize=7, frameon=False)
for a, n in zip(ax[1:], ('Upper crust', 'Lower crust')):
    a.set_xlabel('time (Myr)'); a.set_ylabel('thickness at the center (km)')
    a.set_title(f'{n} thickness (solid: model, dashed: H0 exp(-opening/W))', loc='left', fontsize=9)
for a in ax:
    a.grid(color='#eeeeee', lw=0.6)
    for s in ('top', 'right'): a.spines[s].set_visible(False)
fig.tight_layout(); fig.savefig('fig_tect_profiles.png', dpi=130)
