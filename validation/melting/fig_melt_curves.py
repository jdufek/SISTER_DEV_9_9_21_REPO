"""fig_melt_curves.py TABLE_DIR [RUN_DIR] -- melt fraction against temperature for every composition.
Thin lines: TEMPERATURE_TABLE_n, T at melt fraction 0.05 k (k = 1..20) at each pressure column 1..10 kbar
(0 entries = no MELTS result, left out). Thick line: what the heat solve uses (set_material_constants.f90,
heat_solve_*.f90): crust 1, 3-6 linear from row 1 (melt 0) to row 20 (melt 1) of the 3 kbar column, whatever the
depth; sill basalt 2 piecewise through the 3 kbar column (melt 0 one step below row 1); mush 11 linear from row 1 to
row 20 of the cell's own pressure column (thick line: 3 kbar; dashed: 1 and 10 kbar); mantle 7 linear 1300-1500 C.
Dots: cells of RUN_DIR (MELT_FRACTION, TEMP, COMPOSITION, all writeouts) with melt > 0 or within 150 C of the
solidus."""
import sys
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

TD = sys.argv[1]; RUN = sys.argv[2] if len(sys.argv) > 2 else None
tab = lambda m: np.loadtxt(f'{TD}/TEMPERATURE_TABLE_{m}').reshape(-1)[:200].reshape(20, 10)  # [k, P]
def comp(m):
    v = [l.split()[0] for l in open(f'{TD}/INPUT_COMPOSITION_{m}') if not l.startswith('!')]
    return float(v[0]), float(v[14])
defaults = {1: (None, None), 3: (None, None), 4: (1136., 1245.), 5: (1080., 1280.), 6: (950., 1175.), 11: (760., 1152.)}
names = {1: 'amphibolite', 2: 'sill basalt', 3: 'plutons', 4: 'metavolcanics', 5: 'material 5', 6: 'neovolcanics',
         11: 'mush'}
fm = np.arange(1, 21) * 0.05
pts = {}
if RUN:
    L = open(f'{RUN}/INPUT').read().split('\n'); nx, ny, nz = int(L[1]), int(L[3]), int(L[5]); n = nx * ny * nz
    rec = 8 * n + 8
    F, T, C = (open(f'{RUN}/{f}', 'rb').read() for f in ('MELT_FRACTION', 'TEMP', 'COMPOSITION'))
    g = lambda b, r: np.frombuffer(b[r * rec + 4:r * rec + 4 + 8 * n], '>f8')
    for r in range(len(F) // rec):
        f, t, c = g(F, r), g(T, r + 1), g(C, r)
        for m in (1, 2, 3, 4, 5, 6, 7, 11):
            s = (c == m) & (t > 550)
            if s.any():
                pts.setdefault(m, []).append(np.c_[t[s], f[s]])
    pts = {m: np.vstack(v) for m, v in pts.items()}

def code_curve(m):
    t3 = tab(m)[:, 2] if m != 7 else None
    if m == 7:
        return [1300, 1500], [0, 1]
    if m == 2:
        xs = [t3[0] - max(t3[1] - t3[0], 1.0)]; ys = [0.0]
        for k in range(20):
            if t3[k] > xs[-1] + 1.0:
                xs.append(t3[k]); ys.append(fm[k])
            else:
                ys[-1] = fm[k]
        return xs, ys
    fr, me = defaults.get(m, (None, None))
    if t3[0] > 500: fr = t3[0]
    if t3[19] > 800: me = t3[19]
    return [fr, me], [0, 1]

order = [2, 11, 1, 3, 4, 5, 6, 7]
fig, axs = plt.subplots(2, 4, figsize=(17, 9), sharey=True)
pcol = plt.cm.Blues(np.linspace(0.35, 0.95, 10))
for a, m in zip(axs.flat, order):
    if m != 7:
        tb = tab(m)
        for p in range(10):
            ok = tb[:, p] > 0
            a.plot(tb[ok, p], fm[ok], color=pcol[p], lw=1, label=f'{p + 1} kbar' if m == 2 else None)
        si, h2o = comp(m)
        a.set_title(f'{m}  {names[m]}   SiO2 {si:.1f}, H2O {h2o:.2f} wt%', fontsize=10, loc='left')
    else:
        a.set_title('7  mantle (no table)', fontsize=10, loc='left')
    if m in pts:
        q = pts[m]
        if len(q) > 4000:
            q = q[np.random.default_rng(1).choice(len(q), 4000, replace=False)]
        a.scatter(q[:, 0], q[:, 1], s=6, color='#d1495b', alpha=0.35, lw=0, zorder=3,
                  label='model cells' if m == 2 else None)
    x, y = code_curve(m)
    a.plot(x, y, color='#222222', lw=2.4, zorder=4, label='used by the code' if m == 2 else None)
    if m == 11:
        for p in (0, 9):
            a.plot([tb[0, p], tb[19, p]], [0, 1], color='#222222', lw=1.2, ls='--', zorder=4)
        a.text(0.97, 0.07, 'used: linear between rows 1 and 20\nof the cell\'s own pressure column\n(solid 3 kbar, dashed 1 and 10)',
               transform=a.transAxes, fontsize=8.5, color='#333333', ha='right')
    elif m != 7:
        a.text(0.97, 0.07, f'used: 3 kbar column\nsolidus {x[0]:.0f} °C, liquidus {x[-1]:.0f} °C',
               transform=a.transAxes, fontsize=8.5, color='#333333', ha='right')
    if m == 6 and (tab(6)[0, :] == 0).all():
        a.text(0.03, 0.95, 'row 1 (5 % melt) is 0 in the table:\nthe code keeps its 950 °C default',
               transform=a.transAxes, fontsize=8.5, color='#b2182b', va='top')
    a.set_xlim(550, 1550); a.grid(color='#eeeeee', lw=0.6)
    for sp in ('top', 'right'):
        a.spines[sp].set_visible(False)
for a in axs[:, 0]:
    a.set_ylabel('melt fraction')
for a in axs[1]:
    a.set_xlabel('temperature (°C)')
fig.legend(loc='lower center', ncol=13, frameon=False, fontsize=9, bbox_to_anchor=(0.5, -0.005))
fig.suptitle('Melt fraction against temperature: MELTS tables (thin, 1-10 kbar), the curve the heat solve uses (thick), '
             'and model cells (dots)' + (f' from {RUN.rstrip("/").split("/")[-1]}' if RUN else ''), fontsize=11)
fig.tight_layout(rect=(0, 0.04, 1, 0.97))
fig.savefig('fig_melt_curves.png', dpi=130)
