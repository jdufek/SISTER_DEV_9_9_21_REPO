"""fig_melt_table.py TABLE_DIR RUN_DIR -- the table melting curves of melt_curve.f90 (MELT_LINEAR=0) for every
composition. Lines: the curve at each pressure column (MELT_CURVES of RUN_DIR, light = low pressure); solid through
the table points used (small dots), dotted below the lowest point used, down to the solidus (SOLIDUS_INFO).
Dashed black: the linearized curve (MELT_LINEAR=1: the 3 kbar column; mush 11 its own column). Red dots: model cells
of RUN_DIR (all writeouts) with melt or within 150 C of the solidus. Last panel: solidus and liquidus against
pressure."""
import sys
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

TD, RUN = sys.argv[1], sys.argv[2]
tab = lambda m: np.loadtxt(f'{TD}/TEMPERATURE_TABLE_{m}').reshape(-1)[:200].reshape(20, 10)  # [k, P]
fm = np.arange(1, 21) * 0.05
names = {1: 'amphibolite', 2: 'sill basalt', 3: 'plutons', 4: 'metavolcanics', 5: 'material 5', 6: 'neovolcanics',
         11: 'mush'}
def comp(m):
    v = [l.split()[0] for l in open(f'{TD}/INPUT_COMPOSITION_{m}') if not l.startswith('!')]
    return float(v[0]), float(v[14])
# curves
cur = {}
L = open(f'{RUN}/MELT_CURVES').read().split('\n')[1:]
i = 0
while i < len(L) and L[i].strip():
    m, p, pk, n = L[i].split(); n = int(n)
    a = np.array([list(map(float, l.split())) for l in L[i + 1:i + 1 + n]])
    cur[(int(m), int(p))] = (float(pk), a); i += 1 + n
info = {}
for l in open(f'{RUN}/SOLIDUS_INFO'):
    if l.startswith('#'):
        continue
    w = l.split()
    info[(int(w[0]), int(w[1]))] = dict(P=float(w[2]), k0=int(w[3]), T1=float(w[4]), ts=float(w[8]), lim=' '.join(w[9:-2]),
                                       tl=float(w[-2]))
smin = float(open(f'{RUN}/SOLIDUS_INFO').read().split('\n')[1].split()[1])
# model cells
Li = open(f'{RUN}/INPUT').read().split('\n'); nx, ny, nz = int(Li[1]), int(Li[3]), int(Li[5]); n = nx * ny * nz
rec = 8 * n + 8
F, T, C = (open(f'{RUN}/{f}', 'rb').read() for f in ('MELT_FRACTION', 'TEMP', 'COMPOSITION'))
g = lambda b, r: np.frombuffer(b[r * rec + 4:r * rec + 4 + 8 * n], '>f8')
pts = {}
for r in range(len(F) // rec):
    f, t, c = g(F, r), g(T, r + 1), g(C, r)
    for m in names:
        lo = min(info[(m, p)]['ts'] for p in range(1, 11)) - 150
        s = (c == m) & ((f > 0) | (t > lo))
        if s.any():
            pts.setdefault(m, []).append(np.c_[t[s], f[s]])
pts = {m: np.vstack(v) for m, v in pts.items()}

def linear(m):
    t3 = tab(m)[:, 2]
    if m == 2:
        xs = [t3[0] - max(t3[1] - t3[0], 1.0)]; ys = [0.0]
        for k in range(20):
            if t3[k] > xs[-1] + 1.0:
                xs.append(t3[k]); ys.append(fm[k])
            else:
                ys[-1] = fm[k]
        return xs, ys
    d = {4: (1136., 1245.), 5: (1080., 1280.), 6: (950., 1175.), 11: (760., 1152.)}
    fr, me = d.get(m, (None, None))
    if t3[0] > 500: fr = t3[0]
    if t3[19] > 800: me = t3[19]
    return [fr, me], [0, 1]

order = [2, 11, 1, 3, 4, 5, 6]
fig, axs = plt.subplots(2, 4, figsize=(17.5, 9.6))
pcol = plt.cm.Blues(np.linspace(0.3, 0.95, 10))
for a, m in zip(axs.flat, order):
    tb = tab(m)
    for p in range(1, 11):
        pk, c = cur[(m, p)]; k0 = info[(m, p)]['k0']
        a.plot(c[:2, 0], c[:2, 1], color=pcol[p - 1], lw=1.4, ls=':')
        a.plot(c[1:, 0], c[1:, 1], color=pcol[p - 1], lw=1.4, label=f'column {p}' if m == 2 else None)
        ok = (tb[:, p - 1] > 0) & (np.arange(20) >= k0 - 1)
        a.plot(tb[ok, p - 1], fm[ok], 'o', ms=2.2, color=pcol[p - 1])
    if m in pts:
        q = pts[m]
        if len(q) > 4000:
            q = q[np.random.default_rng(1).choice(len(q), 4000, replace=False)]
        a.scatter(q[:, 0], q[:, 1], s=6, color='#d1495b', alpha=0.4, lw=0, zorder=3,
                  label='model cells (d_flat)' if m == 2 else None)
    x, y = linear(m)
    a.plot(x, y, color='#222222', lw=1.6, ls='--', zorder=4, label='linearized (MELT_LINEAR=1)' if m == 2 else None)
    a.axvline(smin, color='#999999', lw=0.8, ls='-.')
    si, h2o = comp(m)
    pr = f'{cur[(m, 1)][0]:.0f}-{cur[(m, 10)][0]:.0f} kbar'
    a.set_title(f'{m}  {names[m]}   SiO2 {si:.1f}, H2O {h2o:.2f} wt%   ({pr})', fontsize=9.5, loc='left')
    ts = [info[(m, p)]['ts'] for p in range(1, 11)]
    lims = sorted(set(info[(m, p)]['lim'] for p in range(1, 11)))
    a.text(0.97, 0.06, f'solidus {min(ts):.0f}-{max(ts):.0f} °C\nset by: {", ".join(lims)}', transform=a.transAxes,
           fontsize=8.5, color='#333333', ha='right')
    a.set_xlim(550, 1450); a.set_ylim(-0.02, 1.02); a.grid(color='#eeeeee', lw=0.6)
    for sp in ('top', 'right'):
        a.spines[sp].set_visible(False)
# solidus / liquidus against pressure
a = axs.flat[7]
cols = {1: '#4e79a7', 2: '#b2182b', 3: '#59a14f', 4: '#9c755f', 5: '#76b7b2', 6: '#3f3f3f', 11: '#f28e2b'}
for m in order:
    P = [info[(m, p)]['P'] for p in range(1, 11)]
    a.plot([info[(m, p)]['ts'] for p in range(1, 11)], P, color=cols[m], lw=2, label=f'{m} {names[m]}')
    a.plot([info[(m, p)]['tl'] for p in range(1, 11)], P, color=cols[m], lw=1, ls='--')
a.axvline(smin, color='#999999', lw=0.8, ls='-.')
a.set_ylim(15.5, 0); a.set_xlim(600, 1400); a.set_ylabel('pressure (kbar)'); a.set_xlabel('temperature (°C)')
a.set_title('solidus (solid) and liquidus (dashed)', fontsize=9.5, loc='left'); a.legend(fontsize=7.5, frameon=False, loc='lower left', bbox_to_anchor=(0.3, 0.0))
a.grid(color='#eeeeee', lw=0.6)
for sp in ('top', 'right'):
    a.spines[sp].set_visible(False)
for a in axs[:, 0]:
    a.set_ylabel('melt fraction')
for a in axs[1, :3]:
    a.set_xlabel('temperature (°C)')
axs[1, 3].set_xlabel('temperature (°C)')
fig.legend(*axs.flat[0].get_legend_handles_labels(), loc='lower center', ncol=13, frameon=False, fontsize=8.5,
           bbox_to_anchor=(0.5, -0.005))
fig.suptitle('Table melting curves (melt_curve.f90): table points used (dots), curve at each pressure column (solid; '
             f'dotted = extended below the lowest point used), SOLIDUS_MIN {smin:.0f} °C (dash-dot)', fontsize=11)
fig.tight_layout(rect=(0, 0.04, 1, 0.97))
fig.savefig('fig_melt_table.png', dpi=130)
