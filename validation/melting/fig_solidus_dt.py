"""fig_solidus_dt.py TABLE_DIR -- the low-melt end of the table melting curves (melt_curve.f90 rules, rebuilt here)
for SOLIDUS_DT_MAX = 100, 50 (the default since 2026-12-19), 25 C (SOLIDUS_MIN 650 C). Dots: table points used; grey x: rows dropped (the 2 K
gap-filler rows). Solid line: the curve through the table points; below the lowest point used, the extension to
f = 0 for each limit (solid 100, dashed 50, dotted 25). Triangle on f = 0: the solidus from the first table segment's
slope with no limit. Columns shown: low, middle and high pressure. Last panel: solidus against pressure."""
import sys
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
TD = sys.argv[1]; SMIN = 650.0
P1 = {1: 6, 2: 1, 3: 1, 4: 1, 5: 1, 6: 1, 11: 1}
names = {1: 'amphibolite', 2: 'sill basalt', 3: 'plutons', 4: 'metavolcanics', 5: 'material 5', 6: 'neovolcanics', 11: 'mush'}
tab = lambda m: np.loadtxt(f'{TD}/TEMPERATURE_TABLE_{m}').reshape(-1)[:200].reshape(20, 10)
fm = np.arange(1, 21) * 0.05

def column(tb, dtmax):
    k0 = 0
    while k0 < 19 and (tb[k0] <= 0 or (tb[k0 + 1] > 0 and abs(tb[k0 + 1] - tb[k0] - 2.0) < 0.01)):
        k0 += 1
    while k0 < 19 and tb[k0] < SMIN:
        k0 += 1
    T, F = [tb[k0]], [0.05 * (k0 + 1)]
    for k in range(k0 + 1, 20):
        if tb[k] <= 0:
            continue
        if tb[k] > T[-1] + 1.0:
            T.append(tb[k]); F.append(0.05 * (k + 1))
        else:
            F[-1] = 0.05 * (k + 1)
    F[-1] = 1.0
    text = T[0] - F[0] / ((F[1] - F[0]) / (T[1] - T[0]))
    ts = min(max(text, T[0] - dtmax, SMIN), T[0] - 1.0)
    rule = 'slope' if ts == text else ('dT' if ts == T[0] - dtmax else 'min')
    return np.array(T), np.array(F), k0, text, ts, rule

DTS = [(100, '-'), (50, '--'), (25, ':')]
order = [2, 11, 1, 3, 4, 5, 6]
fig, axs = plt.subplots(2, 4, figsize=(17.5, 9.4))
pc = {0: '#9ecae1', 4: '#4292c6', 9: '#08306b'}
rows = []
for a, m in zip(axs.flat, order):
    tb = tab(m); xs = []
    for p in (0, 4, 9):
        c = pc[p]
        T, F, k0, text, _, _ = column(tb[:, p], 100)
        sel = F <= 0.4
        a.plot(T[:sel.sum() + 1], F[:sel.sum() + 1], color=c, lw=1.6, label=f'{P1[m] + p} kbar')
        ok = (tb[:, p] > 0) & (np.arange(20) >= k0) & (fm <= 0.4)
        a.plot(tb[ok, p], fm[ok], 'o', ms=3.5, color=c)
        dr = (tb[:, p] > 0) & (np.arange(20) < k0)
        a.plot(tb[dr, p], fm[dr], 'x', ms=5, color='#888888')
        for dt, ls in DTS:
            ts = column(tb[:, p], dt)[4]
            a.plot([ts, T[0]], [0, F[0]], color=c, lw=1.3, ls=ls)
            xs.append(ts)
        a.plot(text, 0, '^', ms=7, color=c, clip_on=False)
        xs += [text, T[0]]
    for p in range(10):
        r = [column(tb[:, p], dt) for dt, _ in DTS]
        rows.append((m, P1[m] + p, r[0][0][0], r[0][3], *[(x[4], x[5]) for x in r]))
    a.axvline(SMIN, color='#999999', lw=0.8, ls='-.')
    lo = min(xs) - 20; hi = max(tb[(fm <= 0.4)[:, None].repeat(10, 1) & (tb > 0)].max(), max(xs)) + 10
    a.set_xlim(max(lo, 560), hi); a.set_ylim(0, 0.4)
    a.set_title(f'{m}  {names[m]}', fontsize=10, loc='left'); a.grid(color='#eeeeee', lw=0.6)
    a.legend(fontsize=8, frameon=False, loc='upper left')
    for sp in ('top', 'right'):
        a.spines[sp].set_visible(False)
a = axs.flat[7]
cols = {1: '#4e79a7', 2: '#b2182b', 3: '#59a14f', 4: '#9c755f', 5: '#76b7b2', 6: '#3f3f3f', 11: '#f28e2b'}
for m in order:
    rr = [r for r in rows if r[0] == m]
    for i, (dt, ls) in enumerate(DTS):
        a.plot([r[4 + i][0] for r in rr], [r[1] for r in rr], color=cols[m], ls=ls, lw=1.5, label=names[m] if i == 0 else None)
    a.plot([r[2] for r in rr], [r[1] for r in rr], color=cols[m], lw=0.6, alpha=0.6)
a.axvline(SMIN, color='#999999', lw=0.8, ls='-.'); a.set_ylim(15.5, 0); a.set_xlim(600, 1100)
a.set_xlabel('temperature (°C)'); a.set_ylabel('pressure (kbar)')
a.set_title('solidus: limit 100 (solid), 50 (dashed), 25 (dotted);\nthin: lowest table point used', fontsize=9.5, loc='left')
a.legend(fontsize=7.5, frameon=False, loc='lower right'); a.grid(color='#eeeeee', lw=0.6)
for sp in ('top', 'right'):
    a.spines[sp].set_visible(False)
for a in axs[:, 0]:
    a.set_ylabel('melt fraction')
for a in axs[1]:
    a.set_xlabel('temperature (°C)')
fig.suptitle('Low-melt end of the table curves: extension below the lowest table point for SOLIDUS_DT_MAX 100 (solid), '
             '50 (dashed, the default), 25 C (dotted); triangle = first-segment slope with no limit; x = dropped filler rows', fontsize=11)
fig.tight_layout(rect=(0, 0, 1, 0.96)); fig.savefig('fig_solidus_dt.png', dpi=130)
with open('SOLIDUS_DT.txt', 'w') as o:
    o.write('# mat P_kbar T_lowest_point slope_solidus | solidus (rule) for SOLIDUS_DT_MAX 100, 50, 25\n')
    for r in rows:
        o.write(f'{r[0]:3d} {r[1]:5.1f} {r[2]:8.1f} {r[3]:8.1f} | ' + '  '.join(f'{x[0]:7.1f} ({x[1]:5s})' for x in r[4:]) + '\n')
