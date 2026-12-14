#!/usr/bin/env python3
"""Figures of the conduction-suite results.

    python3 convergence_figures.py SUITE_DIR [OUT_DIR]       from the run folders
    python3 convergence_figures.py results.csv [OUT_DIR]     from a saved table

From the run folders it reads each VALIDATION_RESULT (first and last output); it also
writes OUT_DIR/results.csv in the same form as the saved tables, and with the run folders
it adds the cube error at every output time (fig5). OUT_DIR defaults to SUITE_DIR/FIGURES,
or to a FIGURES folder next to the csv.

fig1_grid_convergence    sine mode, error vs cell size (time step shrunk as dx^2): order 2
fig2_time_convergence    sine mode at 50^3, error vs time step: time part order 1
fig3_scheme_check        every run: model vs what its method gives exactly (round-off)
fig4_cube_errors         hot cubes: error vs the exact solution, first output and end
fig5_cube_history        hot cubes: error vs time (run folders only)
"""
import csv, math, os, re, sys
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import LogLocator, FuncFormatter

# reference palette (categorical slots 1-3), text and grid inks
BLUE, ORANGE, AQUA = '#257de0', '#f47230', '#00b894'
INK, INK2, GRID = '#191919', '#666666', '#e5e5e5'
plt.rcParams.update({'font.size': 10, 'axes.edgecolor': INK2, 'axes.labelcolor': INK,
                     'xtick.color': INK2, 'ytick.color': INK2, 'axes.spines.top': False,
                     'axes.spines.right': False, 'axes.grid': True, 'grid.color': GRID,
                     'grid.linewidth': 0.8, 'lines.linewidth': 2, 'savefig.dpi': 200})
FIELDS = ['name', 'scheme_err', 'end_err', 'end_time_err', 'end_grid_err', 'first_err']


def from_csv(path):
    rows = [l for l in open(path) if not l.startswith('#')]
    out = {}
    for r in csv.DictReader(rows):
        out[r['name']] = {k: (float(v) if v not in ('', None) else None)
                          for k, v in r.items() if k != 'name'}
    return out


def from_suite(suite):
    out, hist = {}, {}
    for name in sorted(os.listdir(suite)):
        p = os.path.join(suite, name, 'VALIDATION_RESULT')
        if not os.path.exists(p):
            continue
        rows = [l.split() for l in open(p) if not l.startswith('#') and l.strip()]
        first, last = rows[0], rows[-1]
        r = dict.fromkeys(FIELDS[1:])
        if name.startswith('sine'):
            r.update(scheme_err=float(last[6]), end_err=float(last[5]),
                     end_time_err=float(last[7]), end_grid_err=float(last[8]))
            r['scheme_err'] = max(float(x[6]) for x in rows)
        elif name.startswith('cube'):
            r.update(scheme_err=max(float(x[6]) for x in rows), end_err=float(last[5]),
                     first_err=float(first[5]))
            hist[name] = ([float(x[2]) for x in rows], [float(x[5]) for x in rows])
        else:
            r['scheme_err'] = max(float(x[5]) for x in rows)
        out[name] = r
    return out, hist


def write_csv(res, path):
    with open(path, 'w') as f:
        f.write('# errors relative to the amplitude (sine, cube) or to Tbot-Ttop (steady)\n')
        w = csv.writer(f)
        w.writerow(FIELDS)
        for n, r in res.items():
            w.writerow([n] + ['' if r[k] is None else f'{r[k]:.3e}' for k in FIELDS[1:]])


def order_labels(ax, xs, ys, up=True):
    """label the observed order between neighbouring points"""
    for (x0, y0), (x1, y1) in zip(zip(xs, ys), zip(xs[1:], ys[1:])):
        p = math.log(y1 / y0) / math.log(x1 / x0)
        ax.annotate(f'{p:.2f}', (math.sqrt(x0 * x1), math.sqrt(y0 * y1)),
                    textcoords='offset points', xytext=(0, 7 if up else -14),
                    ha='center', color=INK2, fontsize=8.5)


def reference(ax, xs, y_at_first, order, label):
    x0, x1 = min(xs), max(xs)
    ax.plot([x0, x1], [y_at_first * (x0 / xs[0]) ** order, y_at_first * (x1 / xs[0]) ** order],
            ls='--', lw=1.2, color=INK2, zorder=1)
    ax.annotate(label, (x0, y_at_first * (x0 / xs[0]) ** order), textcoords='offset points',
                xytext=(4, 6), color=INK2, fontsize=8.5)


def fig_grid(res, out):
    runs = sorted([(int(m.group(1)), n) for n in res
                   for m in [re.fullmatch(r'sine_N(\d+)_dt([\d.]+)', n)]
                   if m and abs(float(m.group(2)) - 100.0 * (50.0 / int(m.group(1))) ** 2) < 1e-9])
    if len(runs) < 2:
        return
    dx = [5000.0 / n for n, _ in runs]
    tot = [res[n]['end_err'] for _, n in runs]
    grd = [res[n]['end_grid_err'] for _, n in runs]
    tim = [res[n]['end_time_err'] for _, n in runs]
    fig, ax = plt.subplots(figsize=(6.4, 4.4))
    reference(ax, dx, tot[0] * 1.8, 2, 'slope 2')
    for ys, c, lab in [(tot, BLUE, 'total'), (tim, AQUA, 'time-step part'), (grd, ORANGE, 'grid part')]:
        ax.plot(dx, ys, '-o', color=c, ms=7, mec='white', mew=2, label=lab, zorder=3)
    order_labels(ax, dx, tot)
    ax.set_xscale('log'); ax.set_yscale('log')
    ax.set_xticks(dx); ax.set_xticklabels([f'{d:g}\n({n}³)' for d, (n, _) in zip(dx, runs)])
    ax.minorticks_off()
    ax.set_xlabel('cell size (m)  (cells)'); ax.set_ylabel('max error / amplitude at 10 kyr')
    ax.set_title('Grid convergence: 3-D sine mode, time step ∝ dx²', loc='left', color=INK)
    ax.legend(frameon=False, loc='lower right')
    ax.text(0.01, 0.97, 'labels: observed order of the total error', transform=ax.transAxes,
            color=INK2, fontsize=8.5, va='top')
    fig.tight_layout(); fig.savefig(os.path.join(out, 'fig1_grid_convergence.png')); plt.close(fig)


def fig_time(res, out):
    runs = sorted([(float(m.group(1)), n) for n in res
                   for m in [re.fullmatch(r'sine_N50_dt([\d.]+)', n)] if m])
    if len(runs) < 2:
        return
    dt = [d for d, _ in runs]
    tim = [res[n]['end_time_err'] for _, n in runs]
    tot = [res[n]['end_err'] for _, n in runs]
    grid = res[runs[0][1]]['end_grid_err']
    fig, ax = plt.subplots(figsize=(6.4, 4.4))
    reference(ax, dt, tim[0] * 0.55, 1, 'slope 1')
    ax.plot(dt, tot, '-o', color=BLUE, ms=7, mec='white', mew=2, label='total', zorder=3)
    ax.plot(dt, tim, '-o', color=AQUA, ms=7, mec='white', mew=2, label='time-step part', zorder=3)
    ax.axhline(grid, color=ORANGE, lw=2, label='grid part (50³, same for every dt)', zorder=2)
    order_labels(ax, dt, tim, up=False)
    ax.set_xscale('log'); ax.set_yscale('log')
    ax.set_xticks(dt); ax.set_xticklabels([f'{d:g}' for d in dt]); ax.minorticks_off()
    ax.yaxis.set_major_locator(LogLocator(subs=(1.0, 2.0, 5.0)))
    ax.yaxis.set_major_formatter(FuncFormatter(lambda v, _: f'{v:.0e}'.replace('e-0', 'e-')))
    ax.set_xlabel('time step (years)'); ax.set_ylabel('max error / amplitude at 10 kyr')
    ax.set_title('Time-step convergence: 3-D sine mode on 50³ cells', loc='left', color=INK)
    ax.legend(frameon=False, loc='lower right')
    ax.text(0.01, 0.97, 'labels: observed order of the time-step part', transform=ax.transAxes,
            color=INK2, fontsize=8.5, va='top')
    fig.tight_layout(); fig.savefig(os.path.join(out, 'fig2_time_convergence.png')); plt.close(fig)


def fig_scheme(res, out):
    names = list(res)
    vals = [res[n]['scheme_err'] for n in names]
    fig, ax = plt.subplots(figsize=(6.8, 0.32 * len(names) + 1.6))
    y = range(len(names))[::-1]
    ax.axvspan(1e-16, 1e-12, color='#f2f2f2', zorder=0)   # accumulated round-off over 1000s of steps
    ax.axvline(1e-6, color=INK2, ls='--', lw=1.2)
    ax.text(1e-6, len(names) - 0.4, ' pass threshold 1e-6', color=INK2, fontsize=8.5, va='bottom')
    ax.text(2e-16, len(names) - 0.4, 'round-off (below 1e-12)', color=INK2, fontsize=8.5, va='bottom')
    ax.hlines(list(y), 1e-16, vals, color=GRID, lw=1)
    ax.plot(vals, list(y), 'o', color=BLUE, ms=7, mec='white', mew=2, zorder=3)
    ax.set_yticks(list(y)); ax.set_yticklabels(names, fontsize=8.5)
    ax.set_xscale('log'); ax.set_xlim(1e-16, 1e-4); ax.grid(axis='y', visible=False)
    ax.set_ylim(-0.7, len(names) + 0.4)
    ax.set_xlabel('max |model − exact result of its method| / amplitude  (steady: max change)')
    ax.set_title('Code check: every run agrees with its numerical method to round-off',
                 loc='left', color=INK, fontsize=10)
    fig.tight_layout(); fig.savefig(os.path.join(out, 'fig3_scheme_check.png')); plt.close(fig)


def fig_cubes(res, out):
    names = [n for n in res if n.startswith('cube') and res[n]['first_err'] is not None]
    if not names:
        return
    first = [res[n]['first_err'] for n in names]
    last = [res[n]['end_err'] for n in names]
    fig, ax = plt.subplots(figsize=(6.8, 0.42 * len(names) + 1.6))
    y = list(range(len(names)))[::-1]
    ax.hlines(y, last, first, color=GRID, lw=3, zorder=1)
    ax.plot(first, y, 'o', color=ORANGE, ms=8, mec='white', mew=2, label='first output', zorder=3)
    ax.plot(last, y, 'o', color=BLUE, ms=8, mec='white', mew=2, label='end (130 kyr)', zorder=3)
    for yi, f, l in zip(y, first, last):
        ax.annotate(f'{100*f:.2g}%', (f, yi), textcoords='offset points', xytext=(8, 0), va='center',
                    fontsize=8.5, color=INK)
        ax.annotate(f'{100*l:.2g}%', (l, yi), textcoords='offset points', xytext=(-8, 0), va='center',
                    ha='right', fontsize=8.5, color=INK)
    labels = {'cube1km_N200': '1 km cube, 250 m cells', 'cube3km_N200': '3 km cube, 250 m cells',
              'cube5km_N200': '5 km cube, 250 m cells',
              'cube1km_N200_dt10': '1 km, 250 m, 10-yr steps*',
              'cube1km_N200_dx125': '1 km cube, 125 m cells'}
    ax.set_yticks(y); ax.set_yticklabels([labels.get(n, n) for n in names])
    ax.set_xscale('log'); ax.set_xlim(2e-7, 0.2); ax.grid(axis='y', visible=False)
    ax.set_ylim(-0.8, len(names) - 0.2)
    ax.set_xlabel('max error vs exact solution / cube excess temperature')
    ax.set_title('Hot cubes: error shrinks as the cube cools', loc='left', color=INK)
    ax.legend(frameon=False, loc='upper left', bbox_to_anchor=(0, -0.22), ncol=2)
    fig.text(0.01, 0.01, '* first output at 2 kyr (others 10 kyr): earlier, sharper field, not a worse step',
             color=INK2, fontsize=8)
    fig.tight_layout(rect=(0, 0.04, 1, 1))
    fig.savefig(os.path.join(out, 'fig4_cube_errors.png')); plt.close(fig)


def fig_cube_history(hist, out):
    if not hist:
        return
    fig, ax = plt.subplots(figsize=(6.4, 4.4))
    colors = ['#257de0', '#f47230', '#00b894', '#f2a600', '#ee7fac']
    for c, (n, (t, e)) in zip(colors, sorted(hist.items())):
        ax.plot([x / 1000 for x in t], e, '-', color=c, label=n)
    ax.set_yscale('log'); ax.set_xlabel('time (kyr)')
    ax.set_ylabel('max error / cube excess temperature')
    ax.set_title('Hot cubes: error vs the exact solution over time', loc='left', color=INK)
    ax.legend(frameon=False, fontsize=8.5)
    fig.tight_layout(); fig.savefig(os.path.join(out, 'fig5_cube_history.png')); plt.close(fig)


if __name__ == '__main__':
    src = sys.argv[1]
    hist = {}
    if os.path.isdir(src):
        res, hist = from_suite(src)
        out = sys.argv[2] if len(sys.argv) > 2 else os.path.join(src, 'FIGURES')
        os.makedirs(out, exist_ok=True)
        write_csv(res, os.path.join(out, 'results.csv'))
    else:
        res = from_csv(src)
        out = sys.argv[2] if len(sys.argv) > 2 else os.path.join(os.path.dirname(os.path.abspath(src)), 'FIGURES')
        os.makedirs(out, exist_ok=True)
    fig_grid(res, out); fig_time(res, out); fig_scheme(res, out); fig_cubes(res, out)
    fig_cube_history(hist, out)
    print('figures in', out)
