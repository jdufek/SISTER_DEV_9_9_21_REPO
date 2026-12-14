#!/usr/bin/env python3
"""Model vs exact solution along lines through the center, in x, y and z.

    python3 profile_figures.py RUN_DIR [RUN_DIR ...] [--out OUT_DIR] [--times N]

For a hot-cube or sine run it draws, for N output times (default 3, spread over the run):
  top row     temperature along x, y (depth) and z through the cube center (sine: the
              peak): model as dots, exact solution as a line
  bottom row  model minus exact along the same lines
and prints the largest error along each direction and over the whole grid at each time.
Figures go to OUT_DIR (default RUN_DIR/FIGURES) as profiles_<run>.png.
"""
import argparse, os
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from validation_compare import read_run, centers, cube_reference, sine_reference

INK, INK2, GRID = '#191919', '#666666', '#e5e5e5'
SEQ = ['#9ec5f4', '#4f97ea', '#1d63b8', '#0e3a73']   # one hue, light -> dark = early -> late
plt.rcParams.update({'font.size': 9.5, 'axes.edgecolor': INK2, 'axes.labelcolor': INK,
                     'xtick.color': INK2, 'ytick.color': INK2, 'axes.spines.top': False,
                     'axes.spines.right': False, 'axes.grid': True, 'grid.color': GRID,
                     'grid.linewidth': 0.8, 'savefig.dpi': 200})


def exact(g, val, t):
    if val['case'] == 2:
        return cube_reference(g, val, t)
    steps = int(round(t / g['dt']))
    return sine_reference(g, val, t, steps, scheme=False)


def center_index(g, val):
    w, h, wz = g['size']
    if val['case'] == 2:
        mid = (0.5 * w, h - val['depth'], 0.5 * wz)
    else:   # sine peak: middle of the boundary cells
        mid = tuple(0.5 * (centers(n, d)[0] + centers(n, d)[-1]) for n, d in zip(g['n'], g['d']))
    return tuple(int(np.argmin(np.abs(centers(n, d) - m))) for n, d, m in zip(g['n'], g['d'], mid))


def lines(field, c):
    i, j, k = c
    return field[:, j, k], field[i, :, k], field[i, j, :]


def draw(run, out, ntimes):
    g, val, temps = read_run(run)
    name = os.path.basename(os.path.normpath(run))
    recs = list(range(1, len(temps)))                      # record 0 is the geotherm
    pick = sorted(set(recs[int(round(q))] for q in np.linspace(0, len(recs) - 1, ntimes)))
    c = center_index(g, val)
    h = g['size'][1]
    coords = [centers(g['n'][0], g['d'][0]) / 1000,
              (h - centers(g['n'][1], g['d'][1])) / 1000,   # depth below the top
              centers(g['n'][2], g['d'][2]) / 1000]
    focus = []
    for a in range(3):   # zoom on the part of each line that changes
        if val['case'] == 2:
            mid = coords[a][c[a]]
            half = max(4 * val['cube'] / 1000, 3.0)
            focus.append((max(mid - half, coords[a].min()), min(mid + half, coords[a].max())))
        else:
            focus.append((coords[a].min(), coords[a].max()))
    fig, ax = plt.subplots(2, 3, figsize=(11, 6.2), sharex='col',
                           gridspec_kw={'height_ratios': [2, 1.2]})
    colors = SEQ[-len(pick):] if len(pick) <= len(SEQ) else plt.cm.Blues(np.linspace(.35, 1, len(pick)))
    print(f'{name}: |model - exact| / amplitude; rms along the lines through the center, by direction;')
    print('  x<->z: largest change of the model field when x and z are swapped (equal grids only)')
    print(f'  {"time (kyr)":>10} {"grid max":>10} {"rms x":>10} {"rms depth":>10} {"rms z":>10} {"x<->z":>10}')
    for col, rec in zip(colors, pick):
        steps = rec * g['nwrite']
        t = steps * g['dt']
        T, E = temps[rec], exact(g, val, t)
        err = (T - E) / val['amp']
        tk = t / (86400 * 365.0) / 1000
        mx = []
        for a, (m, e, r, x) in enumerate(zip(lines(T, c), lines(E, c), lines(err, c), coords)):
            ax[0, a].plot(x, e, '-', color=col, lw=1.6, zorder=2)
            ax[0, a].plot(x, m, 'o', color=col, ms=3.2, mec='none', zorder=3,
                          label=f'{tk:g} kyr' if a == 0 else None)
            ax[1, a].plot(x, 100 * r, '-', color=col, lw=1.4)
            mx.append(np.sqrt((r ** 2).mean()))
        sym = (np.abs(T - T.transpose(2, 1, 0)).max() / val['amp']
               if g['n'][0] == g['n'][2] and g['d'][0] == g['d'][2] else float('nan'))
        print(f'  {tk:10.1f} {np.abs(err).max():10.2e} {mx[0]:10.2e} {mx[1]:10.2e} {mx[2]:10.2e} {sym:10.2e}')
    titles = ['x (east-west)', 'depth (y)', 'z (north-south)']
    for a in range(3):
        ax[0, a].set_title(f'along {titles[a]} through the center', loc='left', color=INK, fontsize=10)
        ax[1, a].set_xlabel(('depth' if a == 1 else titles[a].split()[0]) + ' (km)')
        ax[0, a].set_xlim(*focus[a])
        ax[1, a].axhline(0, color=INK2, lw=0.8)
    ax[0, 0].set_ylabel('temperature (°C)')
    ax[1, 0].set_ylabel('model − exact\n(% of amplitude)')
    # same error scale in all three directions, so they can be compared by eye
    lim = max(abs(l) for a in range(3) for l in ax[1, a].get_ylim())
    for a in range(3):
        ax[1, a].set_ylim(-lim, lim)
    from matplotlib.lines import Line2D
    handles = [Line2D([], [], marker='o', ls='none', color=INK2, ms=4, label='model (cell values)'),
               Line2D([], [], ls='-', color=INK2, label='exact solution')]
    handles += [Line2D([], [], ls='-', marker='o', color=col, ms=3.2, label=f'{(r * g["nwrite"] * g["dt"]) / (86400 * 365.0) / 1000:g} kyr')
                for col, r in zip(colors, pick)]
    fig.legend(handles=handles, loc='upper center', ncol=len(handles), frameon=False,
               bbox_to_anchor=(0.5, 1.0), fontsize=9)
    what = {1: 'sine mode', 2: f'{val["cube"] / 1000:g} km hot cube', 3: 'steady profile'}[val['case']]
    cell = ' x '.join(f'{d:g}' for d in g['d'])
    fig.suptitle(f'{name}: {what}, {cell} m cells, {g["dt"] / (86400 * 365.0):g}-yr steps',
                 x=0.01, ha='left', y=0.955, fontsize=11, color=INK)
    fig.tight_layout(rect=(0, 0, 1, 0.92))
    os.makedirs(out, exist_ok=True)
    p = os.path.join(out, f'profiles_{name}.png')
    fig.savefig(p); plt.close(fig)
    print('  ->', p)


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('runs', nargs='+')
    ap.add_argument('--out')
    ap.add_argument('--times', type=int, default=3)
    a = ap.parse_args()
    for r in a.runs:
        draw(r, a.out or os.path.join(r, 'FIGURES'), a.times)
