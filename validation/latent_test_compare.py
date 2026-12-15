#!/usr/bin/env python3
"""Compare the cube-suite runs of four code versions and animate the magma reservoirs.

  python3 latent_test_compare.py [--prod DIR] [--latent DIR] [--liquidus DIR] [--v2 DIR] [--out DIR]
                                 [--runs PATTERN] [--no-anim]

Versions (default folders under /projects/dufeklab/$USER/SISTERS):
  production  CUBE_SUITE            a30de95 (tag cube-suite-2026-12)
  latent      CUBE_SUITE_LATENT     latent-heat-fix 697c10c (two latent-heat fixes)
  liquidus    CUBE_SUITE_LIQUIDUS   liquidus-intrusion ad0da5f (+ sills at the liquidus)
  v2          CUBE_SUITE_V2         cube-suite-v2 30f10ae (+ eruption record, floor-up compaction,
                                    sill size from INPUT, whole sill in the box, crust erupts)
Runs are matched by folder name (e.g. Felsic_F30_W3km_R0_modular); a run is used when
it exists in the production suite and at least one other. Only TEMP, MELT_FRACTION and
INPUT are read, one 3-D record at a time (plus the small intrusion and eruption records).
Versions differ in intruded volume (v2 sills are sized from INPUT), so summary.txt gives each
run's intruded volume (INTRUSION_VOLUME, up to the end time) next to the reservoir volumes.

MELT_FRACTION holds, at each output step, the melt fraction of each cell: the crust's in
crustal cells, the sill's in sill (material 2) cells. Reservoirs are defined from it:
mush = melt fraction >= 0.1, eruptible magma = melt fraction >= 0.5 (--mush, --erupt).
Volumes and pictures cover the intrusion region: the cube from INPUT (lines 62-72) plus a
margin of --margin km (default: the cube width, at least 3 km) on every side; melt elsewhere
(e.g. at the base of the domain) is left out of them but kept in timeseries.csv as
melt_domain_km3.

Writes to --out (default ./LATENT_TEST_COMPARE):
  summary.txt        per run and version: melt, mush and eruptible volume at the end and
                     at their peak, and the change from production
  timeseries.csv     the same quantities at every output, plus max/mean T change from production
  volumes.png, eruptible.png  melt and eruptible volume in the region against time, one panel per run
  eruptions.png      cumulative erupted volume against time (one marker per eruption) and,
                     below, the eruptible volume the model checks for eruption at each check
                     (ERUPTION_VOL_CHECK, much denser than the 3-D outputs), one column per run
  eruptions.txt      per run and version: number of eruptions, trigger volume (the melt in the
                     eruption zone that set it off; the old ERUPTION_VOLUME) and the melt volume
                     actually removed (only runs with ERUPTION_REMOVED, eruption-record and later)
  budget.txt         per run and version: intruded and erupted volume, intruded:erupted and
                     intrusive:extrusive ratios, and thermal energy intruded and erupted (also
                     written by --eruptions-only)
  reservoir_<run>.gif (or .mp4 when ffmpeg is available): melt fraction, side view (largest
                     value along z, x against depth) and map view (largest value along depth),
                     one column per version, one frame per output
"""
import argparse
import glob
import os
import shutil
import sys

import numpy as np

VERSIONS = [('production', 'CUBE_SUITE', '#5b5b5b'),
            ('latent', 'CUBE_SUITE_LATENT', '#257de0'),
            ('liquidus', 'CUBE_SUITE_LIQUIDUS', '#f47230'),
            ('v2', 'CUBE_SUITE_V2', '#00b894')]
LABEL = {'production': 'production (a30de95)',
         'latent': 'latent-heat fix (697c10c)',
         'liquidus': 'latent fix + liquidus sills (ad0da5f)',
         'v2': 'cube-suite-v2 (30f10ae)'}


def read_input(run):
    v = [l.strip() for l in open(os.path.join(run, 'INPUT'))]
    num = lambda i: float(v[i - 1].split()[0])
    g = dict(n=(int(num(2)), int(num(4)), int(num(6))),
             size=(num(8), num(10), num(12)), dt_yr=num(16), nwrite=int(num(20)))
    g['d'] = tuple(s / n for s, n in zip(g['size'], g['n']))
    # intrusion box (m): x from START_WIDTH, depth from START_DEPTH (top), z from START_WIDTHZ
    g['box'] = dict(x=(num(62), num(62) + num(64)), depth=(num(66), num(66) + num(68)),
                    z=(num(70), num(70) + num(72)))
    g['cell_km3'] = g['d'][0] * g['d'][1] * g['d'][2] / 1e9
    return g


def records(path, shape):
    """3-D records of a big-endian Fortran unformatted file, one at a time (others skipped)"""
    n = shape[0] * shape[1] * shape[2]
    with open(path, 'rb') as f:
        while True:
            h = f.read(4)
            if len(h) < 4:
                return
            L = int.from_bytes(h, 'big', signed=True)
            if L == 8 * n:
                a = np.fromfile(f, dtype='>f8', count=n)
                if a.size < n:
                    return                       # run still writing this record
                yield a.reshape(shape, order='F')
            else:
                f.seek(abs(L), 1)
            if len(f.read(4)) < 4:
                return


def region(g, margin_km):
    """index slices (I, J, K) and km limits of the intrusion box plus a margin"""
    b = g['box']
    m = (margin_km if margin_km is not None else max(3.0, (b['x'][1] - b['x'][0]) / 1000)) * 1000
    (nx, ny, nz), (dx, dy, dz), (W, H, Z) = g['n'], g['d'], g['size']
    x0, x1 = max(0, b['x'][0] - m), min(W, b['x'][1] + m)
    d0, d1 = max(0, b['depth'][0] - m), min(H, b['depth'][1] + m)
    z0, z1 = max(0, b['z'][0] - m), min(Z, b['z'][1] + m)
    I = slice(int(x0 // dx), int(np.ceil(x1 / dx)))
    J = slice(int((H - d1) // dy), int(np.ceil((H - d0) / dy)))      # J = 1 is the bottom
    K = slice(int(z0 // dz), int(np.ceil(z1 / dz)))
    km = dict(x=(I.start * dx / 1e3, I.stop * dx / 1e3), z=(K.start * dz / 1e3, K.stop * dz / 1e3),
              depth=((H - J.stop * dy) / 1e3, (H - J.start * dy) / 1e3))
    return (I, J, K), km


def analyse(run, g, mush, erupt, sl, ref=None):
    """per-output volumes and projections in the region sl; ref = production temperatures"""
    shape = g['n']
    temps = records(os.path.join(run, 'TEMP'), shape)
    next(temps, None)                            # record 1: the starting temperature profile
    out = []
    for k, (T, fall) in enumerate(zip(temps, records(os.path.join(run, 'MELT_FRACTION'), shape))):
        f = fall[sl]
        r = dict(step=(k + 1) * g['nwrite'], melt=f.sum() * g['cell_km3'],
                 melt_domain=fall.sum() * g['cell_km3'],
                 mush=(f >= mush).sum() * g['cell_km3'], erupt=(f >= erupt).sum() * g['cell_km3'],
                 Tmax=float(T.max()),
                 side=f.max(axis=2).T[::-1].astype(np.float32),     # rows: depth from the top
                 top=f.max(axis=1).T.astype(np.float32))            # rows: z
        r['time_kyr'] = r['step'] * g['dt_yr'] / 1000.0
        if ref is not None and k < len(ref):
            d = T[sl] - ref[k]
            r['dTmax'], r['dTmean'] = float(np.abs(d).max()), float(d.mean())
        out.append(r)
    return out


def production_temps(run, g, sl):
    temps = records(os.path.join(run, 'TEMP'), g['n'])
    next(temps, None)
    return [T[sl].astype(np.float32) for T in temps]


def main():
    root = f"/projects/dufeklab/{os.environ.get('USER', 'user')}/SISTERS"
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    for name, folder, _ in VERSIONS:
        flags = ['--' + name] + {'production': ['--prod'], 'latent': ['--lat'], 'liquidus': ['--liq']}.get(name, [])
        ap.add_argument(*flags, dest=name, default=os.path.join(root, folder))
    ap.add_argument('--out', default='LATENT_TEST_COMPARE')
    ap.add_argument('--runs', default='*_R0_modular', help='folder-name pattern (default *_R0_modular)')
    ap.add_argument('--mush', type=float, default=0.1)
    ap.add_argument('--erupt', type=float, default=0.5)
    ap.add_argument('--fps', type=float, default=2.0)
    ap.add_argument('--margin', type=float, default=None, help='km around the cube (default: cube width, >= 3)')
    ap.add_argument('--no-anim', action='store_true')
    ap.add_argument('--eruptions-only', action='store_true',
                    help='only the eruption files (fast: no TEMP or MELT_FRACTION read)')
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)

    names = sorted({os.path.basename(p) for name, _, _ in VERSIONS[1:]
                    for p in glob.glob(os.path.join(getattr(a, name), a.runs))
                    if os.path.isfile(os.path.join(p, 'INPUT'))})
    erupt_runs = {}
    for rn in names:
        have = {name: os.path.join(getattr(a, name), rn) for name, _, _ in VERSIONS
                if os.path.isfile(os.path.join(getattr(a, name), rn, 'ERUPTION_TIME_CHECK'))}
        if len(have) > 1:
            erupt_runs[rn] = have
    if erupt_runs:
        eruptions(erupt_runs, a)
    if a.eruptions_only:
        print(f'written to {os.path.abspath(a.out)}')
        return
    runs = {}
    for rn in names:
        have = {name: os.path.join(getattr(a, name), rn) for name, _, _ in VERSIONS
                if os.path.isfile(os.path.join(getattr(a, name), rn, 'MELT_FRACTION'))
                and os.path.isfile(os.path.join(getattr(a, name), rn, 'TEMP'))}
        if 'production' not in have:
            print(f'{rn}: no production TEMP/MELT_FRACTION in {a.production} -- skipped')
            continue
        runs[rn] = have
    if not runs:
        sys.exit('no runs to compare (check the suite folders and --runs)')

    results = {}
    for rn, have in runs.items():
        g = read_input(have['production'])
        print(f'{rn}: {g["n"]} cells, output every {g["nwrite"]} steps of {g["dt_yr"]:g} yr; '
              f'versions: {", ".join(have)}', flush=True)
        sl, km = region(g, a.margin)
        g['km'] = km
        print(f'  region: x {km["x"][0]:.1f}-{km["x"][1]:.1f} km, depth {km["depth"][0]:.1f}-'
              f'{km["depth"][1]:.1f} km, z {km["z"][0]:.1f}-{km["z"][1]:.1f} km', flush=True)
        ref = production_temps(have['production'], g, sl)
        res = {}
        for name, path in have.items():
            if read_input(path)['n'] != g['n']:
                print(f'  {name}: grid differs from production -- skipped'); continue
            res[name] = analyse(path, g, a.mush, a.erupt, sl, None if name == 'production' else ref)
            print(f'  {name}: {len(res[name])} outputs', flush=True)
        del ref
        g['paths'] = have
        results[rn] = (g, res)

    write_tables(results, a)
    plot_volumes(results, a)
    if not a.no_anim:
        for rn, (g, res) in results.items():
            animate(rn, g, res, a)
    print(f'written to {os.path.abspath(a.out)}')


def read_column(path):
    try:
        return [float(l.split()[0]) for l in open(path) if l.strip()]
    except (OSError, ValueError, IndexError):
        return []


def read_removed(run):
    """ERUPTION_REMOVED rows (step, trigger m3, ..., melt removed m3 in column 6), or None"""
    try:
        rows = [l.split() for l in open(os.path.join(run, 'ERUPTION_REMOVED')) if l.strip() and not l.startswith('#')]
        return [(float(r[0]), float(r[1]), float(r[5])) for r in rows if len(r) >= 6]
    except (OSError, ValueError):
        return None


def read_eruptions(run):
    """eruption steps, trigger and removed volumes (km^3; removed None for runs without
    ERUPTION_REMOVED), check steps and checked eruptible volumes (km^3)"""
    g = read_input(run)
    kyr = g['dt_yr'] / 1000.0
    ct = read_column(os.path.join(run, 'ERUPTION_TIME_CHECK'))
    cv = read_column(os.path.join(run, 'ERUPTION_VOL_CHECK'))
    m = min(len(ct), len(cv))                                # a running job may be mid-write
    rem = read_removed(run)
    if rem is not None:
        t = np.array([r[0] for r in rem]) * kyr
        trig = np.array([r[1] for r in rem]) / 1e9
        removed = np.array([r[2] for r in rem]) / 1e9
    else:                                                    # ERUPTION_VOLUME was the trigger volume
        et = read_column(os.path.join(run, 'ERUPTION_TIME'))
        ev = read_column(os.path.join(run, 'ERUPTION_VOLUME'))
        n = min(len(et), len(ev))
        t, trig, removed = np.array(et[:n]) * kyr, np.array(ev[:n]) / 1e9, None
    return dict(t=t, v=trig, removed=removed,
                ct=np.array(ct[:m]) * kyr, cv=np.array(cv[:m]) / 1e9,
                last_kyr=(ct[m - 1] * kyr) if m else 0.0)


RHO_MELT, CP_MELT, LATENT = 2750.0, 1100.0, 4.0e5   # rho_melt_basalt, cp_melt_basalt, Latentdike


def intrusion_temp(run):
    """sill intrusion temperature: the 'DikeTemp' line of fort.1000011 (liquidus-intrusion and
    later), else 1300 C (fixed DikeTemp of production and latent-heat-fix)"""
    try:
        for l in open(os.path.join(run, 'fort.1000011')):
            if 'DikeTemp' in l:
                return float(l.split()[-1]), False
    except (OSError, ValueError):
        pass
    return 1300.0, True


def budget(run, tend_kyr):
    """volumes (km^3) and thermal energies (J, relative to 0 C) intruded and erupted up to tend.
    Energies come from INTRUSION_ENERGY and ERUPTION_REMOVED column 10 when the run has them;
    otherwise they are estimated as rho*V*(cp*T+L) of fully molten magma at the intrusion
    temperature (erupted melt taken to leave at that temperature too)"""
    g = read_input(run)
    step = tend_kyr * 1000.0 / g['dt_yr'] + 1e-6
    T, t_guess = intrusion_temp(run)
    per_m3 = RHO_MELT * (CP_MELT * T + LATENT)
    b = dict(est=t_guess, removed=True)
    try:
        rows = [l.split() for l in open(os.path.join(run, 'INTRUSION_ENERGY')) if l.strip() and not l.startswith('#')]
        rows = [r for r in rows if float(r[0]) <= step]
        b['vi'] = sum(float(r[1]) for r in rows); b['ei'] = sum(float(r[2]) for r in rows)
    except (OSError, ValueError, IndexError):
        b['vi'] = intruded_km3(run, step) * 1e9; b['ei'] = b['vi'] * per_m3; b['est'] = True
    try:
        rows = [l.split() for l in open(os.path.join(run, 'ERUPTION_REMOVED')) if l.strip() and not l.startswith('#')]
        rows = [r for r in rows if float(r[0]) <= step]
        b['ve'] = sum(float(r[5]) for r in rows)
        if all(len(r) >= 10 for r in rows):
            b['ee'] = sum(float(r[9]) for r in rows)
        else:
            b['ee'] = b['ve'] * per_m3; b['est'] = True
    except (OSError, ValueError, IndexError):                # no ERUPTION_REMOVED: trigger volume only
        et = read_column(os.path.join(run, 'ERUPTION_TIME'))
        ev = read_column(os.path.join(run, 'ERUPTION_VOLUME'))
        b['ve'] = sum(v for s, v in zip(et, ev) if s <= step)
        b['ee'] = b['ve'] * per_m3; b['est'] = True; b['removed'] = False
    b['T'] = T
    return b


def write_budget(erupt_runs, data, a):
    L = ['Magma and heat budget, up to the last check time common to all versions of the run.',
         'intruded / erupted: volume (km^3, melt). erupted = melt removed (ERUPTION_REMOVED); for',
         'versions without it (marked t) the trigger volume, which overstates what left.',
         'I:E = intruded / erupted.  intrusive:extrusive = (intruded - erupted) / erupted, i.e. what',
         'stays in the crust against what erupts ("inf" when nothing erupted).',
         'Thermal energy relative to 0 C, rho*V*(cp*T + L) with rho 2750, cp 1100, L 4e5: intruded =',
         'the new sill cells at the intrusion temperature; erupted = the melt that leaves, at its',
         'temperature when erupted. Recorded by the model from cube-suite-v2 (INTRUSION_ENERGY,',
         'ERUPTION_REMOVED column 10); otherwise estimated (marked *) as fully molten magma at the',
         'intrusion temperature T for both. 1 EJ = 1e18 J.', '']
    for rn, d in data.items():
        tend = min(e['last_kyr'] for e in d.values())
        L.append(f'{rn}  (up to {tend:g} kyr)')
        L.append(f'  {"version":<12}{"T intr C":>9}{"intruded":>10}{"erupted":>10}{"I:E":>8}{"intr:extr":>11}'
                 f'{"E in EJ":>10}{"E out EJ":>10}{"out/in":>8}')
        for name, _, _ in VERSIONS:
            if name not in erupt_runs[rn]:
                continue
            b = budget(erupt_runs[rn][name], tend)
            vi, ve = b['vi'] / 1e9, b['ve'] / 1e9
            ie = f'{vi / ve:.2f}' if ve > 0 else 'inf'
            ix = f'{(vi - ve) / ve:.2f}' if ve > 0 else 'inf'
            fl = ('*' if b['est'] else ' ') + (' ' if b['removed'] else 't')
            L.append(f'  {name:<12}{b["T"]:>9.0f}{vi:>10.3f}{ve:>10.3f}{ie:>8}{ix:>11}'
                     f'{b["ei"] / 1e18:>10.2f}{b["ee"] / 1e18:>10.2f}'
                     f'{(100 * b["ee"] / b["ei"] if b["ei"] > 0 else 0):>7.0f}% {fl}')
        L.append('')
    txt = '\n'.join(L)
    open(os.path.join(a.out, 'budget.txt'), 'w').write(txt + '\n')
    print(txt)


def eruptions(erupt_runs, a):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    data = {rn: {name: read_eruptions(p) for name, p in have.items()} for rn, have in erupt_runs.items()}
    L = ['Eruptions. trigger = melt in eruption-zone cells above the critical melt fraction when the',
         'model erupts (what ERUPTION_VOLUME held before eruption-record); removed = melt volume the',
         'eruption actually takes out (ERUPTION_REMOVED; "-" for versions without it). Totals up to',
         'the last check time common to all versions of the run (in brackets: change from production).', '']
    for rn, d in data.items():
        tend = min(e['last_kyr'] for e in d.values())
        L.append(f'{rn}  (up to {tend:g} kyr)')
        L.append(f'  {"version":<12}{"eruptions":>10}{"trigger km3":>12}{"":>9}{"mean km3":>10}{"largest km3":>13}'
                 f'{"removed km3":>13}')
        base = None
        for name, _, _ in VERSIONS:
            if name not in d:
                continue
            e = d[name]; keep = e['t'] <= tend + 1e-9
            v = e['v'][keep]; tot = v.sum()
            if name == 'production':
                base = tot
            rel = '' if name == 'production' or base is None else (
                f'({100 * (tot / base - 1):+.0f}%)' if base > 0 else '(n/a)')
            rm = '-' if e['removed'] is None else f"{e['removed'][keep].sum():.3f}"
            L.append(f'  {name:<12}{len(v):>10}{tot:>12.3f} {rel:<8}{(v.mean() if len(v) else 0):>10.3f}'
                     f'{(v.max() if len(v) else 0):>13.3f}{rm:>13}')
        L.append('')
    txt = '\n'.join(L)
    open(os.path.join(a.out, 'eruptions.txt'), 'w').write(txt + '\n')
    print(txt)
    write_budget(erupt_runs, data, a)

    rns = list(data)
    fig, axs = plt.subplots(2, len(rns), figsize=(max(9.0, 3.6 * len(rns)), 6.4), squeeze=False, sharex='col')
    for j, rn in enumerate(rns):
        for name, _, color in VERSIONS:
            if name not in data[rn]:
                continue
            e = data[rn][name]
            if len(e['t']):
                t = np.concatenate([[0.0], np.repeat(e['t'], 2), [e['last_kyr']]])
                c = np.concatenate([[0.0, 0.0], np.repeat(np.cumsum(e['v']), 2)])
                axs[0][j].plot(t, c, color=color, lw=1.8, label=LABEL[name])
                axs[0][j].plot(e['t'], np.cumsum(e['v']), 'o', color=color, ms=3)
                if e['removed'] is not None:
                    c = np.concatenate([[0.0, 0.0], np.repeat(np.cumsum(e['removed']), 2)])
                    axs[0][j].plot(t, c, color=color, lw=1.2, ls='--')
            else:
                axs[0][j].plot([0, e['last_kyr']], [0, 0], color=color, lw=1.8, label=LABEL[name])
            axs[1][j].plot(e['ct'], e['cv'], color=color, lw=1.0, label=LABEL[name])
        axs[0][j].set_title(rn.replace('_R0_modular', ''), fontsize=10)
        axs[1][j].set_xlabel('time (kyr)')
        for ax in axs[:, j]:
            ax.grid(alpha=0.25); ax.spines[['top', 'right']].set_visible(False)
    axs[0][0].set_ylabel('cumulative trigger volume (km$^3$)\ndashed: melt removed')
    axs[1][0].set_ylabel('eruptible volume at\neach check (km$^3$)')
    h, l = axs[0][0].get_legend_handles_labels()
    fig.legend(h, l, loc='upper center', ncol=min(4, len(l)) or 1, frameon=False, fontsize=9)
    fig.tight_layout(rect=(0, 0, 1, 1 - 0.5 / fig.get_figheight()))
    fig.savefig(os.path.join(a.out, 'eruptions.png'), dpi=150)
    plt.close(fig)


def intruded_km3(run, step):
    """intruded volume (km^3) up to step: INTRUSION_VOLUME has one line per intrusion, at the
    steps in INTRUSION_TIME"""
    t = read_column(os.path.join(run, 'INTRUSION_TIME'))
    v = read_column(os.path.join(run, 'INTRUSION_VOLUME'))
    return sum(x for s, x in zip(t, v) if s <= step) / 1e9 if t and v else float('nan')


def write_tables(results, a):
    with open(os.path.join(a.out, 'timeseries.csv'), 'w') as f:
        f.write('run,version,step,time_kyr,melt_km3,mush_km3,erupt_km3,melt_domain_km3,Tmax_C,'
                'max_abs_dT_vs_production_C,mean_dT_vs_production_C\n')
        for rn, (g, res) in results.items():
            for name, rows in res.items():
                for r in rows:
                    f.write(f"{rn},{name},{r['step']},{r['time_kyr']:.3f},{r['melt']:.5f},{r['mush']:.5f},"
                            f"{r['erupt']:.5f},{r['melt_domain']:.5f},{r['Tmax']:.2f},{r.get('dTmax', float('nan')):.3f},"
                            f"{r.get('dTmean', float('nan')):.5f}\n")
    L = [f'Reservoir comparison. mush: melt fraction >= {a.mush:g}; eruptible: >= {a.erupt:g}.',
         'Volumes in km^3 (melt = sum of melt fraction x cell volume) in the intrusion region',
         '(cube + margin; T changes also there). "end" = last output common to all versions;',
         'change from production in brackets.', '']
    for rn, (g, res) in results.items():
        n = min(len(rows) for rows in res.values())
        if n == 0:
            L.append(f'{rn}: no outputs yet'); continue
        t = res['production'][n - 1]['time_kyr']
        km = g['km']
        L.append(f'{rn}  (end = output {n}, {t:g} kyr; region x {km["x"][0]:.1f}-{km["x"][1]:.1f}, '
                 f'depth {km["depth"][0]:.1f}-{km["depth"][1]:.1f}, z {km["z"][0]:.1f}-{km["z"][1]:.1f} km)')
        L.append(f'  {"version":<12}{"intruded":>9}{"melt end":>11}{"mush end":>18}{"erupt end":>18}'
                 f'{"melt peak (kyr)":>22}{"erupt peak (kyr)":>22}{"max|dT| end":>13}')
        base = res['production'][n - 1]
        for name, rows in res.items():
            r = rows[n - 1]
            pm = max(rows[:n], key=lambda x: x['melt']); pe = max(rows[:n], key=lambda x: x['erupt'])
            rel = lambda key: '' if name == 'production' else (
                f' ({100 * (r[key] / base[key] - 1):+.0f}%)' if base[key] > 0 else ' (n/a)')
            L.append(f'  {name:<12}{intruded_km3(g["paths"][name], r["step"]):>9.2f}{r["melt"]:>8.3f}{rel("melt"):<7}{r["mush"]:>9.3f}{rel("mush"):<9}'
                     f'{r["erupt"]:>9.3f}{rel("erupt"):<9}{pm["melt"]:>9.3f} ({pm["time_kyr"]:>6.1f}) '
                     f'{pe["erupt"]:>9.3f} ({pe["time_kyr"]:>6.1f})  '
                     f'{r.get("dTmax", 0.0):>8.1f} C')
        L.append('')
    txt = '\n'.join(L)
    open(os.path.join(a.out, 'summary.txt'), 'w').write(txt + '\n')
    print(txt)


def plot_volumes(results, a):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    rns = list(results)
    comps = sorted({rn.split('_')[0] for rn in rns})
    cols = sorted({rn.split('_W')[1].split('_')[0] for rn in rns if '_W' in rn},
                  key=lambda s: float(s.rstrip('km') or 0)) or ['']
    for key, title, fname in [('melt', 'total melt volume (km$^3$)', 'volumes.png'),
                              ('erupt', f'eruptible volume, melt fraction $\\geq$ {a.erupt:g} (km$^3$)',
                               'eruptible.png')]:
        fig, axs = plt.subplots(len(comps), len(cols), figsize=(max(9.0, 4.2 * len(cols)), 3.2 * len(comps) + 0.8),
                                squeeze=False, sharex=True)
        for rn, (g, res) in results.items():
            i = comps.index(rn.split('_')[0])
            j = cols.index(rn.split('_W')[1].split('_')[0]) if '_W' in rn else 0
            ax = axs[i][j]
            for name, _, color in VERSIONS:
                if name in res and res[name]:
                    ax.plot([r['time_kyr'] for r in res[name]], [r[key] for r in res[name]],
                            color=color, lw=2, marker='o', ms=3, label=LABEL[name])
            ax.set_title(rn.replace('_R0_modular', ''), fontsize=10)
            ax.grid(alpha=0.25)
            ax.spines[['top', 'right']].set_visible(False)
        for ax in axs[-1]:
            ax.set_xlabel('time (kyr)')
        for row in axs:
            row[0].set_ylabel(title, fontsize=9)
        h, l = axs[0][0].get_legend_handles_labels()
        fig.legend(h, l, loc='upper center', ncol=min(4, len(l)) or 1, frameon=False, fontsize=9)
        fig.tight_layout(rect=(0, 0, 1, 1 - 0.5 / fig.get_figheight()))
        fig.savefig(os.path.join(a.out, fname), dpi=150)
        plt.close(fig)


def animate(rn, g, res, a):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib import animation
    from matplotlib.colors import LinearSegmentedColormap
    names = [n for n, _, _ in VERSIONS if n in res and res[n]]
    nfr = min(len(res[n]) for n in names)
    if nfr == 0:
        return
    km = g['km']
    (x0, x1), (d0, d1), (z0, z1) = km['x'], km['depth'], km['z']
    # one hue, light to dark (melt fraction 0 -> 1)
    cmap = LinearSegmentedColormap.from_list('melt', ['#fbf7f2', '#f7c58f', '#f47230', '#b8401a', '#5c1c0a'])
    aspect_side = (d1 - d0) / max(x1 - x0, 1e-9)
    aspect_top = (z1 - z0) / max(x1 - x0, 1e-9)
    fig, axs = plt.subplots(2, len(names), figsize=(4.0 * len(names) + 1.2, 4.0 * (aspect_side + aspect_top) + 1.6),
                            squeeze=False, gridspec_kw=dict(height_ratios=[max(aspect_side, .25), max(aspect_top, .25)]))
    ims = []
    for j, n in enumerate(names):
        r = res[n][0]
        im1 = axs[0][j].imshow(r['side'], cmap=cmap, vmin=0, vmax=1, extent=(x0, x1, d1, d0),
                               interpolation='nearest', origin='upper')
        im2 = axs[1][j].imshow(r['top'], cmap=cmap, vmin=0, vmax=1, extent=(x0, x1, z0, z1),
                               interpolation='nearest', origin='lower')
        axs[0][j].set_xlim(x0, x1); axs[0][j].set_ylim(d1, d0)
        axs[1][j].set_xlim(x0, x1); axs[1][j].set_ylim(z0, z1)
        axs[0][j].set_title(LABEL[n], fontsize=9)
        axs[1][j].set_xlabel('x (km)')
        ims.append((im1, im2))
    axs[0][0].set_ylabel('depth (km)\nside view: max along z')
    axs[1][0].set_ylabel('z (km)\nmap view: max along depth')
    b = g['box']
    for j in range(len(names)):                  # the intrusion box (dashed)
        axs[0][j].add_patch(plt.Rectangle((b['x'][0] / 1e3, b['depth'][0] / 1e3), (b['x'][1] - b['x'][0]) / 1e3,
                            (b['depth'][1] - b['depth'][0]) / 1e3, fill=False, ls='--', lw=0.7, ec='#5b5b5b'))
        axs[1][j].add_patch(plt.Rectangle((b['x'][0] / 1e3, b['z'][0] / 1e3), (b['x'][1] - b['x'][0]) / 1e3,
                            (b['z'][1] - b['z'][0]) / 1e3, fill=False, ls='--', lw=0.7, ec='#5b5b5b'))
    cb = fig.colorbar(ims[0][0], ax=axs, shrink=0.8, pad=0.02)
    cb.set_label('melt fraction')
    head = fig.suptitle('', fontsize=11)
    contours = []

    def draw(k):
        for c in contours:
            c.remove()
        contours.clear()
        for j, n in enumerate(names):
            r = res[n][k]
            ims[j][0].set_data(r['side']); ims[j][1].set_data(r['top'])
            for ax, fld, (ya, yb) in [(axs[0][j], r['side'], (d0, d1)), (axs[1][j], r['top'], (z0, z1))]:
                if fld.max() >= a.erupt:
                    ny, nx = fld.shape
                    xs = x0 + (np.arange(nx) + 0.5) * (x1 - x0) / nx
                    ys = ya + (np.arange(ny) + 0.5) * (yb - ya) / ny   # side rows run from the top down
                    contours.append(ax.contour(xs, ys, fld, levels=[a.erupt], colors='#1d1d1d', linewidths=0.8))
        r0 = res[names[0]][k]
        head.set_text(f'{rn}   t = {r0["time_kyr"]:.1f} kyr (step {r0["step"]})   '
                      f'black line: melt fraction {a.erupt:g}; dashed: intrusion box')
        return []

    ani = animation.FuncAnimation(fig, draw, frames=nfr, interval=1000 / a.fps, blit=False)
    if shutil.which('ffmpeg'):
        path = os.path.join(a.out, f'reservoir_{rn}.mp4')
        ani.save(path, writer=animation.FFMpegWriter(fps=a.fps), dpi=110)
    else:
        path = os.path.join(a.out, f'reservoir_{rn}.gif')
        ani.save(path, writer=animation.PillowWriter(fps=a.fps), dpi=90)
    draw(nfr - 1)
    fig.savefig(os.path.join(a.out, f'reservoir_{rn}_last.png'), dpi=130)
    plt.close(fig)
    print(f'  {os.path.basename(path)}', flush=True)


if __name__ == '__main__':
    main()
