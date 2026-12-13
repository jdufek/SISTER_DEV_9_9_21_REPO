#!/usr/bin/env python3
"""Orders of accuracy from the sine runs of a conduction suite:
    python3 convergence.py SUITE_DIR
Grid series: sine_N<n>_dt<dt> with dt shrinking as dx^2 -> total error should fall as dx^2.
Time series: sine_N50_dt<dt> -> time-step error (vs the exact-in-time solution) should fall as dt."""
import math, os, re, sys

def final(run):
    rows = [l.split() for l in open(os.path.join(run, 'VALIDATION_RESULT')) if not l.startswith('#')]
    r = rows[-1]   # record steps time max rms max/scale scheme time grid
    return float(r[2]), float(r[5]), float(r[7]), float(r[8])

suite = sys.argv[1]
runs = {}
for d in os.listdir(suite):
    m = re.fullmatch(r'sine_N(\d+)_dt([\d.]+)', d)
    if m and os.path.exists(os.path.join(suite, d, 'VALIDATION_RESULT')):
        runs[(int(m.group(1)), float(m.group(2)))] = final(os.path.join(suite, d))

def series(title, keys, col, label):
    keys = sorted(keys)
    if len(keys) < 2:
        return
    print(title)
    prev = None
    for k in keys:
        t, total, terr, gerr = runs[k]
        e = {'total': total, 'time': terr}[col]
        h = k[0] if label == 'N' else k[1]
        order = ''
        if prev:
            ratio = (prev[1] / h) if label == 'dt' else (h / prev[1])
            order = f'  order {math.log(prev[0] / e) / math.log(ratio):.2f}' if e > 0 else ''
        print(f'  {label}={h:<8g} t={t:8.0f} yr  {col} err/amp {e:.3e}{order}')
        prev = (e, h)

grid = [k for k in runs if abs(k[1] - 100.0 * (50.0 / k[0]) ** 2) < 1e-9]
series('grid convergence (dt ~ dx^2; expect order 2)', grid, 'total', 'N')
series('time-step convergence at N=50 (expect order 1)', [k for k in runs if k[0] == 50], 'time', 'dt')
