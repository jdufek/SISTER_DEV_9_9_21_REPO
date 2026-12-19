"""check_mc.py TABLE_DIR [MC_GRID] [SOLIDUS_MIN SOLIDUS_DT_MAX] -- builds the melting curves from TEMPERATURE_TABLE_n
independently of melt_curve.f90 (same rules: rows of 0 and 2 K gap-filler rows at the bottom dropped, rows below
SOLIDUS_MIN dropped, points < 1 C above the last merged, last point f=1, solidus from the first segment within
SOLIDUS_DT_MAX of the first point and not below SOLIDUS_MIN; columns 1 kbar apart from 6 kbar for material 1, 1 kbar
for the others; linear in pressure between columns) and compares f and slope with MC_GRID of test_mc.exe. Also checks
that every table row used is on the curve."""
import sys
import numpy as np
TD = sys.argv[1]; G = sys.argv[2] if len(sys.argv) > 2 else 'MC_GRID'
SMIN, DTMAX = (float(sys.argv[3]), float(sys.argv[4])) if len(sys.argv) > 4 else (650.0, 100.0)
P1 = {1: 6.0, 2: 1.0, 3: 1.0, 4: 1.0, 5: 1.0, 6: 1.0, 11: 1.0}

def column(tb):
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
    if len(T) >= 2:
        ts = T[0] - F[0] / ((F[1] - F[0]) / (T[1] - T[0]))
    else:
        ts = T[0] - DTMAX
    ts = max(ts, T[0] - DTMAX, SMIN); ts = min(ts, T[0] - 1.0)
    return np.array([ts] + T), np.array([0.0] + F), k0

def fcol(T, F, t):
    if t <= T[0]:
        return 0.0, 0.0
    if t >= T[-1]:
        return 1.0, 0.0
    k = np.searchsorted(T, t, side='right') - 1
    s = (F[k + 1] - F[k]) / (T[k + 1] - T[k])
    return F[k] + s * (t - T[k]), s

curves = {}
for m in P1:
    tb = np.loadtxt(f'{TD}/TEMPERATURE_TABLE_{m}').reshape(-1)[:200].reshape(20, 10)
    curves[m] = [column(tb[:, p]) for p in range(10)]
curves[7] = [(np.array([1300.0, 1500.0]), np.array([0.0, 1.0]), 0)] * 10
P1[7] = 1.0

def f(m, pk, t):
    x = pk - P1[m] + 1.0
    if x <= 1:
        return fcol(*curves[m][0][:2], t)
    if x >= 10:
        return fcol(*curves[m][9][:2], t)
    a = int(x); w = x - a
    fa, sa = fcol(*curves[m][a - 1][:2], t); fb, sb = fcol(*curves[m][a][:2], t)
    return (1 - w) * fa + w * fb, (1 - w) * sa + w * sb

g = np.loadtxt(G)
bad = 0; emax = smax = 0.0
for m, pk, t, ff, ss in g:
    fr, sr = f(int(m), pk, t)
    e = abs(fr - ff); emax = max(emax, e)
    if sr > 0 and ss > 0:
        smax = max(smax, abs(sr - ss) / sr)
    if e > 1e-6:
        bad += 1
print(f'MC_GRID: {len(g)} points, |f python - f fortran| max {emax:.2e}, slope rel. diff max {smax:.2e} '
      f'(away from corners), points off by > 1e-6: {bad}')
# table rows on the curve
off = 0; n = 0
for m in (1, 2, 3, 4, 5, 6, 11):
    tb = np.loadtxt(f'{TD}/TEMPERATURE_TABLE_{m}').reshape(-1)[:200].reshape(20, 10)
    for p in range(10):
        T, F, k0 = curves[m][p]
        for k in range(k0, 20):
            if tb[k, p] <= 0:
                continue
            n += 1
            fv, _ = fcol(T, F, tb[k, p])
            want = 0.05 * (k + 1)
            # a merged point (< 1 C from the next) may sit up to one bin low
            if not (abs(fv - want) < 1e-9 or (k < 19 and tb[k + 1, p] - tb[k, p] <= 1.0 and want - 0.05 * 2 < fv <= want + 0.05 + 1e-9)):
                off += 1
                print('  off curve: mat', m, 'col', p + 1, 'row', k + 1, 'T', tb[k, p], 'f', fv, 'table', want)
print(f'table rows used: {n}, off the curve: {off}')
