#!/usr/bin/env python3
"""Compare a conduction-validation run (model built from branch conduction-validation,
run with a VALIDATION file) against its exact solution.

    python3 validation_compare.py RUN_DIR [RUN_DIR ...]

For each run it reads INPUT, VALIDATION and TEMP and writes RUN_DIR/VALIDATION_RESULT
(one line per output time plus a summary line), and prints the summary line.

Two references are used for the sine case:
  analytic  the continuous solution (decay rate kappa*pi^2*sum 1/L^2): the difference
            is the model's discretization error, which should shrink with dx and dt.
  scheme    what this numerical method should give exactly (implicit 3-point step in
            x, then y, then z, with the correct coefficients): a difference beyond
            round-off means the code does not do what the method says.
"""
import math, os, sys
import numpy as np

TOL_SCHEME = 1e-6    # sine and cube cases, relative to amplitude: code matches its own method
TOL_STEADY = 1e-6    # steady case, deg C per deg C of Tbot-Ttop


def records(path):
    """Fortran unformatted sequential records (either byte order)."""
    with open(path, 'rb') as f:
        data = f.read()
    n = int.from_bytes(data[:4], 'big')
    order = 'big' if 0 < n < len(data) else 'little'
    dt = '>f8' if order == 'big' else '<f8'
    pos = 0
    while pos + 4 <= len(data):
        n = int.from_bytes(data[pos:pos + 4], order)
        yield np.frombuffer(data[pos + 4:pos + 4 + n], dtype=dt)
        pos += n + 8


def read_lines(path):
    return open(path).read().split('\n')


def read_run(run):
    inp = read_lines(os.path.join(run, 'INPUT'))
    nx, ny, nz = int(inp[1]), int(inp[3]), int(inp[5])
    width, height, widthz = float(inp[7]), float(inp[9]), float(inp[11])
    dt = float(inp[15]) * 86400.0 * 365.0
    nwrite = int(inp[19])
    v = read_lines(os.path.join(run, 'VALIDATION'))
    val = dict(case=int(v[1].split()[0]))
    for name, line in zip(['k', 'rho', 'cp', 'T0', 'amp', 'cube', 'depth', 'Tbot', 'Ttop'],
                          [3, 5, 7, 9, 11, 13, 15, 17, 19]):
        val[name] = float(v[line].split()[0])
    g = dict(n=(nx, ny, nz), d=(width / nx, height / ny, widthz / nz),
             size=(width, height, widthz), dt=dt, nwrite=nwrite)
    temps = [r.reshape((nx, ny, nz), order='F') for r in records(os.path.join(run, 'TEMP'))]
    return g, val, temps


def centers(n, d):
    return (np.arange(n) + 0.5) * d


def sine_reference(g, val, t, steps, scheme):
    """scheme=False: continuous solution; True: the implicit x, y, z steps exactly;
    'semi': the spatial discretization integrated exactly in time (no time-step error)."""
    (nx, ny, nz), (dx, dy, dz) = g['n'], g['d']
    kappa = val['k'] / (val['rho'] * val['cp'])
    shape = []
    rate = 0.0
    amp = 1.0
    for n, d in zip(g['n'], g['d']):
        L = (n - 1) * d
        xi = (centers(n, d) - 0.5 * d) / L
        shape.append(np.sin(math.pi * xi))
        if scheme == 'semi':
            lam = 4.0 / d ** 2 * math.sin(math.pi * d / (2.0 * L)) ** 2
            rate += kappa * lam
        elif scheme:
            lam = 4.0 / d ** 2 * math.sin(math.pi * d / (2.0 * L)) ** 2
            amp *= (1.0 / (1.0 + kappa * g['dt'] * lam)) ** steps
        else:
            rate += kappa * math.pi ** 2 / L ** 2
    if scheme in (False, 'semi'):
        amp = math.exp(-rate * t)
    f = shape[0][:, None, None] * shape[1][None, :, None] * shape[2][None, None, :]
    return val['T0'] + val['amp'] * amp * f


def cube_reference(g, val, t):
    """Exact solution for a box of excess temperature amp cooling by conduction, with
    each face of the domain (the centers of the first and last cells, held at T0) taken
    into account by one image box on each side: a product over x, y, z of
    0.5*[erf((x-lo)/s) - erf((x-hi)/s)], s = 2*sqrt(kappa*t), minus the images."""
    kappa = val['k'] / (val['rho'] * val['cp'])
    w, h, wz = g['size']
    mid = (0.5 * w, h - val['depth'], 0.5 * wz)
    erf = np.vectorize(math.erf)
    out = []
    for axis, (n, d) in enumerate(zip(g['n'], g['d'])):
        x = centers(n, d)
        inside = np.abs(x - mid[axis]) < 0.5 * val['cube']   # cells the model filled
        lo, hi = x[inside].min() - 0.5 * d, x[inside].max() + 0.5 * d
        a, b = x[0], x[-1]                                   # boundary cells
        def box(l, u):
            if t == 0:
                return ((x > l) & (x < u)).astype(float)
            s = 2.0 * math.sqrt(kappa * t)
            return 0.5 * (erf((x - l) / s) - erf((x - u) / s))
        p = box(lo, hi) - box(2 * a - hi, 2 * a - lo) - box(2 * b - hi, 2 * b - lo)
        p[0] = p[-1] = 0.0
        out.append(p)
    f = out[0][:, None, None] * out[1][None, :, None] * out[2][None, None, :]
    return val['T0'] + val['amp'] * f


def cube_scheme(g, val, steps_list):
    """What the method gives exactly for the cube: with constant properties the implicit
    x, y and z steps act on one axis each, so a product starting field stays a product and
    each factor is a 1-D implicit solve with the ends held at zero excess."""
    kappa = val['k'] / (val['rho'] * val['cp'])
    w, h, wz = g['size']
    mid = (0.5 * w, h - val['depth'], 0.5 * wz)
    ops, f0 = [], []
    for axis, (n, d) in enumerate(zip(g['n'], g['d'])):
        x = centers(n, d)
        f = (np.abs(x - mid[axis]) < 0.5 * val['cube']).astype(float)
        f[0] = f[-1] = 0.0
        r = kappa * g['dt'] / d ** 2
        M = np.eye(n) * (1 + 2 * r) - r * (np.eye(n, k=1) + np.eye(n, k=-1))
        M[0, :] = 0; M[-1, :] = 0; M[0, 0] = M[-1, -1] = 1
        ops.append(np.linalg.inv(M)); f0.append(f)
    out, done = {}, 0
    for st in sorted(steps_list):
        for _ in range(st - done):
            f0 = [op @ f for op, f in zip(ops, f0)]
        done = st
        out[st] = val['T0'] + val['amp'] * (f0[0][:, None, None] * f0[1][None, :, None]
                                           * f0[2][None, None, :])
    return out


def steady_reference(g, val):
    ny = g['n'][1]
    prof = val['Tbot'] + (val['Ttop'] - val['Tbot']) * np.arange(ny) / (ny - 1)
    return np.broadcast_to(prof[None, :, None], g['n'])


def compare(run):
    g, val, temps = read_run(run)
    case = val['case']
    lines = ['# record  steps  time_yr  max_abs_err  rms_err  max_err/scale  ' +
             ('scheme_err/scale  time_err/scale  space_err/scale' if case == 1 else
              'scheme_err/scale' if case == 2 else '')]
    if case == 2:
        cube_sch = cube_scheme(g, val, [i * g['nwrite'] for i in range(1, len(temps))])
    first = None
    worst = worst_scheme = 0.0
    scale = abs(val['amp']) if case in (1, 2) else abs(val['Tbot'] - val['Ttop'])
    # record 1 is the normal geotherm written before validation set-up; skip it
    for i, T in enumerate(temps[1:], start=1):
        # TEMP records: 1 geotherm, then one every nwrite steps starting at step nwrite
        steps = i * g['nwrite']
        t = steps * g['dt']
        if case == 1:
            ref = sine_reference(g, val, t, steps, scheme=False)
            sch = sine_reference(g, val, t, steps, scheme=True)
            semi = sine_reference(g, val, t, steps, scheme='semi')
        elif case == 2:
            ref = cube_reference(g, val, t)
        else:
            ref = steady_reference(g, val)
        err = T - ref
        mx, rms = float(np.abs(err).max()), float(np.sqrt((err ** 2).mean()))
        worst = max(worst, mx / scale)
        extra = ''
        if first is None:
            first = mx / scale
        if case == 2:
            es = float(np.abs(T - cube_sch[steps]).max()) / scale
            worst_scheme = max(worst_scheme, es)
            extra = f'  {es:.3e}'
            last_a = mx / scale
        if case == 1:
            es = float(np.abs(T - sch).max()) / scale
            worst_scheme = max(worst_scheme, es)
            et = float(np.abs(T - semi).max()) / scale      # time-step error
            ex = float(np.abs(semi - ref).max()) / scale    # grid error
            last_t, last_x, last_a = et, ex, mx / scale
            extra = f'  {es:.3e}  {et:.3e}  {ex:.3e}'
        lines.append(f'{i:7d} {steps:6d} {t / (86400 * 365.0):9.1f}  '
                     f'{mx:.4e}  {rms:.4e}  {mx / scale:.4e}{extra}')
    if case == 1:
        ok = worst_scheme < TOL_SCHEME
        summary = (f'case 1 sine: scheme err/amp {worst_scheme:.3e} (tolerance {TOL_SCHEME:g}) -> '
                   f'{"PASS" if ok else "FAIL"}; at the end, err/amp {last_a:.3e} = time '
                   f'{last_t:.3e} + grid {last_x:.3e}')
    elif case == 2:
        ok = worst_scheme < TOL_SCHEME
        summary = (f'case 2 hot cube: scheme err/amp {worst_scheme:.3e} (tolerance {TOL_SCHEME:g}) -> '
                   f'{"PASS" if ok else "FAIL"}; vs exact solution err/amp {first:.3e} at the first '
                   f'output, {last_a:.3e} at the end')
    else:
        ok = worst < TOL_STEADY
        summary = (f'case 3 steady: max change/(Tbot-Ttop) {worst:.3e} (tolerance {TOL_STEADY:g}) -> '
                   f'{"PASS" if ok else "FAIL"}')
    lines.append('# ' + summary)
    open(os.path.join(run, 'VALIDATION_RESULT'), 'w').write('\n'.join(lines) + '\n')
    return summary, worst, worst_scheme, ok


if __name__ == '__main__':
    bad = 0
    for run in sys.argv[1:]:
        try:
            s, *_ , ok = compare(run)
        except Exception as e:
            s, ok = f'ERROR {e}', False
        bad += not ok
        print(f'{os.path.basename(os.path.normpath(run))}: {s}')
    sys.exit(1 if bad else 0)
