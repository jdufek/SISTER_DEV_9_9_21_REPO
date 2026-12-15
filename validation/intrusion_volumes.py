#!/usr/bin/env python3
"""Intruded volume of cube-suite runs against the volume the INPUT settings should give.

  python3 intrusion_volumes.py SUITE_DIR [SUITE_DIR ...]      (each: folders of runs)
  python3 intrusion_volumes.py RUN_DIR ...                    (or run folders directly)

Recorded: INTRUSION_TIME (one line per intrusion, its step) and INTRUSION_VOLUME (one line
per intrusion, its volume in m^3); TIMESTEPS (one line per step) gives how far the run got.

Expected, from INPUT and the model's integer arithmetic (setup_intrusion_schedule.f90,
intrude_dikes_sills.f90):
  SILL_WIDTH = int(SILL_THICKNESS) / (int(HEIGHT)/BASE_Y)    cells thick
  SILL_P1    = int(SILL_LENGTH) / (int(WIDTH)/BASE_X),  PDIKE = int(DIKE_WIDTH) / (int(WIDTH)/BASE_X)
  half-widths randomX, randomZ = int(ran2*SILL_P1), redrawn while < PDIKE (uniform over
  PDIKE..SILL_P1-1), and a sill covers 2*randomX x 2*randomZ x SILL_WIDTH cells;
  intervals int(2*ran2*FREQUENCY) steps, mean FREQUENCY - 0.5.
"""
import glob
import os
import sys


def inp(run):
    v = [l.strip() for l in open(os.path.join(run, 'INPUT'))]
    return lambda i: float(v[i - 1].split()[0])


def lines(path):
    try:
        return [l.split()[0] for l in open(path) if l.strip()]
    except OSError:
        return None


def check(run):
    n = inp(run)
    nx, ny, nz = int(n(2)), int(n(4)), int(n(6))
    W, H, Z = n(8), n(10), n(12)
    F, steps_total = n(14), int(n(18))
    cell = (W / nx) * (H / ny) * (Z / nz)
    sw = int(n(28)) // (int(H) // ny)
    p1 = int(n(30)) // (int(W) // nx)
    pd = int(n(48)) // (int(W) // nx)
    if pd >= p1:
        return None, f'SILL_P1 {p1} <= PDIKE {pd}: the half-width loop never ends'
    half = sum(range(pd, p1)) / (p1 - pd)                    # mean half-width (cells)
    sill = 4 * half * half * sw * cell                       # E[(2X)(2Z)] = 4 E[X] E[Z]
    t = lines(os.path.join(run, 'INTRUSION_TIME'))
    v = lines(os.path.join(run, 'INTRUSION_VOLUME'))
    ts = lines(os.path.join(run, 'TIMESTEPS'))
    if t is None or v is None:
        return None, 'no INTRUSION_TIME / INTRUSION_VOLUME'
    k = min(len(t), len(v))                                  # a running job may be mid-write
    vols = [float(x) for x in v[:k]]
    steps = int(float(ts[-1])) if ts else (int(float(t[k - 1])) if k else 0)
    vol = sum(vols) / 1e9
    exp_n = steps / (F - 0.5)
    return dict(F=F, steps=steps, steps_total=steps_total, n=k, exp_n=exp_n,
                vol=vol, exp_vol=exp_n * sill / 1e9, sill=sill / 1e9,
                mean=(vol / k) if k else 0.0, zero=sum(1 for x in vols if x == 0.0)), None


def main():
    runs = []
    for p in sys.argv[1:]:
        if os.path.isfile(os.path.join(p, 'INPUT')):
            runs.append(p)
        else:
            runs += sorted(d for d in glob.glob(os.path.join(p, '*')) if os.path.isfile(os.path.join(d, 'INPUT')))
    if not runs:
        sys.exit(__doc__)
    print(f'{"run":<52}{"F":>4}{"steps":>7}{"sills":>7}{"expect":>8}{"empty":>6}'
          f'{"km3":>9}{"expect":>9}{"ratio":>7}{"km3/sill":>10}{"expect":>8}')
    for r in runs:
        res, err = check(r)
        name = os.path.join(os.path.basename(os.path.dirname(os.path.abspath(r))), os.path.basename(r))
        if err:
            print(f'{name:<52}  {err}'); continue
        ratio = res['vol'] / res['exp_vol'] if res['exp_vol'] else float('nan')
        done = '' if res['steps'] >= res['steps_total'] else f'  (running: {res["steps"]}/{res["steps_total"]})'
        print(f'{name:<52}{res["F"]:>4.0f}{res["steps"]:>7}{res["n"]:>7}{res["exp_n"]:>8.1f}{res["zero"]:>6}'
              f'{res["vol"]:>9.2f}{res["exp_vol"]:>9.2f}{ratio:>7.2f}{res["mean"]:>10.4f}{res["sill"]:>8.4f}{done}')


if __name__ == '__main__':
    main()
