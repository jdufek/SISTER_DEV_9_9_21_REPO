"""check_topo.py DIR ... -- topography checks on a run of run_topo.sh (binary files are big-endian).
Reads SURFACE_INFO (top rock row JSRF and Moho row of each column), INTRUSION_LOCATION (sill center I,K and
top row), COMPOSITION (material of every cell at the last write-out) and TEMP (temperature of every cell).
Checks that every sill top is at or below the ground of its center column, that the cells above the ground of
every column are air (material 20) and none below, and that air is at 0 C."""
import sys
import numpy as np


def surface(d):
    rows = [l.split() for l in open(f'{d}/SURFACE_INFO') if l[:1] == ' ' and len(l.split()) == 5]
    a = np.array(rows, float)
    nx, nz = int(a[:, 0].max()), int(a[:, 1].max())
    js = np.zeros((nx + 1, nz + 1), int); jm = np.zeros_like(js)
    for i, k, j, z, m in a:
        js[int(i), int(k)] = int(j); jm[int(i), int(k)] = int(m)
    return nx, nz, js, jm


def last_record(path, n):
    b = open(path, 'rb').read()
    rec = 8 * n + 8
    m = len(b) // rec
    return np.frombuffer(b[(m - 1) * rec + 4:(m - 1) * rec + 4 + 8 * n], '>f8'), m


for d in sys.argv[1:]:
    nx, nz, js, jm = surface(d)
    ny = int(open(f'{d}/INPUT').read().split('\n')[3])
    out = [d]
    try:
        loc = np.array([l.split() for l in open(f'{d}/INTRUSION_LOCATION') if not l.startswith('#')][1:], float)
    except Exception:
        loc = np.zeros((0, 7))
    if len(loc):
        I, K, jt = loc[:, 1].astype(int), loc[:, 2].astype(int), loc[:, 4].astype(int)
        Ic, Kc = np.clip(I, 1, nx), np.clip(K, 1, nz)
        dep = (js[Ic, Kc] - jt) * 0.225
        high = js[Ic, Kc] > js[1:, 1:].min()
        out.append(f'{len(loc)} sills; tops above the ground of their column: {(dep < 0).sum()}; '
                   f'depth below local ground {dep.min():.2f}-{dep.max():.2f} km; '
                   f'on low ground {(~high).sum()} (min depth {dep[~high].min() if (~high).any() else float("nan"):.2f} km), '
                   f'on high ground {high.sum()} (min depth {dep[high].min() if high.any() else float("nan"):.2f} km); '
                   f'count per 5 km: {list(np.histogram(dep, np.arange(0, 50, 5))[0])}')
    mat, m = last_record(f'{d}/COMPOSITION', nx * ny * nz)
    mat = mat.reshape((nz, ny, nx))   # Fortran order (I fastest)
    jj = np.arange(1, ny + 1)[None, :, None]
    jsc = js[1:, 1:].T[:, None, :]
    air = mat == 20
    out.append(f'material record {m}: air cells {air.sum()} (expected {int((ny - js[1:, 1:]).sum())}); '
               f'air below ground {(air & (jj <= jsc)).sum()}; non-air above ground {(~air & (jj > jsc)).sum()}; '
               f'sill cells (material 2 above the Moho) {int(((mat == 2) & (jj > jm[1:, 1:].T[:, None, :])).sum())}')
    t, mt = last_record(f'{d}/TEMP', nx * ny * nz)
    t = t.reshape((nz, ny, nx))
    out.append(f'TEMP record {mt}: air T {t[air].min():.4f} to {t[air].max():.4f} C; '
               f'max T in the top rock cell of any column {max(t[kk, js[ii + 1, kk + 1] - 1, ii] for kk in range(nz) for ii in range(nx)):.2f} C')
    print('\n  '.join(out))
