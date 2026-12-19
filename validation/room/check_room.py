"""check_room.py DIR ... -- checks of the room made for sills (SILL_ROOM, step 5) on a room_run.sh run.
Binary files are big-endian. Reads SURFACE_INFO (starting top rock row of each column), INTRUSION_LOCATION (each
sill: center I, K, rows, lengths), SILL_ROOM_MAP / SILL_ROOM_SUMMARY, COMPOSITION (material at the last write-out)
and TEMP.
Checks:
 1. every column of every placed sill footprint got exactly SILL_WIDTH cells of room (up+down+side map = the
    footprint count rebuilt from INTRUSION_LOCATION);
 2. the ground of every column rose by exactly its up cells;
 3. the number of rock (non-air) cells grew by exactly the up cells (down cells leave at the bottom, side cells
    through the x boundaries, each replaced one for one by sill cells);
 4. the air is contiguous above the ground (no air below rock) and stays at the air temperature (0 C);
 5. the Moho moves with the material (MOHO_MAP, if present): final Moho row = max(0, starting row - down cells)
    in every column without mantle left above a sill (a sill cut into a column's mantle); the mantle cells of a
    column = starting Moho row - down cells (cells leave only at the bottom; side room moves rows sideways, so
    there it need not hold);
 6. with the mantle as its own material (7): sill cells (material 2) at or below their column's Moho row, and
    mantle cells above it, in the final material field (0 expected unless side room pushed rows sideways).
"""
import sys
import numpy as np


def surface(d):
    rows = [l.split() for l in open(f'{d}/SURFACE_INFO') if l[:1] == ' ' and len(l.split()) == 5]
    a = np.array(rows, float)
    nx, nz = int(a[:, 0].max()), int(a[:, 1].max())
    js = np.zeros((nx + 1, nz + 1), int); jm = js.copy()
    for i, k, j, z, m in a:
        js[int(i), int(k)] = int(j); jm[int(i), int(k)] = int(m)
    return nx, nz, js, jm


def last_record(path, n):
    b = open(path, 'rb').read()
    rec = 8 * n + 8
    m = len(b) // rec
    return np.frombuffer(b[(m - 1) * rec + 4:(m - 1) * rec + 4 + 8 * n], '>f8'), m


for d in sys.argv[1:]:
    nx, nz, js0, jm0 = surface(d)
    ny = int(open(f'{d}/INPUT').read().split('\n')[3])
    out = [d + ':  ' + ' | '.join(l.strip() for l in open(f'{d}/SILL_ROOM_SUMMARY'))]
    up = np.zeros((nx + 1, nz + 1), int); dn = up.copy(); sd = up.copy()
    for l in open(f'{d}/SILL_ROOM_MAP'):
        if l.startswith('#'):
            continue
        i, k, a, b, c = map(int, l.split())
        up[i, k], dn[i, k], sd[i, k] = a, b, c
    # 1. footprints
    fp = np.zeros_like(up)
    loc = [l.split() for l in open(f'{d}/INTRUSION_LOCATION') if not l.startswith('#')][1:]
    nsill = 0
    for zz, I, K, jb, jt, NX, NZ in (map(int, r) for r in loc):
        if not (3 < I < nx - 3 and 3 < K < nz - 3):
            continue
        nsill += 1
        i1, i2 = max(2, I - NX // 2), min(nx, I - NX // 2 + NX - 1)
        k1, k2 = max(2, K - NZ // 2), min(nz, K - NZ // 2 + NZ - 1)
        fp[i1:i2 + 1, k1:k2 + 1] += jt - jb + 1
    out.append(f'1. {nsill} sills placed; columns whose room differs from the footprint count: '
               f'{int((fp != up + dn + sd).sum())} (room cells {int((up + dn + sd).sum())}, footprint {int(fp.sum())})')
    # 2-4 from the final material field
    mat, m = last_record(f'{d}/COMPOSITION', nx * ny * nz)
    mat = mat.reshape((nz, ny, nx))   # Fortran order (I fastest)
    air = mat == 20
    rock = ~air
    jj = np.arange(1, ny + 1)[None, :, None]
    top = np.where(rock, jj, 0).max(axis=1)            # (nz, nx) highest rock row
    js1 = np.zeros_like(js0); js1[1:, 1:] = top.T
    rise = js1 - js0
    out.append(f'2. columns where ground rise != up cells: {int((rise[1:, 1:] != up[1:, 1:]).sum())}; '
               f'max rise {rise.max()} rows ({rise.max() * 0.225:.2f} km), min rise {rise[1:, 1:].min()}')
    n0 = int(js0[1:, 1:].sum()); n1 = int(rock.sum())
    out.append(f'3. rock cells {n0} -> {n1}: change {n1 - n0}, up cells {int(up.sum())}')
    below = air & (jj <= top[:, None, :])
    t, mt = last_record(f'{d}/TEMP', nx * ny * nz)
    t = t.reshape((nz, ny, nx))
    out.append(f'4. air cells below rock {int(below.sum())}; air T {t[air].min():.4f} to {t[air].max():.4f} C '
               f'(material record {m}, TEMP record {mt})')
    try:
        mm = np.loadtxt(f'{d}/MOHO_MAP', int)
        jm1 = np.zeros_like(jm0); jm1[mm[:, 0], mm[:, 1]] = mm[:, 3]
        nm = np.zeros_like(jm0); nm[mm[:, 0], mm[:, 1]] = mm[:, 4]
        tm = np.zeros_like(jm0); tm[mm[:, 0], mm[:, 1]] = mm[:, 5]
        c = (slice(1, None), slice(1, None))
        isl = (tm > jm1)[c]
        exp = np.maximum(0, jm0 - dn)
        out.append(f'5. Moho: columns with mantle left above a sill {int(isl.sum())}; columns without it whose Moho row '
                   f'!= max(0, start - down) {int(((jm1 != exp)[c] & ~isl).sum())}; columns whose mantle cell count != '
                   f'start - down {int((nm != jm0 - dn)[c].sum())} (of which with no mantle at the bottom '
                   f'{int(((nm != jm0 - dn) & (jm1 == 0))[c].sum())}); Moho lowered by up to {int((jm0 - jm1).max())} '
                   f'rows; raised in {int((jm1 > jm0)[c].sum())} columns')
        jmc = jm1[1:, 1:].T[:, None, :]           # (nz, 1, nx)
        out.append(f'6. sill cells at or below the Moho {int(((mat == 2) & (jj <= jmc)).sum())}; mantle cells above it '
                   f'{int(((mat == 7) & (jj > jmc)).sum())}; mantle cells {int((mat == 7).sum())}')
    except OSError:
        pass
    print('\n  '.join(out))
