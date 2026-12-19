"""check_erupt.py DIR ... -- eruption room (step 6) checks on the final state.
 1. cells removed (ERUPTION_REMOVED col 8) = floor + roof + side cells of ERUPT_ROOM_MAP; shares vs weights
 2. ground change of every column = sill up cells + deposit - roof cells (MOHO_MAP JSRF vs the starting ground)
 3. rock cells (COMPOSITION, last record, vs the flat start) change = sill up + deposit - roof cells in total
 4. deposit cells (material 11 above the starting ground) = deposit total; deposit volume vs melt removed
 5. air: only above the ground of each column"""
import sys
import numpy as np
for d in sys.argv[1:]:
    L = open(f'{d}/INPUT').read().split('\n')
    nx, ny, nz = int(L[1]), int(L[3]), int(L[5]); h = float(L[9]); dy = h / ny
    air = float(L[[i for i, l in enumerate(L) if l.startswith('AIR_THICKNESS')][0] + 1]); nair = round(air / dy)
    j0 = ny - nair
    w = [l for l in open(f'{d}/SILL_ROOM_SUMMARY') if l.startswith('eruption weights')][0].split()[-3:]
    rem = np.loadtxt(f'{d}/ERUPTION_REMOVED', ndmin=2); nrem = rem[:, 7].sum() if rem.size else 0
    m = np.zeros((nx + 1, nz + 1, 4), int)
    for l in open(f'{d}/ERUPT_ROOM_MAP'):
        if l.startswith('#'):
            continue
        i, k, *v = map(int, l.split()); m[i, k] = v
    F, R, S, D = (m[..., c].sum() for c in range(4))
    print(f'{d}: weights {w}; removed {nrem:.0f} = floor {F} + roof {R} + side {S} ({F + R + S}); deposit {D}')
    js = np.zeros((nx + 1, nz + 1), int)
    for l in open(f'{d}/MOHO_MAP'):
        if l.startswith('#'):
            continue
        v = list(map(int, l.split())); js[v[0], v[1]] = v[2]
    up = np.zeros((nx + 1, nz + 1), int)
    for l in open(f'{d}/SILL_ROOM_MAP'):
        if not l.startswith('#'):
            v = list(map(int, l.split())); up[v[0], v[1]] = v[2]
    U = up.sum()
    dg = js[1:, 1:] - j0; exp = up[1:, 1:] + m[1:, 1:, 3] - m[1:, 1:, 1]
    print(f'  2. columns where ground change != sill up + deposit - roof: {(dg != exp).sum()}; ground change {dg.min()}..{dg.max()} rows')
    b = open(f'{d}/COMPOSITION', 'rb').read(); n = nx * ny * nz; rec = 8 * n + 8; nr = len(b) // rec
    mat = [np.frombuffer(b[r * rec + 4:r * rec + 4 + 8 * n], '>f8').reshape((nz, ny, nx)) for r in (0, nr - 1)]
    rock0 = nx * nz * j0; rock1 = (mat[1] != 20).sum()
    print(f'  3. rock cells (start, flat) {rock0} -> {rock1}: change {rock1 - rock0}, sill up + deposit - roof {U + D - R}')
    dep = (mat[1][:, j0:, :] == 11).sum()
    ev = np.loadtxt(f'{d}/ERUPTION_VOLUME', ndmin=1).sum() if open(f'{d}/ERUPTION_VOLUME').read().strip() else 0
    cv = (h / ny) * float(L[7]) / nx * float(L[11]) / nz
    car = float([l for l in open(f'{d}/SILL_ROOM_SUMMARY') if l.startswith('deposit cells carried')][0].split()[-1])
    lost = int([l for l in open(f'{d}/SILL_ROOM_SUMMARY') if l.startswith('deposit cells lost')][0].split()[-1])
    eff = int(L[87]) == 1
    print(f'  4. effusive {eff}: deposit + carried + lost {(D + car + lost) * cv / 1e6:.1f} (1e6 m3)')
    print(f'  4. material 11 above the starting ground {dep} (deposit {D}); deposit volume {D * cv / 1e6:.1f} vs '
          f'erupted melt {ev / 1e6:.1f} (1e6 m3)')
    a = mat[1] == 20; bad = 0
    for k in range(nz):
        for i in range(nx):
            col = a[k, :, i]; top = js[i + 1, k + 1]
            bad += col[:top].sum() + (~col[top:]).sum()
    print(f'  5. cells breaking "air exactly above the ground": {bad}; {nr} COMPOSITION records')
