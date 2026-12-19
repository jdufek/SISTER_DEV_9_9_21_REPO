"""check_layers.py DIR ... -- material of every row of the corner column (I=2, K=2) of the final material field
(COMPOSITION, big-endian) against the layer rows the INPUT depths give: a boundary at depth D below the ground is
at row int((ZSURF-D)/dy); that row and the rows below belong to the lower layer."""
import sys
import numpy as np
for d in sys.argv[1:]:
    L = open(f'{d}/INPUT').read().split('\n')
    nx, ny, nz = int(L[1]), int(L[3]), int(L[5]); h = float(L[9])
    dep = {k: float(L[n - 1]) for k, n in [('moho', 24), ('bp', 32), ('svp', 34), ('mv', 36), ('neo', 38)]}
    air = 0.0
    for i, l in enumerate(L):
        if l.startswith('AIR_THICKNESS'):
            air = float(L[i + 1])
    dy = h / ny; nair = round(air / dy); zs = h - nair * dy; js = ny - nair
    b = open(f'{d}/COMPOSITION', 'rb').read(); n = nx * ny * nz; rec = 8 * n + 8; m = len(b) // rec
    mat = np.frombuffer(b[(m - 1) * rec + 4:(m - 1) * rec + 4 + 8 * n], '>f8').reshape((nz, ny, nx))[1, :, 1]
    row = {k: int((zs - v) / dy) for k, v in dep.items()}
    exp = np.empty(ny)
    for j in range(1, ny + 1):
        exp[j - 1] = (7 if j <= row['moho'] else 1 if j <= row['bp'] else 3 if j <= row['svp'] else
                      4 if j <= row['mv'] else 5 if j <= row['neo'] else 6 if j <= js else 20)
    bad = np.nonzero(mat != exp)[0] + 1
    tops = {k: f'{(zs - row[k] * dy) / 1000:.3f}' for k in row}
    print(f'{d}: rows differing from the INPUT layering: {len(bad)} {list(bad)[:12]}; boundary depths (km) '
          f'{tops} vs INPUT {[v / 1000 for v in dep.values()]}')
