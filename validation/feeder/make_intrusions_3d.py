"""make_intrusions_3d.py: a self-contained 3-D viewer (WebGL, no libraries) of the intrusions (material 2: sills and
feeder dikes) after 20 kyr in the fine_examples.sh runs (d_flat on 3 km x 3 km, 30 m x/z cells, 225 m rows).
Writes intrusions_3d.html: only the exposed faces of the intrusion cells, colored by depth below the ground.
Drag to spin, wheel to zoom; buttons for preset views, four views at once, depth compression, the run, PNG."""
import numpy as np, base64, json
NX, NY, NZ, DX, DY, DZ = 100, 255, 100, 30.0, 225.0, 30.0
JG = 245                       # top rock row (1-based): the ground is the top of row 245, 55.125 km above the base
RUNS = [('q_on', 'feeder dikes on (90 m, 0.25 of the sill z length)'), ('q_off', 'no feeder dikes')]

def last_record(f):
    b = open(f, 'rb').read(); i = 0; out = None
    while i < len(b):
        L = int.from_bytes(b[i:i + 4], 'big'); out = np.frombuffer(b[i + 4:i + 4 + L], '>f8'); i += L + 8
    return out.reshape(NZ, NY, NX)

data = {}
for d, lab in RUNS:
    m = np.rint(last_record(f'{d}/COMPOSITION')) == 2          # (k, j, i)
    faces = []
    for ax, (lo, hi) in ((2, (0, 1)), (1, (2, 3)), (0, (4, 5))):  # axis i -> dir 0 (-x) 1 (+x); j -> 2,3; k -> 4,5
        pad = [(1, 1) if a == ax else (0, 0) for a in range(3)]
        p = np.pad(m, pad)
        sl = lambda a, b: tuple(slice(a, b) if q == ax else slice(None) for q in range(3))
        cur, prev, nxt = p[sl(1, -1)], p[sl(0, -2)], p[sl(2, None)]
        for dirn, nb in ((lo, prev), (hi, nxt)):
            k, j, i = np.nonzero(cur & ~nb)
            faces.append(np.stack([i, j, k, np.full_like(i, dirn)], 1))
    f = np.concatenate(faces).astype(np.uint8)
    data[d] = {'label': lab, 'cells': int(m.sum()), 'nfaces': len(f), 'b64': base64.b64encode(f.tobytes()).decode()}
    print(d, 'cells', m.sum(), 'faces', len(f))

html = open('intrusions_3d_template.html').read()
html = html.replace('__DATA__', json.dumps(data)).replace('__GRID__', json.dumps(
    {'NX': NX, 'NY': NY, 'NZ': NZ, 'DX': DX, 'DY': DY, 'DZ': DZ, 'JG': JG}))
open('intrusions_3d.html', 'w').write(html)
print('intrusions_3d.html', round(len(html) / 1e6, 1), 'MB')
