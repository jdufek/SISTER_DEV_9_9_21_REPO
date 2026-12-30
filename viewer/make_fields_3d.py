#!/usr/bin/env python3
"""make_fields_3d.py RUN_DIR [-o OUT.html] [--times last|all|N|r1,r2,...] [--depth KM] [--stride S] [--label TEXT]
(2026-12-29) A self-contained 3-D viewer (WebGL2, no libraries) of one run, built on the sill-placement viewer
(validation/feeder/make_intrusions_3d.py, which stays as it was). For each write-out time chosen it shows:
  - intrusions (material 2) at full resolution: their exposed cell faces, colored by depth, melt fraction or temperature;
  - melt fraction and temperature: the cells at or above a threshold the viewer sets (sliders), colored by the value;
  - the ground and the tops of the crustal layers (materials 6, 5, 4, 1, ...), as block surfaces; the ground is
    colored by its change since the start (subsidence and caldera collapse, eruptive deposits);
  - a cross-section through the volume (x or z, any position), colored by temperature, melt fraction or material,
    with everything in front of it cut away.
Reads INPUT, AIR_INFO and the lean write-out fields COMPOSITION, TEMP, MELT_FRACTION (WRITEOUT_SET 0 or 1; Fortran
unformatted, big-endian, one record per write-out; TEMP has one more record, the start). Only the records chosen are
read, so a 100 kyr run on the 300 x 421 x 300 grid can be read in place (on Talapas or after copying the three files).
--times: last (default), all, N (N evenly spaced, the last included), or record numbers r1,r2 (1 = first write-out).
--depth: depth below the highest ground kept for the melt, temperature and section volume (km; default 25; intrusions
and layer surfaces are always whole). --stride: horizontal step for that volume (default: the smallest step that keeps
it under 6 M cells). Needs numpy only."""
import sys, os, argparse, gzip, base64, json, re
import numpy as np

ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
ap.add_argument('run'); ap.add_argument('-o', '--out'); ap.add_argument('--times', default='last')
ap.add_argument('--depth', type=float, default=25.0); ap.add_argument('--stride', type=int, default=0)
ap.add_argument('--label', default='')
A = ap.parse_args()
R = A.run.rstrip('/')
HERE = os.path.dirname(os.path.abspath(__file__))
AIR, INTR = 20, 2                                   # air material; intrusion (sill) material
NAMES = {1: 'Lower crust, amphibolite (mat 1)', 3: 'Material 3', 4: 'Subvolcanic plutons (mat 4)',
         5: 'Metavolcanics and plutons (mat 5)', 6: 'Neo-volcanics, upper crust (mat 6)', 7: 'Mantle (mat 7)'}

def inp(key, cast=float):
    L = open(os.path.join(R, 'INPUT')).read().split('\n')
    for n, l in enumerate(L):
        if l.strip().upper().startswith(key.upper()): return cast(L[n + 1].split()[0])
    raise SystemExit('INPUT: no ' + key)
NX, NY, NZ = inp('BASE_X', int), inp('BASE_Y', int), inp('BASE_Z', int)
W, H, ZW = inp('WIDTH (REAL'), inp('HEIGHT'), inp('ZWIDTH')
DX, DY, DZ = W / NX, H / NY, ZW / NZ
DT, WO = inp('DELTATIME'), inp('FREQUENCY OF WRITEOUT', int)
JS = None                                            # starting top rock row (1-based)
for l in open(os.path.join(R, 'AIR_INFO')):
    m = re.search(r'top rock row JSURF\s+(\d+)', l)
    if m: JS = int(m.group(1))
if JS is None: raise SystemExit('AIR_INFO: no JSURF')

def index(f):                                        # (offset, length) of each record, reading only the markers
    out, n = [], os.path.getsize(f)
    with open(f, 'rb') as h:
        p = 0
        while p < n:
            h.seek(p); L = int.from_bytes(h.read(4), 'big'); out.append((p + 4, L)); p += L + 8
    return out
def read(f, rec):
    with open(f, 'rb') as h:
        h.seek(rec[0]); a = np.frombuffer(h.read(rec[1]), '>f8')
    return a.reshape(NZ, NY, NX)                     # (k, j, i)

IC, IT, IM = (index(os.path.join(R, f)) for f in ('COMPOSITION', 'TEMP', 'MELT_FRACTION'))
nr = len(IC); oT, oM = len(IT) - nr, len(IM) - nr
if nr == 0 or oT < 0 or oM < 0: raise SystemExit('records: COMPOSITION %d TEMP %d MELT_FRACTION %d' % (nr, len(IT), len(IM)))
if A.times == 'last': recs = [nr - 1]
elif A.times == 'all': recs = list(range(nr))
elif ',' in A.times or A.times.startswith('r'): recs = [int(x) - 1 for x in A.times.lstrip('r').split(',')]
else: recs = sorted(set(int(round(x)) for x in np.linspace(nr - 1, 0, int(A.times))[::-1]))
for r in recs:
    if not 0 <= r < nr: raise SystemExit('record %d not in 1..%d' % (r + 1, nr))

def b64z(a): return base64.b64encode(gzip.compress(np.ascontiguousarray(a).tobytes(), 6)).decode()
def b64(a): return base64.b64encode(np.ascontiguousarray(a).tobytes()).decode()

snaps, ground0 = [], None
for r in recs:
    C = np.rint(read(os.path.join(R, 'COMPOSITION'), IC[r])).astype(np.int16)
    T = read(os.path.join(R, 'TEMP'), IT[r + oT]); F = read(os.path.join(R, 'MELT_FRACTION'), IM[r + oM])
    rock = C != AIR
    top = np.where(rock.any(1), NY - 1 - np.argmax(rock[:, ::-1, :], 1), -1)       # (k, i) top rock row, 0-based
    # intrusions: exposed faces at full resolution (i, j, k, dir; dir 0..5 = -x +x -y +y -z +z) with the cell's f and T
    m = C == INTR; faces = []
    for ax, (lo, hi) in ((2, (0, 1)), (1, (2, 3)), (0, (4, 5))):
        p = np.pad(m, [(1, 1) if a == ax else (0, 0) for a in range(3)])
        sl = lambda a, b: tuple(slice(a, b) if q == ax else slice(None) for q in range(3))
        cur, prv, nxt = p[sl(1, -1)], p[sl(0, -2)], p[sl(2, None)]
        for dirn, nb in ((lo, prv), (hi, nxt)):
            k, j, i = np.nonzero(cur & ~nb); faces.append(np.stack([i, j, k, np.full_like(i, dirn)], 1))
    fc = np.concatenate(faces).astype(np.uint16)
    ff = np.clip(np.rint(F[fc[:, 2], fc[:, 1], fc[:, 0]] * 250), 0, 250).astype(np.uint8)
    ft = np.clip(np.rint(T[fc[:, 2], fc[:, 1], fc[:, 0]] / 5), 0, 255).astype(np.uint8)
    # layer tops: highest row of each material in each column (-1: none in that column)
    layers = {}
    for mat in sorted(set(np.unique(C).tolist()) - {AIR, INTR}):
        mm = C == mat
        t = np.where(mm.any(1), NY - 1 - np.argmax(mm[:, ::-1, :], 1), -1)
        layers[str(mat)] = {'name': NAMES.get(mat, 'Material %d' % mat), 'b64': b64(t.astype(np.int16))}
    snaps.append(dict(rec=r + 1, step=(r + 1) * WO, t_kyr=(r + 1) * WO * DT / 1000.0, C=C, T=T, F=F, top=top,
                      fc=fc, ff=ff, ft=ft, layers=layers, cells=int(m.sum())))
    print('record %d (%.2f kyr): intrusion cells %d, faces %d, layers %s' % (r + 1, snaps[-1]['t_kyr'], m.sum(), len(fc),
          ','.join(layers)))

# the volume for the melt and temperature shells and the section: rows from the highest ground down --depth km
jt = max(int(s['top'].max()) for s in snaps); nyv = min(jt + 1, int(round(A.depth * 1000 / DY)))
jb = jt + 1 - nyv
st = A.stride or max(1, int(np.ceil(np.sqrt(NX * NZ * nyv / 6e6))))
nxv, nzv = len(range(0, NX, st)), len(range(0, NZ, st))
data = []
for s in snaps:
    sub = lambda a: a[::st, jb:jt + 1, ::st]
    Cv = sub(s['C']); air = Cv == AIR
    Tv = np.clip(np.rint(sub(s['T']) / 5), 0, 254).astype(np.uint8); Tv[air] = 255           # 255: air
    Fv = np.clip(np.rint(sub(s['F']) * 250), 0, 250).astype(np.uint8); Fv[air] = 255
    Mv = np.clip(Cv, 0, 255).astype(np.uint8)
    data.append({'rec': s['rec'], 'step': s['step'], 't_kyr': s['t_kyr'], 'cells': s['cells'], 'nfaces': len(s['fc']),
                 # (2026-12-30) faces, ff, ft gzip-compressed like the volume (pages from the 300 x 421 x 300 grid
                 # were too large); j0, j1: the faces' row range, so the page need not unpack them to set the depth ramp
                 # 'faces': b64(s['fc']), 'ff': b64(s['ff']), 'ft': b64(s['ft']), 'top': b64(s['top'].astype(np.int16)),
                 'faces': b64z(s['fc']), 'ff': b64z(s['ff']), 'ft': b64z(s['ft']), 'top': b64(s['top'].astype(np.int16)),
                 'j0': int(s['fc'][:, 1].min()) if len(s['fc']) else -1, 'j1': int(s['fc'][:, 1].max()) if len(s['fc']) else -1,
                 'layers': s['layers'], 'T': b64z(Tv), 'F': b64z(Fv), 'M': b64z(Mv),
                 'Tmax': float(s['T'].max()), 'Fcells': int((s['F'][s['C'] != AIR] >= 0.4).sum())})
grid = {'NX': NX, 'NY': NY, 'NZ': NZ, 'DX': DX, 'DY': DY, 'DZ': DZ, 'JS': JS, 'ST': st, 'NXV': nxv, 'NYV': nyv, 'NZV': nzv,
        'JB': jb, 'JT': jt, 'label': A.label or os.path.basename(os.path.abspath(R)), 'names': {str(k): v for k, v in NAMES.items()}}
html = open(os.path.join(HERE, 'fields_3d_template.html')).read()
html = html.replace('__DATA__', json.dumps(data)).replace('__GRID__', json.dumps(grid))
out = A.out or os.path.join(R, 'fields_3d.html')
open(out, 'w').write(html)
print('volume %d x %d x %d (stride %d, rows %d-%d, %.1f km), %s %.1f MB' % (nxv, nyv, nzv, st, jb + 1, jt + 1,
      nyv * DY / 1000, out, len(html) / 1e6))
