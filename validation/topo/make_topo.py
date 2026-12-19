"""make_topo.py KIND NREL [NX NZ] -- write a TOPO file (ground elevation in m, I fastest, list-directed) for an
NX x NZ grid of 225 m cells (default 40 x 40). Relief NREL cells.
  flatc : every column 1234 m (a flat surface given through a TOPO file)
  step  : columns I <= NX/2 at 0 m, I > NX/2 at NREL*225 m (a plateau edge along x)
  cone  : NREL*225*max(0, 1 - r/4000 m) around the center column (a volcano-shaped high)"""
import sys
kind, nrel = sys.argv[1], int(sys.argv[2])
nx = int(sys.argv[3]) if len(sys.argv) > 3 else 40
nz = int(sys.argv[4]) if len(sys.argv) > 4 else 40
dx, h = 225.0, nrel * 225.0
vals = []
for k in range(1, nz + 1):
    for i in range(1, nx + 1):
        if kind == 'flatc':
            v = 1234.0
        elif kind == 'step':
            v = h if i > nx // 2 else 0.0
        elif kind == 'cone':
            r = (((i - nx // 2) * dx) ** 2 + ((k - nz // 2) * dx) ** 2) ** 0.5
            v = h * max(0.0, 1.0 - r / 4000.0)
        else:
            raise SystemExit('unknown kind ' + kind)
        vals.append(v)
with open('TOPO', 'w') as f:
    for j in range(0, len(vals), 8):
        f.write(' '.join(f'{v:.3f}' for v in vals[j:j + 8]) + '\n')
