"""check_run.py RUN TABLE_DIR -- the melt fraction written at the last snapshot of RUN (MELT_FRACTION) against the
melting curve of each cell's material at its temperature (TEMP) and pressure (lithostatic from DENSITY, as
pressure.f90), with the curves built by check_mc.py. Reports, per material, the cells in the melting range and the
largest and mean difference."""
import sys, os
import numpy as np
sys.argv, (RUN, TD) = sys.argv[:2], sys.argv[1:3]
sys.argv = ['x', TD, os.devnull]
exec(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'unit', 'check_mc.py')).read().split('g = np.loadtxt(G)')[0])
nx = int(open(f'{RUN}/BASE_X').read()); ny = int(open(f'{RUN}/BASE_Y').read())
H = float(open(f'{RUN}/HEIGHT').read()); dy = H / ny
n = os.path.getsize(f'{RUN}/MELT_FRACTION') // 8 - 1
nz = n // (nx * ny); rec = 8 * n + 8
last = lambda f, r=-1: np.frombuffer(open(f'{RUN}/{f}', 'rb').read()[(os.path.getsize(f'{RUN}/{f}') // rec + r) * rec + 4:][:8 * n], '>f8').reshape((nz, ny, nx))
F, T, M, R = last('MELT_FRACTION'), last('TEMP'), last('COMPOSITION'), last('DENSITY')
rock = (M != 20)
# lithostatic pressure (Pa) at cell centers, integrated down from the ground of each column
P = np.zeros_like(R)
for k in range(nz):
    for i in range(nx):
        col = rock[k, :, i]; js = np.where(col)[0].max()
        acc = 0.0
        for j in range(js, -1, -1):
            P[k, j, i] = acc + 0.5 * R[k, j, i] * 9.81 * dy; acc += R[k, j, i] * 9.81 * dy
print(f'{RUN}: {nx}x{ny}x{nz}, last snapshot')
for m in (1, 2, 3, 4, 5, 6, 7, 11):
    idx = np.argwhere(M == m)
    if len(idx) == 0:
        continue
    d = []; nm = 0
    for k, j, i in idx:
        fr, _ = f(m, P[k, j, i] / 1e8, T[k, j, i])
        if 0 < fr < 1 or F[k, j, i] > 0:
            nm += 1; d.append(abs(fr - F[k, j, i]))
    d = np.array(d) if d else np.zeros(1)
    print(f'  mat {m:2d}: {len(idx):7d} cells, {nm:6d} with melt or in the melting range; |f out - f(T,P)| max {d.max():.4f}, '
          f'mean {d.mean():.5f}, > 0.01: {(d > 0.01).sum()}')
