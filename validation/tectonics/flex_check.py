"""flex_check.py: independent check of the flexural isostasy in tectonics.f90 (flex_examples.sh, 2026-12-20).
From TECTONICS_PROFILE (middle K) at 1-4 Myr: the Airy deflections q (rows) of the columns, the rows each column
moved down (S) and the ground row. The plate equation D w'''' + rho_m g w = rho_m g q is solved by finite
differences on a grid padded 1000 km each side with the edge loads (the far field), and compared with S (the model
moves each column to the nearest whole row of its own deflection, so |S - w| should stay near 0.5 or less).
The ground row should be the starting ground row minus S (rows close from below; only S moves the ground).
Writes FLEX_CHECK.txt."""
import numpy as np
NX, DX, J0 = 150, 1000.0, 235
E, NU, RHO, G = 7.0e10, 0.25, 3229.0, 9.81
out = []
for d, te in (('fx_te10m', 10.0), ('fx_te5', 5000.0), ('fx_te15', 15000.0), ('fx_te30', 30000.0), ('fx_narrow15', 15000.0)):
    p = np.loadtxt(f'{d}/TECTONICS_PROFILE', comments='#', ndmin=2)
    D = E * te ** 3 / (12 * (1 - NU ** 2)); alpha = (4 * D / (RHO * G)) ** 0.25
    for s in (2000, 4000, 6000, 8000):
        q = p[p[:, 0] == s]
        if len(q) == 0: continue
        qa, S, gr = q[:, 9], q[:, 10], q[:, 7]
        pad = 1000; N = NX + 2 * pad
        ql = np.concatenate([np.full(pad, qa[0]), qa, np.full(pad, qa[-1])])
        c = D / DX ** 4; A = np.zeros((N, N)); b = RHO * G * ql
        for i in range(N):
            A[i, i] = 6 * c + RHO * G
            for k, v in ((-2, c), (-1, -4 * c), (1, -4 * c), (2, c)):
                j = i + k
                if 0 <= j < N: A[i, j] += v
                else: b[i] -= v * ql[0 if j < 0 else -1]
        w = np.linalg.solve(A, b)[pad:pad + NX]
        out.append(f'{d:12s} Te {te/1e3:5.2f} km  alpha {alpha/1e3:6.2f} km  t {q[0,1]/1e6:.0f} Myr  '
                   f'max q {qa.max():6.2f}  max w {w.max():6.2f}  max S {S.max():4.0f}  max|S-w| {np.abs(S-w).max():.3f}  '
                   f'ground row = {J0} - S everywhere: {bool(np.all(gr == J0 - S))}')
open('FLEX_CHECK.txt', 'w').write('\n'.join(out) + '\n'); print('\n'.join(out))
