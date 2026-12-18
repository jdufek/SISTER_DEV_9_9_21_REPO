"""compare_air.py -- no-air vs air runs of run_air.sh (same rock rows J=1..245, J=245 the top rock row).
Usage: python3 compare_air.py NOAIR_FLAT AIR_FLAT NOAIR_SPHERE AIR_SPHERE   Writes AIR_COMPARE.txt."""
import sys
import numpy as np
DY = 225.0
nf, af, ns, asp = sys.argv[1:5]
out = []
def prof(d, st, axis=2):
    p = np.loadtxt(f'{d}/SPHERE_PROFILES'); q = p[(p[:, 0] == st) & (p[:, 1] == axis)]
    q = q[np.argsort(q[:, 2])]
    return q[:, 2].astype(int), q[:, 3]
for d in (nf, af):
    j0, t0 = prof(d, 0); j1, t1 = prof(d, 4000)
    r = j0 <= 245
    out.append(f'{d}: largest change over 200 kyr in rock {np.max(abs(t1-t0)[r]):.4f} C; air rows {np.max(abs(t1-t0)[~r]) if (~r).any() else 0:.4f} C')
jn, tn = prof(nf, 0); ja, ta = prof(af, 0)
out.append('starting geotherm, rock row: depth (top face of row J below the surface), no air / air / difference')
for J in (245, 244, 236, 200, 150, 100, 50, 1):
    out.append(f'  J={J:3d} depth {(245-J)*DY/1000:6.2f} km  {tn[jn==J][0]:8.2f} {ta[ja==J][0]:8.2f} {ta[ja==J][0]-tn[jn==J][0]:+7.2f}')
for d in (ns, asp):
    m = np.loadtxt(f'{d}/SPHERE_MELT')
    v0 = m[0, 2]; t = m[:, 1] / 1000
    gone = t[np.argmax(m[:, 2] <= 0)] if (m[:, 2] <= 0).any() else float('nan')
    half = t[np.argmax(m[:, 2] <= 0.5 * v0)]
    out.append(f'{d}: melt half gone {half:.2f} kyr, all gone {gone:.2f} kyr; center T at 10/20/40/80 kyr: ' +
               ' '.join(f'{m[np.argmin(abs(t-x)), 4]:.2f}' for x in (10, 20, 40, 80)))
mn = np.loadtxt(f'{ns}/SPHERE_MELT'); ma = np.loadtxt(f'{asp}/SPHERE_MELT')
out.append(f'largest center-T difference (air - no air) over the run: {np.max(abs(ma[:,4]-mn[:,4])):.3f} C')
for st in (2000, 4000):
    j1, t1 = prof(ns, st); j2, t2 = prof(asp, st)
    out.append(f'step {st}: largest difference along the vertical profile through the center (rock rows): {np.max(abs(t2[j2<=245]-t1)):.3f} C')
open('AIR_COMPARE.txt', 'w').write('\n'.join(out) + '\n'); print('\n'.join(out))
