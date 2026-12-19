"""cool_topo.py FLAT STEP CONE -- no-intrusion runs (run_topo.sh cool), 200 kyr, GEOTHERM=1 RADIOGENIC=1.
For each case two runs: s_CASE (1 step) and c_CASE (4000 steps). The last record of TEMP (3-D, big-endian) is the
field after the run; record 1 is written before init_geotherm and is not the starting field, so the start is
taken from the 1-step run (50 yr).
1) The starting geotherm against depth below the local ground is the same in every column (each column is its
   own 1-D steady state): compare a low and a high column of the step case with the flat run.
2) Change over 200 kyr against distance from the step (x), at the mid-z plane, and for the cone.
Writes TOPO_COOL.txt and fig_topo_step.png."""
import sys
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

dy = 0.225


def load(d):
    ny = int(open(f'{d}/INPUT').read().split('\n')[3])
    nx = nz = 40
    n = nx * ny * nz
    b = open(f'{d}/TEMP', 'rb').read()
    rec = 8 * n + 8
    t = [np.frombuffer(b[r * rec + 4:r * rec + 4 + 8 * n], '>f8').reshape((nz, ny, nx)) for r in range(len(b) // rec)]
    js = np.full((nx, nz), ny)
    for l in open(f'{d}/SURFACE_INFO'):
        p = l.split()
        if l[:1] == ' ' and len(p) == 5:
            js[int(p[0]) - 1, int(p[1]) - 1] = int(p[2])
    return t, js, ny


flat, step, cone = sys.argv[1:4]
def pair(c):
    a, js, ny = load('s_' + c)
    b, _, _ = load('c_' + c)
    return [a[-1], b[-1]], js, ny
tf, jf, nyf = pair(flat)
ts, jst, nys = pair(step)
tc, jc, nyc = pair(cone)
out = []
k = 19
# 1) starting profiles against depth below the local ground (top rock row = depth 0)
def prof(t, js, i, k, nrow):
    j0 = js[i, k] - 1
    return t[k, j0 - np.arange(nrow), i]
nrow = jf[19, 19]   # all rock rows of the flat (= low) column
pf = prof(tf[0], jf, 19, k, nrow)
plo = prof(ts[0], jst, 4, k, nrow)
phi = prof(ts[0], jst, 35, k, nrow)
out.append(f'start (after 1 step), T against depth below the local ground over {nrow} rows (0-{(nrow - 1) * dy:.1f} km):')
out.append(f'  step low column I=5 vs flat: max |dT| {np.abs(plo - pf).max():.2e} C')
out.append(f'  step high column I=36 vs flat: max |dT| {np.abs(phi - pf).max():.2e} C')
pc = prof(tc[0], jc, 19, 19, nrow)
out.append(f'  cone summit column vs flat: max |dT| {np.abs(pc - pf).max():.2e} C')
# 2) change over 200 kyr
dfl = np.abs(tf[-1] - tf[0]).max()
out.append(f'flat run (air, TOPO none): max |T(200 kyr) - T(0)| {dfl:.4f} C')
ch = np.abs(ts[-1] - ts[0])[k]          # (ny, nx) at mid z
colmax = ch.max(axis=0)
out.append('step run, max |T(200 kyr) - T(0)| in each column at mid z, by distance from the step (I=20|21):')
for i in (1, 4, 9, 14, 17, 19, 20, 22, 25, 30, 35, 38):
    out.append(f'  I={i + 1:2d} ({"low " if i < 20 else "high"}, {abs(i + 1 - 20.5) * dy:5.2f} km from the step): {colmax[i]:8.3f} C')
cc = np.abs(tc[-1] - tc[0])
out.append(f'cone run: max |dT| anywhere {cc.max():.3f} C; in the summit column {cc[19, :, 19].max():.3f} C; '
           f'in the corner column {cc[1, :, 1].max():.3f} C')
open('TOPO_COOL.txt', 'w').write('\n'.join(out) + '\n')
print('\n'.join(out))

fig, ax = plt.subplots(1, 2, figsize=(10, 5), constrained_layout=True)
z = (np.arange(nys) + 0.5) * dy
X = (np.arange(40) + 0.5) * dy
d = ts[-1][k] - ts[0][k]
d = np.where(np.arange(1, nys + 1)[:, None] > jst[:, k][None, :], np.nan, d)
im = ax[0].pcolormesh(X, z, d, cmap='RdBu_r', vmin=-np.nanmax(np.abs(d)), vmax=np.nanmax(np.abs(d)), shading='auto')
ax[0].plot(X, jst[:, k] * dy, color='k', lw=1)
ax[0].set_xlabel('x (km)'); ax[0].set_ylabel('height above the bottom (km)')
ax[0].set_title('T(200 kyr) - T(0), mid-z section (C)')
fig.colorbar(im, ax=ax[0])
for i, lab in ((4, 'low column I=5'), (35, 'high column I=36')):
    j = jst[i, k]
    ax[1].plot(ts[0][k, :j, i][::-1], np.arange(j) * dy, lw=2, label=f'{lab}, start')
ax[1].plot(pf, np.arange(nrow) * dy, 'k--', lw=1, label='flat run, start')
ax[1].invert_yaxis(); ax[1].set_xlabel('T (C)'); ax[1].set_ylabel('depth below the local ground (km)')
ax[1].legend(frameon=False); ax[1].set_title('starting geotherm against local depth')
fig.savefig('fig_topo_step.png', dpi=130)
