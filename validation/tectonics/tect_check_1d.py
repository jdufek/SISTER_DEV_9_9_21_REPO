"""tect_check_1d.py RUN: heat advection check of tectonics.f90 (2026-12-19) for uniform pure shear with constant
properties (CONDUCTIVITY 3.0, MELTS_THERMO 0, MELTS_DENSITY 0: k 3, cp 1100, rho 3000 crust / 3100 mantle).
1-D column, independent of the model's whole-cell scheme: continuous vertical velocity w(y) = w_b - eps*y
(eps = v/W, incompressible pure shear), w_b set by the model's mean ground subsidence (the isostatic split);
semi-Lagrangian advection of T, radiogenic heat H and the Moho on a 25 m grid, implicit conduction, ground held at
0 C, base temperature carried up along its gradient (inflow), as the model. Compares the center-column geotherm."""
import sys, numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
d = sys.argv[1]; D = 225.0; W = 40 * D; YR = 365.0 * 86400
t = np.loadtxt(f'{d}/TECTONICS_INFO', comments='#')
v = float(open(f'{d}/TECTONICS_INFO').readline().split(')')[1].split()[0]); eps = v / W / YR      # 1/s
g = np.loadtxt(f'{d}/GEOTHERM_START', skiprows=1)                                                  # J depth T k H
p = np.loadtxt(f'{d}/SPHERE_PROFILES'); y2 = p[p[:, 1] == 2]
steps = np.unique(y2[:, 0]).astype(int); dtm = t[1, 1] / t[1, 0] if t[1, 0] > 0 else 500.0
yg = (t[:, 16] * D)                                     # ground height (top of the top rock row) vs time
ws = np.polyfit(t[:, 1] * YR, yg, 1)[0]                 # m/s (negative: subsidence)
dy = 25.0; ny = int(255 * D / dy); y = (np.arange(ny) + 0.5) * dy
q0 = y2[y2[:, 0] == 0]; Jc = (q0[:, 2] - 0.5) * D
T = np.interp(y, Jc, q0[:, 3]); G0 = max(0.0, (q0[0, 3] - q0[1, 3]) / D); H = np.interp(y, (g[:, 0] - 0.5) * D, g[:, 4]); H[H < 0] = 0
ym0 = float(t[0, 17] * D); mant = (y < ym0).astype(float)
k = 3.0; cp = 1100.0
dt = 50.0 * YR; tend = steps.max() * dtm * YR; nstep = int(round(tend / dt)); out = {}
def thomas(A, r):            # tridiagonal solve: A[0] upper (A[0, i+1] couples i to i+1), A[1] diagonal, A[2] lower
    n = len(r); c = np.zeros(n); d = np.zeros(n); up = A[0, 1:]; lo = A[2, :-1]
    c[0] = up[0] / A[1, 0]; d[0] = r[0] / A[1, 0]
    for i in range(1, n):
        m = A[1, i] - lo[i - 1] * c[i - 1]
        if i < n - 1: c[i] = up[i] / m
        d[i] = (r[i] - lo[i - 1] * d[i - 1]) / m
    x = np.zeros(n); x[-1] = d[-1]
    for i in range(n - 2, -1, -1): x[i] = d[i] - c[i] * x[i + 1]
    return x
def ysurf(tt): return np.interp(tt / YR, t[:, 1], yg)
for n in range(1, nstep + 1):
    tt = n * dt; ys = ysurf(tt); wb = ws + eps * ys
    ydep = (y - wb / eps) * np.exp(eps * dt) + wb / eps        # departure points
    Tb = min(max(T[0], 1330.0), T[0] + G0 * max(0.0, wb) * dt)   # base inflow: starting base gradient, at most 1330 C
    T = np.interp(ydep, y, T, left=np.nan); H = np.interp(ydep, y, H, left=H[0]); mant = np.interp(ydep, y, mant, left=1.0)
    lo = np.isnan(T); T[lo] = Tb
    rho = 3000.0 + 100.0 * (mant > 0.5); air = y > ys
    # implicit conduction (rows above the ground: 0 C; base: Tb)
    a = k * dt / (rho * cp * dy * dy); n_ = ny
    A = np.zeros((3, n_)); rhs = T + H * dt / (rho * cp)
    A[1] = 1 + 2 * a; A[0, 1:] = -a[:-1]; A[2, :-1] = -a[1:]
    A[1, air] = 1; A[0, 1:][air[:-1]] = 0; A[2, :-1][air[1:]] = 0; rhs[air] = 0.0
    A[1, 0] = 1; A[0, 1] = 0; rhs[0] = Tb
    T = thomas(A, rhs)
    s = int(round(tt / YR / dtm))
    if abs(tt / YR - s * dtm) < 25 and s in steps: out[s] = (T.copy(), ys)
fig, ax = plt.subplots(1, 2, figsize=(11, 5.6)); txt = []
jtop0 = t[0, 16]
for s in sorted(set(steps[::max(1, len(steps) // 5)][1:].tolist() + [steps.max()])):
    if s not in out: continue
    q = y2[y2[:, 0] == s]; rock = q[:, 5] != 0
    zm = (jtop0 - q[rock, 2] + 0.5) * D / 1e3
    Tr, ys = out[s]; zr = (jtop0 * D - y) / 1e3; okr = y <= ys
    l, = ax[0].plot(q[rock, 3], zm, 'o', ms=2.5, label=f'{s * dtm / 1e6:.2f} Myr')
    ax[0].plot(Tr[okr], zr[okr], '-', color=l.get_color(), lw=1)
    Ti = np.interp((q[rock, 2] - 0.5) * D, y, Tr)
    ax[1].plot(q[rock, 3] - Ti, zm, color=l.get_color(), lw=1.2)
    txt.append(f'{s * dtm / 1e6:.2f} Myr: model - 1-D max |diff| {np.abs(q[rock, 3] - Ti).max():.1f} C, mean {np.mean(q[rock, 3] - Ti):+.1f} C')
q = y2[y2[:, 0] == 0]; rock = q[:, 5] != 0
ax[0].plot(q[rock, 3], (jtop0 - q[rock, 2] + 0.5) * D / 1e3, 'k:', lw=1, label='start')
for a in ax:
    a.invert_yaxis(); a.grid(color='#eeeeee', lw=0.6)
    for sp in ('top', 'right'): a.spines[sp].set_visible(False)
ax[0].set_xlabel('temperature (C)'); ax[0].set_ylabel('depth below the starting ground (km)'); ax[0].legend(fontsize=8, frameon=False)
ax[0].set_title(f'Center geotherm, uniform extension {v * 1000:.1f} mm/yr: dots model, lines 1-D', loc='left', fontsize=9)
ax[1].set_xlabel('model - 1-D (C)'); ax[1].set_title('Difference', loc='left', fontsize=9)
fig.tight_layout(); fig.savefig(f'fig_tect_check_1d.png', dpi=130)
txt.insert(0, f'{d}: eps {eps:.3e} 1/s, mean ground motion {ws * YR * 1000:+.3f} mm/yr')
open('TECT_CHECK_1D.txt', 'w').write('\n'.join(txt) + '\n'); print('\n'.join(txt))
