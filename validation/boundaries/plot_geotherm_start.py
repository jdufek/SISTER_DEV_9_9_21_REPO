"""plot_geotherm_start.py -- the original (layer-wise formula) and continuous (GEOTHERM=1) starting geotherms
of the 55 km test domain. Usage: python3 plot_geotherm_start.py ORIGINAL_CASE CONTINUOUS_CASE"""
import sys
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
DY, HEIGHT = 225.0, 55125.0
fig, ax = plt.subplots(figsize=(5.5, 6.5))
for c, lab, col in ((sys.argv[1], 'original formula (GEOTHERM=0)', '#7a7a7a'),
                    (sys.argv[2], 'continuous steady state (GEOTHERM=1)', '#c0392b')):
    p = np.loadtxt(f'{c}/SPHERE_PROFILES'); y = p[(p[:, 1] == 2) & (p[:, 0] == 0)]
    y = y[np.argsort(y[:, 2])]
    ax.plot(y[:, 3], (HEIGHT - (y[:, 2] - 0.5) * DY) / 1000, color=col, lw=2, label=lab)
for d, t in ((30.4, 'k 3.0 above, 3.6 below'), (45, 'Moho; k 3.0 below')):
    ax.axhline(d, color='#aaaaaa', lw=0.8, ls=':')
    ax.text(10, d - 0.5, t, color='#777777', fontsize=8)
ax.set_ylim(HEIGHT / 1000, 0); ax.set_xlim(0, 950)
ax.set_xlabel('starting temperature (°C)'); ax.set_ylabel('depth (km)')
ax.legend(fontsize=8, loc='upper right', frameon=False)
fig.tight_layout(); fig.savefig('fig_geotherm_start.png', dpi=150)
