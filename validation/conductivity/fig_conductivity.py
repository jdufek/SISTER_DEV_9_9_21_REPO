"""fig_conductivity.py -- solid conductivity by composition and temperature (CONDUCTIVITY_INFO of u_flat0: k0 from the
MELTS mineral modes, k(T)=k0/(1.007+T(0.0036-0.0072/k0)) capped at 600 C, melt 1.5) and the flat starting geotherm
(d_flat column, no air): new (k(T), mantle heat flow 30 mW/m2) against the previous (3.0 W/m/K, 65 mW/m2 at the surface)."""
import re, numpy as np, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
k0 = {int(m): float(v) for m, v in re.findall(r'material\s+(\d+)\s+k0\s+([\d.]+)', open('u_flat0/CONDUCTIVITY_INFO').read())}
lab = {1: '1 (SiO2 53)', 2: '2 sill basalt', 3: '3 plutons (SiO2 71)', 4: '4 (56)', 5: '5 (72)', 6: '6 (61)', 11: '11 mush', 7: '7 mantle'}
col = {1: '#1f77b4', 2: '#d62728', 3: '#ff7f0e', 4: '#2ca02c', 5: '#9467bd', 6: '#8c564b', 11: '#e377c2', 7: '#7f7f7f'}
T = np.linspace(0, 1000, 201)
def kT(k, t):
    t = np.clip(t, 0, 600); return k / (1.007 + t * (0.0036 - 0.0072 / k))
fig, ax = plt.subplots(1, 3, figsize=(15, 5.6))
a = ax[0]
for m in (3, 5, 11, 1, 2, 4, 6, 7):
    a.plot(T, kT(k0[m], T), color=col[m], lw=1.8, label=f'{lab[m]}  k0 {k0[m]:.2f}')
a.axhline(1.5, color='#333333', lw=1.2, ls='--'); a.text(990, 1.53, 'melt 1.5', ha='right', fontsize=8)
a.axhline(3.0, color='#bbbbbb', lw=1.0, ls=':'); a.text(990, 3.03, 'previous: 3.0 for all', ha='right', fontsize=8, color='#888888')
a.axvline(600, color='#cccccc', lw=0.8); a.text(615, 2.25, 'held constant\nabove 600 °C', fontsize=8, color='#777777')
a.set_xlabel('temperature (°C)'); a.set_ylabel('solid conductivity (W/m/K)'); a.set_ylim(1.2, 4.9)
a.set_title('Solid conductivity: MELTS mineral mode + temperature', fontsize=10, loc='left'); a.legend(fontsize=7.5, frameon=False, loc='upper right')
g = np.loadtxt('u_flat0/GEOTHERM_START', skiprows=1)    # J depth T k H
old = np.loadtxt('k2/d_flat0.prof'); old = old[(old[:, 0] == 0) & (old[:, 1] == 2)]
zold = (old[:, 2].max() - old[:, 2] + 0.5) * 0.225
a = ax[1]
a.plot(old[:, 3], zold, color='#bbbbbb', lw=2, label='previous: 3.0 W/m/K, 65 mW/m2 at the surface')
a.plot(g[:, 2], g[:, 1] / 1e3, color='#08306b', lw=2, label='new: k(T, composition), mantle 30 mW/m2')
for d, n in ((4, '6'), (12, '5'), (30, '4'), (45, '3 | 7')):
    a.axhline(d, color='#eeeeee', lw=0.8)
a.text(30, 44.3, 'Moho', fontsize=8, color='#777777')
a.invert_yaxis(); a.set_xlabel('starting temperature (°C)'); a.set_ylabel('depth (km)')
a.set_title('Flat starting geotherm (d_flat column)', fontsize=10, loc='left'); a.legend(fontsize=8, frameon=False, loc='lower left')
a = ax[2]
a.plot(np.full_like(zold, 3.0), zold, color='#bbbbbb', lw=2, label='previous')
a.plot(g[:, 3], g[:, 1] / 1e3, color='#08306b', lw=2, label='new')
a.invert_yaxis(); a.set_xlabel('conductivity along the geotherm (W/m/K)'); a.set_xlim(1.4, 3.4)
a.set_title('Conductivity with depth', fontsize=10, loc='left'); a.legend(fontsize=8, frameon=False)
for a in ax:
    a.grid(color='#f0f0f0', lw=0.6)
    for s in ('top', 'right'): a.spines[s].set_visible(False)
fig.tight_layout(); fig.savefig('fig_conductivity.png', dpi=130)
