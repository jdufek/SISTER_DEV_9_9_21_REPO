"""fig_geotherm.py -- starting geotherm of the d_flat test (no air, 45 km crust, 12 km mantle, 225 m rows), center
column. g0: GEOTHERM=0 (init_properties formula; TEMP record 0); g1: GEOTHERM=1 (init_geotherm steady state,
GEOTHERM_START). Panels: temperature; heat flux between rows, q = k dT/dz, with the conductivity init_geotherm
assumes for each material (k_init) and the one the solver uses from the first step on (update_properties,
k_step); material and conductivity of each row."""
import numpy as np, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
nx, ny, nz = 40, 255, 40; n = nx * ny * nz; rec = 8 * n + 8; dy = 57375.0 / ny
rd = lambda d, f, r: np.frombuffer(open(f'{d}/{f}', 'rb').read()[r * rec + 4:r * rec + 4 + 8 * n], '>f8').reshape((nz, ny, nx))
z = 57375.0 - (np.arange(1, ny + 1) - 0.5) * dy          # depth of cell centers (m), J = 1..ny
T0 = rd('g0', 'TEMP', 0)[nz // 2 - 1, :, nx // 2 - 1]
g = np.loadtxt('g1/GEOTHERM_START', skiprows=1); T1 = g[::-1, 2]
M = rd('g0', 'COMPOSITION', 0)[nz // 2 - 1, :, nx // 2 - 1].astype(int)
kinit = np.where(M == 3, 3.6, 3.0)                       # init_coefficients / init_geotherm (k_metased 3.6 for 3)
kstep = np.full(ny, 3.0)                                 # update_properties: k_solid_crock (3.0) or k_solid_basalt (3.0)
def flux(T, k):
    kf = 2 * k[1:] * k[:-1] / (k[1:] + k[:-1])           # face conductivity (harmonic)
    return -kf * (T[1:] - T[:-1]) / dy * 1e3, 0.5 * (z[1:] + z[:-1])   # mW/m2, positive upward
names = {1: 'amphibolite', 3: 'plutons', 4: 'metavolcanics', 5: 'material 5', 6: 'neovolcanics', 7: 'mantle'}
fig, ax = plt.subplots(1, 3, figsize=(15, 7.5), sharey=True, gridspec_kw=dict(width_ratios=[1.3, 1.3, 0.8]))
a = ax[0]
a.plot(T0, z / 1e3, color='#b2182b', lw=2, label='GEOTHERM=0 (default): layer formula, 900 °C cap')
a.plot(T1, z / 1e3, color='#2166ac', lw=2, label='GEOTHERM=1: steady state of the solver')
a.axvline(900, color='#b2182b', lw=0.8, ls=':'); a.axvline(1000, color='#555555', lw=0.8, ls=':')
a.text(1005, 1, 'BOTTOM_BC=0 fixes\nthe bottom row at 1000 °C', fontsize=8, color='#555555', va='top')
a.set_xlabel('temperature (°C)'); a.set_ylabel('depth below the ground (km)'); a.legend(fontsize=8.5, frameon=False, loc='lower left')
a.set_title('starting temperature, center column', fontsize=10, loc='left')
a = ax[1]
for T, c, lab in ((T0, '#b2182b', 'GEOTHERM=0'), (T1, '#2166ac', 'GEOTHERM=1')):
    q, zz = flux(T, kinit); a.plot(q, zz / 1e3, color=c, lw=1.8, label=f'{lab}, k at set-up')
    q, zz = flux(T, kstep); a.plot(q, zz / 1e3, color=c, lw=1.2, ls='--', label=f'{lab}, k from step 1')
a.set_xlim(0, 120); a.set_xlabel('upward heat flux (mW/m²)'); a.legend(fontsize=8.5, frameon=False, loc='lower right')
a.set_title('heat flux between rows (steady state: smooth, falling\nwith depth by the heat produced above)', fontsize=10, loc='left')
a = ax[2]
a.plot(kinit, z / 1e3, color='#333333', lw=2, label='set-up (init_coefficients)')
a.plot(kstep, z / 1e3, color='#f28e2b', lw=1.5, ls='--', label='every step (update_properties)')
a.set_xlim(2.5, 4.0); a.set_xlabel('conductivity (W/m/K)'); a.legend(fontsize=8, frameon=False, loc='lower left')
a.set_title('conductivity and material', fontsize=10, loc='left')
b = np.where(M[1:] != M[:-1])[0]
for i in b:
    zb = 0.5 * (z[i] + z[i + 1]) / 1e3
    for aa in ax:
        aa.axhline(zb, color='#999999', lw=0.6)
for i0, i1 in zip(np.r_[0, b + 1], np.r_[b, ny - 1]):
    ax[2].text(3.95, 0.5 * (z[i0] + z[i1]) / 1e3, f'{M[i0]} {names.get(M[i0], "")}', fontsize=8, ha='right', va='center')
for aa in ax:
    aa.invert_yaxis() if aa is ax[0] else None
    aa.grid(color='#eeeeee', lw=0.6)
    for sp in ('top', 'right'):
        aa.spines[sp].set_visible(False)
fig.suptitle('Starting geotherm, d_flat test without air (40×255×40, 225 m rows): grey lines = material boundaries', fontsize=11)
fig.tight_layout(rect=(0, 0, 1, 0.95)); fig.savefig('fig_geotherm.png', dpi=130)
for lab, T in (('g0', T0), ('g1', T1)):
    q, zz = flux(T, kinit)
    i = np.argmax(np.abs(np.diff(T)))
    print(lab, 'T at 10/20/30/40/45/57 km:', [round(float(np.interp(d, z[::-1], T[::-1]))) for d in (10e3, 20e3, 30e3, 40e3, 45e3, 57e3)],
          ' surface flux', round(float(q[-1]), 1), ' largest row-to-row step', round(float(abs(np.diff(T)).max()), 1), 'C at', round(z[i] / 1e3, 2), 'km')
print('materials top-down:', [(names[M[i0]], round(z[i0] / 1e3, 2)) for i0 in np.r_[ny - 1, b][::-1][::-1]][:8])
