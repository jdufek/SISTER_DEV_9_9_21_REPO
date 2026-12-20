"""fig_feeder.py: feeder dikes on a resolved grid (fine_examples.sh, 2026-12-20): d_flat on a 3 km x 3 km domain with 30 m
cells in x and z; feeder 3 cells (90 m) thick, z length 0.25 of its sill's. Top: x-depth sections through the middle (z) after 400 steps (20 kyr), sills and dikes
(material 2) and isotherms; without and with the feeder dike. Bottom left: plan view (x-z) of material 2 at 20 km depth
(the dike sheets, striking along z). Bottom right: melt in the domain and intruded volume over time."""
import numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
NX, NY, NZ, DX, DY = 100, 255, 100, 30.0, 225.0
def recs(f):
    b = open(f, 'rb').read(); o = []; i = 0
    while i < len(b):
        L = int.from_bytes(b[i:i + 4], 'big'); o.append(np.frombuffer(b[i + 4:i + 4 + L], '>f8').reshape(NZ, NY, NX)); i += L + 8
    return o
CASES = [('q_off', 'no feeder dike'), ('q_on', 'feeder dike (90 m, 0.25 of the sill z length)')]
fig = plt.figure(figsize=(13, 10)); gs = fig.add_gridspec(2, 2, height_ratios=[1.6, 1])
x = (np.arange(NX) + 0.5) * DX / 1e3
for c, (d, lab) in enumerate(CASES):
    a = fig.add_subplot(gs[0, c]); M = np.rint(recs(f'{d}/COMPOSITION')[-1]); T = recs(f'{d}/TEMP')[-1]
    jg = max(np.where((M[NZ // 2] != 20).any(axis=1))[0]); dep = (jg - np.arange(NY)) * DY / 1e3
    s = M[NZ // 2]
    img = np.where(s == 2, 2, np.where(s == 7, 1, np.where(s == 20, -1, 0)))
    a.pcolormesh(np.arange(NX + 1) * DX / 1e3, (jg + 0.5 - np.arange(NY + 1)) * DY / 1e3, img,
                 cmap=matplotlib.colors.ListedColormap(['#ffffff', '#e8e0d0', '#80cdc1', '#b2182b']), vmin=-1.5, vmax=2.5)
    cs = a.contour(x, dep, np.ma.masked_where(s == 20, T[NZ // 2]), levels=np.arange(200, 1300, 200), colors='#333333', linewidths=0.7)
    a.clabel(cs, fmt='%d', fontsize=6); a.set_ylim(48, -1); a.set_xlim(0, NX * DX / 1e3); a.set_xlabel('x (km)'); a.set_ylabel('depth (km)')
    a.set_title(f'{lab}: section at mid z, 20 kyr', loc='left', fontsize=9)
M = np.rint(recs('q_on/COMPOSITION')[-1]); jg = max(np.where((M[NZ // 2] != 20).any(axis=1))[0]); j20 = jg - int(20000 / DY)
a = fig.add_subplot(gs[1, 0]); a.pcolormesh(np.arange(NX + 1) * DX / 1e3, np.arange(NZ + 1) * DX / 1e3, (M[:, j20, :] == 2),
                                            cmap=matplotlib.colors.ListedColormap(['#e8e0d0', '#b2182b']))
a.set_aspect('equal'); a.set_xlabel('x (km)'); a.set_ylabel('z (km)'); a.set_title('feeder run: material 2 at 20 km depth (plan view)', loc='left', fontsize=9)
a = fig.add_subplot(gs[1, 1]); t = (np.arange(400) + 1) * 50 / 1e3
for (d, lab), col in zip(CASES, ('#9ecae1', '#08519c')):
    a.plot(t, np.loadtxt(f'{d}/TotalMelt') / 1e9, color=col, lw=1.8, label=f'melt in the domain, {lab}')
    a.plot(t, np.cumsum(np.loadtxt(f'{d}/INTRUSION_VOLUME')) / 1e9, color=col, lw=1.2, ls='--', label=f'intruded (cumulative), {lab}')
a.set_xlabel('time (kyr)'); a.set_ylabel('volume (km$^3$)'); a.set_yscale('log'); a.grid(color='#eeeeee', lw=0.6)
for sp in ('top', 'right'): a.spines[sp].set_visible(False)
a.legend(fontsize=7, frameon=False)
fig.legend([plt.Rectangle((0, 0), 1, 1, color=c) for c in ('#e8e0d0', '#80cdc1', '#b2182b')], ['crust', 'mantle (7)', 'sills and dikes (material 2)'],
           loc='upper right', ncol=3, fontsize=8, frameon=False)
fig.suptitle('Feeder dikes (FEEDER_DIKE 1) on a 30 m grid (3 km x 3 km): d_flat case, 400 intrusions over 20 kyr', x=0.01, ha='left', fontsize=10)
fig.tight_layout(rect=(0, 0, 1, 0.96)); fig.savefig('fig_feeder.png', dpi=110)
# volumes: feeder cells (SILL_ROOM_SUMMARY) and sills
cv = DX * DY * DX
fc = int([l for l in open('q_on/SILL_ROOM_SUMMARY') if 'feeder dike cells placed' in l][0].split()[-1])
tot = {d: np.loadtxt(f'{d}/INTRUSION_VOLUME').sum() / 1e9 for d, _ in CASES}
fd = fc * cv / 1e9
out = (f'intruded (km3): off {tot["q_off"]:.2f}, on {tot["q_on"]:.2f}; feeder dikes {fd:.2f}, sills {tot["q_on"] - fd:.2f}, '
       f'dike/sill {fd / (tot["q_on"] - fd):.2f}; per intrusion dike {fd / 400:.4f} sill {(tot["q_on"] - fd) / 400:.4f}; '
       f'melt at the end (km3): off {np.loadtxt("q_off/TotalMelt")[-1] / 1e9:.2f}, on {np.loadtxt("q_on/TotalMelt")[-1] / 1e9:.2f}')
open('FEEDER_VOLUMES.txt', 'w').write(out + '\n'); print(out)
