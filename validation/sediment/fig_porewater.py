"""fig_porewater.py: effect of pore water (heat solve) and compaction on the rift fill (2026-12-20).
Three versions: v1 grains only in the heat solve, porosity 0.30 at every depth; v2 pore water and compaction by the
starting depth law with cells of fixed size (grains gained); now: v2 with compaction thinning the layers (grains kept).
Left: center-column temperature vs depth at 4 Myr for half fill, and without sediment.
Right: center column basement and ground vs time for half and full fill and half fill with Te 15 km."""
import numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
G = '../geotherm/'; NX, NY, NZ, DY, J0 = 150, 255, 4, 0.225, 235
def last(f):
    b = open(f, 'rb').read(); i = 0
    while i < len(b):
        L = int.from_bytes(b[i:i + 4], 'big'); a = np.frombuffer(b[i + 4:i + 4 + L], '>f8'); i += L + 8
    return a.reshape(NZ, NY, NX).transpose(2, 1, 0)
fig, ax = plt.subplots(1, 2, figsize=(13, 4.6))
z = (J0 - np.arange(NY) - 1) * DY
M = np.rint(last(G + 'rs_half/COMPOSITION')[74, :, 1]); S = np.rint(last(G + 'rs_half/SEDIMENT')[74, :, 1])
for f, lab, c, ls in ((G + 'rs_none/TEMP', 'no sediment', '#555555', '-'), ('v1/TEMP_rs_half', 'half fill, before (grains only, porosity 0.30)', '#d95f02', '--'),
                      ('v2/TEMP_rs_half', 'half fill, compaction, fixed cells', '#d95f02', ':'),
                      (G + 'rs_half/TEMP', 'half fill, compaction thins the layer (now)', '#d95f02', '-')):
    T = last(f)[74, :, 1]; ok = z > -0.01 if 'none' in f else np.ones(NY, bool)
    ax[0].plot(T, z, color=c, ls=ls, lw=1.6, label=lab)
js = np.where(S == 1)[0]
if len(js): ax[0].axhspan((J0 - js.max() - 1) * DY, (J0 - js.min()) * DY, color='#7570b3', alpha=0.15, lw=0, label='sediment (now)')
ax[0].set_ylim(12, -3); ax[0].set_xlim(-5, 320); ax[0].set_xlabel('temperature (C)'); ax[0].set_ylabel('depth below the starting ground (km)')
ax[0].set_title('center column at 4 Myr', loc='left', fontsize=9); ax[0].legend(fontsize=8, frameon=False, loc='upper right')
for d, lab, c in (('rs_half', 'fill 0.5', '#d95f02'), ('rs_full', 'fill 1', '#7570b3'), ('rs_half_te15', 'fill 0.5, Te 15 km', '#e7298a')):
    for src, lw, ls, tag in (('v1/' + d + '/SEDIMENT_INFO', 0.8, '-', 'no compaction'), ('v2/' + d + '/SEDIMENT_INFO', 1.0, '--', 'fixed cells'),
                             (G + d + '/SEDIMENT_INFO', 2.0, '-', 'thinning')):
        s = np.loadtxt(src, comments='#'); t = s[:, 1] / 1e6
        ax[1].plot(t, -(J0 - (s[:, 4] - s[:, 3])) * DY, color=c, lw=lw, ls=ls, label=f'{lab}, {tag}')
ax[1].set_xlabel('time (Myr)'); ax[1].set_ylabel('elevation (km, from the starting ground)')
ax[1].set_title('center column basement (top of the pre-sediment rock)', loc='left', fontsize=9)
ax[1].legend(fontsize=6.5, frameon=False, loc='lower left', ncol=2)
for a in ax:
    a.grid(color='#eeeeee', lw=0.6)
    for sp in ('top', 'right'): a.spines[sp].set_visible(False)
fig.tight_layout(); fig.savefig('fig_porewater.png', dpi=120)
for d in ('rs_half', 'rs_full', 'rs_half_te15', 'rs_slow'):
    for src, tag in (('v1/' + d + '/SEDIMENT_INFO', 'v1'), ('v2/' + d + '/SEDIMENT_INFO', 'v2'), (G + d + '/SEDIMENT_INFO', 'now')):
        s = np.loadtxt(src, comments='#')[-1]
        print(f'{d:13s} {tag:6s} ground {(J0 - s[4]) * DY:5.2f} km below, basement {(J0 - s[4] + s[3]) * DY:5.2f}, sediment {s[3] * DY:4.2f} km, volume {s[2]:6.1f} km3')
T1 = last('v1/TEMP_rs_half')[74, :, 1]; T2 = last('v2/TEMP_rs_half')[74, :, 1]; T3 = last(G + 'rs_half/TEMP')[74, :, 1]
for dd in (2, 4, 6, 10):
    j = J0 - int(round(dd / DY)); print(f'center T at {dd} km below the start: v1 {T1[j]:.0f} C, v2 {T2[j]:.0f} C, now {T3[j]:.0f} C')
for d in ('rs_half', 'rs_full', 'rs_half_te15', 'rs_slow', 'c_half', 'c_half_te10'):
    s = np.loadtxt((G if d[0] == 'r' else '') + d + '/SEDIMENT_INFO', comments='#')[-1]
    print(f'{d:13s} grains deposited {s[7]:8.2f} km3, in the domain {s[8]:8.2f} km3 ({(s[8] / s[7] - 1) * 100:+.2f} %), rows removed {int(s[9])}')
