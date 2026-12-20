"""fig_cp_subsolidus.py: the below-solidus heat capacity (mc_cpshape) against the Berman (1988) cp of the ten
silicates it averages, each scaled to 1200 J/kg/K at a 900 C solidus, and the MELTS row-1 values (2026-12-19)."""
import numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
import berman_cp as b
sh = lambda t: 1.21335421 - 7.14657201/np.sqrt(t+273.15) - 2.35171254e4/(t+273.15)**2 + 2.97947716e6/(t+273.15)**3
Tc = np.linspace(0, 1250, 300); fig, ax = plt.subplots(1, 2, figsize=(12, 4.8))
sil = ['albite','anorthite','sanidine','quartz','diopside','hedenbergite','forsterite','fayalite','pargasite','phlogopite']
for n in sil:
    ax[0].plot(Tc, b.cp(n, Tc), color='#b0b0b0', lw=1)
    ax[0].text(1255, b.cp(n, 1250), n, fontsize=7, va='center', color='#606060')
ax[0].set_title('Berman (1988) heat capacity of the ten silicates', loc='left', fontsize=10)
ax[0].set_xlim(0, 1450); ax[0].set_ylabel('cp (J/kg/K)'); ax[0].set_xlabel('temperature (C)')
for Ts, c in ((750, '#1f77b4'), (900, '#d62728'), (1050, '#2ca02c')):
    t = Tc[Tc <= Ts]
    ax[1].plot(t, 1200*sh(t)/sh(Ts), color=c, lw=2, label=f'solidus {Ts} C')
    ax[1].plot([Ts, 1250], [1200, 1200], color=c, lw=2, ls=':')
    for n in sil:
        ax[1].plot(t, 1200*b.cp(n, t)/b.cp(n, Ts), color=c, lw=0.5, alpha=0.4)
ax[1].axhline(1100, color='#606060', lw=1, ls='--'); ax[1].text(20, 1110, 'old constant 1100', fontsize=8, color='#606060')
ax[1].set_title('Model: MELTS value at the solidus (1200 here), Berman shape below\n(thin lines: each mineral scaled the same way)', loc='left', fontsize=10)
ax[1].set_xlabel('temperature (C)'); ax[1].set_ylabel('cp (J/kg/K)'); ax[1].legend(frameon=False, fontsize=8, loc='lower right')
for a in ax:
    a.grid(color='#f0f0f0', lw=0.6)
    for s in ('top', 'right'): a.spines[s].set_visible(False)
fig.tight_layout(); fig.savefig('fig_cp_subsolidus.png', dpi=130)
