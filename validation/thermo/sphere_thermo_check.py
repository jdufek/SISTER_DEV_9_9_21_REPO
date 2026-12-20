"""sphere_thermo_check.py OUT_DIR LABEL=RUN_DIR [LABEL=RUN_DIR ...]

Energy check of the MELTS heat capacity and latent heat (MELTS_THERMO, melt_curve.f90, 2026-12-19): a sphere of sill
magma (SPHERE test mode) cooling in the 3-D model against a 1-D radial (spherically symmetric) solution of the same
equation with the same physics, all read from the run's own output files:
    rho(f) [cp(f) dT/dt + dLam(f)/dt] = div(k(T,f) grad T)
  - melt fraction f(T): MELT_CURVES, interpolated between the pressure columns at the center pressure (PRESSURE_INFO)
    as mc_eval does; sphere = material 2, host = the material of the far x cell at the center (SPHERE_PROFILES);
  - cp(f) and Lam(f) (latent enthalpy): CP_TABLE_n / LATENT_TABLE_n as init_melt_thermo and mc_cp/mc_lam build them
    if the run has THERMO_INFO (MELTS_THERMO=1); otherwise cp 1100 and Lam = 4.0e5 f;
  - k: k0 of each material (CONDUCTIVITY_INFO), k0/(1.007+T(0.0036-0.0072/k0)) with T capped at 600 C, mixed
    linearly with melt 1.5; harmonic mean at faces;
  - density: if the run has DENSITY_INFO (MELTS_DENSITY=1), DENSITY_TABLE_n (system) by f and pressure, linear below
    f=0.05 to the row-1 crystal density (SOLID_DENSITY_TABLE_n) at f=0, as mc_rho; otherwise material 2 3100 solid /
    2750 melt, crust 3000 / 2700 (update_properties), mixed by f.
Solved by an explicit enthalpy method (h(T) = int cp dT + Lam(f(T)) tabulated, inverted each step) on a 25 m radial
grid out to the model's half-width, held at the host temperature there. The sphere starts fully molten at DikeTemp
(h = S(DikeTemp) + Lam(1)), as init_sphere sets it. It differs from the 3-D model in geometry (true sphere, spherical
outer boundary at the half-width; the model has 225 m cubes and a box) and has no depth gradient in the background.
Writes fig_sphere_thermo.png and SPHERE_THERMO.txt in OUT_DIR.
"""
import os, re, sys
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

YR = 3600.0 * 24.0 * 365.25


def melt_curves(d):
    cur = {}; L = open(os.path.join(d, 'MELT_CURVES')).read().split('\n')[1:]
    i = 0
    while i < len(L):
        if not L[i].strip(): i += 1; continue
        m, c, p, n = L[i].split(); n = int(n)
        pts = np.array([[float(x) for x in L[i + 1 + j].split()] for j in range(n)])
        cur.setdefault(int(m), {})[int(c)] = pts; i += 1 + n
    return cur


def colw(pk, pk1=1.0):
    x = pk - pk1 + 1.0
    if x <= 1: return 1, 1, 0.0
    if x >= 10: return 10, 10, 0.0
    a = int(x); return a, a + 1, x - a


def f_of_T(cur, mat, pk, T):
    a, b, w = colw(pk)
    fa = np.interp(T, cur[mat][a][:, 0], cur[mat][a][:, 1], left=0.0, right=1.0)
    fb = np.interp(T, cur[mat][b][:, 0], cur[mat][b][:, 1], left=0.0, right=1.0)
    return (1 - w) * fa + w * fb


def cpshape(Tc):
    """mc_cpshape: mean Berman (1988) cp shape of ten silicates, 1 at 1000 C"""
    T = np.asarray(Tc, float) + 273.15
    return 1.21335421 - 7.14657201 / np.sqrt(T) - 2.35171254e4 / T ** 2 + 2.97947716e6 / T ** 3


def thermo(d, mat, pk, Ts=None):
    """cp(f, T), Lam(f) functions of material mat at pressure pk (kbar), as melt_curve.f90; below the solidus Ts
    cp follows the Berman shape (2026-12-19) if the run is from that build (THERMO_INFO says so)"""
    if not os.path.exists(os.path.join(d, 'THERMO_INFO')) or mat not in (1, 2, 3, 4, 5, 6, 11):
        return (lambda f, T: np.full_like(np.asarray(f, float), 1100.0)), (lambda f: 4.0e5 * np.asarray(f, float))
    tdep = 'Berman' in open(os.path.join(d, 'THERMO_INFO')).readline()
    C = np.loadtxt(os.path.join(d, f'CP_TABLE_{mat}')); Lt = np.loadtxt(os.path.join(d, f'LATENT_TABLE_{mat}'))
    a, b, w = colw(pk)
    def lam_col(p):
        l = Lt[:, p - 1]; lam = np.zeros(21); lam[1] = 0.05 * l[0]
        for k in range(2, 21): lam[k] = lam[k - 1] + 0.05 * 0.5 * (l[k - 2] + l[k - 1])
        return lam
    lam = (1 - w) * lam_col(a) + w * lam_col(b)
    cpr = (1 - w) * C[:, a - 1] + w * C[:, b - 1]          # rows at f = 0.05 .. 1
    fg = 0.05 * np.arange(21)
    def cpf(f, T):
        c = np.interp(np.clip(f, 0.05, 1.0), fg[1:], cpr)
        if tdep and Ts is not None:
            T = np.asarray(T, float); low = (np.asarray(f) <= 0) & (T < Ts)
            c = np.where(low, c * cpshape(np.maximum(T, 0.0)) / cpshape(Ts), c)
        return c
    return cpf, (lambda f: np.interp(np.clip(f, 0, 1), fg, lam))


def rho_fn(d, mat, pk):
    """density(f) as mc_rho (MELTS_DENSITY=1), else the constants mixed by f"""
    if os.path.exists(os.path.join(d, 'DENSITY_INFO')) and mat in (1, 2, 3, 4, 5, 6, 11):
        D = np.loadtxt(os.path.join(d, f'DENSITY_TABLE_{mat}')); S = np.loadtxt(os.path.join(d, f'SOLID_DENSITY_TABLE_{mat}'))
        a, b, w = colw(pk)
        rows = np.concatenate([[(1 - w) * S[0, a - 1] + w * S[0, b - 1]], (1 - w) * D[:, a - 1] + w * D[:, b - 1]])
        fg = 0.05 * np.arange(21)
        return lambda f: np.interp(np.clip(f, 0, 1), fg, rows)
    rs, rm = (3100.0, 2750.0) if mat == 2 else (3000.0, 2700.0)
    return lambda f: (1 - np.asarray(f, float)) * rs + np.asarray(f, float) * rm


def k0s(d):
    t = open(os.path.join(d, 'CONDUCTIVITY_INFO')).read()
    return {int(m): float(v) for m, v in re.findall(r'material\s+(\d+)\s+k0\s+([\d.]+)', t)}


def rock_k(k0, T, f):
    tc = np.clip(T, 0.0, 600.0)
    return (1 - f) * k0 / (1.007 + tc * (0.0036 - 0.0072 / k0)) + f * 1.5


def read_run(d):
    info = open(os.path.join(d, 'SPHERE_INFO')).read()
    num = lambda key: float(re.search(re.escape(key) + r'\s+([-\d.]+)', info).group(1))
    ic, jc, kc = map(int, re.search(r'center cell I J K\s+(\d+)\s+(\d+)\s+(\d+)', info).groups())
    r = dict(ic=ic, jc=jc, kc=kc, a=num('equivalent radius (m)'), T0=num('starting temperature DikeTemp (C)'),
             dt=num('time step (yr)'), xc=float(re.search(r'center x, depth, z \(m\)\s+([-\d.]+)', info).group(1)))
    P = np.loadtxt(os.path.join(d, 'PRESSURE_INFO'), comments='#')
    r['pk'] = float(P[P[:, 0] == jc][0, 4]) / 100.0          # MPa -> kbar
    p = np.loadtxt(os.path.join(d, 'SPHERE_PROFILES'))
    r['prof'] = {int(s): p[(p[:, 0] == s) & (p[:, 1] == 1)][:, 2:] for s in np.unique(p[:, 0])}
    x0 = r['prof'][0]
    r['Th'] = float(np.mean(x0[:3, 1])); r['host'] = int(x0[0, 3])
    r['melt'] = np.loadtxt(os.path.join(d, 'SPHERE_MELT'))
    r['thermo'] = os.path.exists(os.path.join(d, 'THERMO_INFO'))
    return r


def reference(d, r, t_end_yr, dr=25.0):
    cur = melt_curves(d); k0 = k0s(d)
    R = r['xc']; n = int(round(R / dr)); rc = (np.arange(n) + 0.5) * dr; rf = np.arange(n + 1) * dr
    vol = 4.0 / 3.0 * np.pi * (rf[1:] ** 3 - rf[:-1] ** 3); area = 4 * np.pi * rf ** 2
    mag = rc < r['a']; mats = np.where(mag, 2, r['host'])
    Tg = np.arange(0.0, 1600.0, 0.05)
    H = {}
    for m in (2, r['host']):
        a_, b_, w_ = colw(r['pk']); Ts = (1 - w_) * cur[m][a_][0, 0] + w_ * cur[m][b_][0, 0]
        cpf, lamf = thermo(d, m, r['pk'], Ts); fT = f_of_T(cur, m, r['pk'], Tg)
        c = cpf(fT, Tg); S = np.concatenate([[0], np.cumsum(0.5 * (c[1:] + c[:-1]) * np.diff(Tg))])
        H[m] = (S + lamf(fT), S, lamf)
    def T_of_h(m, h): return np.interp(h, H[m][0], Tg)
    def f_T(m, T): return f_of_T(cur, m, r['pk'], T)
    h = np.where(mag, np.interp(r['T0'], Tg, H[2][1]) + H[2][2](1.0), np.interp(r['Th'], Tg, H[r['host']][0]))
    T = np.where(mag, r['T0'], r['Th']); f = np.where(mag, 1.0, f_T(r['host'], r['Th']))
    rho_mag, rho_host = rho_fn(d, 2, r['pk']), rho_fn(d, r['host'], r['pk'])
    k0c = np.array([k0[m] for m in mats])
    out_t, out_Tc, out_vm, out_vh = [0.0], [T[0]], [float(np.sum(f[mag] * vol[mag]))], [float(np.sum(f[~mag] * vol[~mag]))]
    t = 0.0; nxt = 100.0; profs = {}
    while t < t_end_yr * YR:
        k = rock_k(k0c, T, f); rho = np.where(mag, rho_mag(f), rho_host(f))
        kf = 2 * k[1:] * k[:-1] / (k[1:] + k[:-1])
        q = np.zeros(n); flux = kf * area[1:-1] * (T[1:] - T[:-1]) / dr
        q[:-1] += flux; q[1:] -= flux
        q[-1] += 2 * k[-1] * area[-1] * (r['Th'] - T[-1]) / dr           # outer face held at the host temperature
        dt = 0.2 * dr ** 2 * np.min(rho * 700.0 / k)
        h = h + dt * q / (rho * vol); t += dt
        T = np.where(mag, T_of_h(2, h), T_of_h(r['host'], h))
        f = np.where(mag, f_T(2, T), f_T(r['host'], T))
        if t >= nxt * YR:
            out_t.append(t / YR); out_Tc.append(T[0]); out_vm.append(float(np.sum(f[mag] * vol[mag])))
            out_vh.append(float(np.sum(f[~mag] * vol[~mag]))); nxt += 100.0
            for s in list(r['prof']):
                if s > 0 and s not in profs and t / YR >= s * r['dt']: profs[s] = (rc.copy(), T.copy())
    return dict(t=np.array(out_t), Tc=np.array(out_Tc), vm=np.array(out_vm), vh=np.array(out_vh), profs=profs)


def main():
    out = sys.argv[1]; os.makedirs(out, exist_ok=True)
    runs = [a.split('=', 1) for a in sys.argv[2:]]
    fig, ax = plt.subplots(1, 3, figsize=(15, 5.2)); txt = []
    cols = ['#d62728', '#1f77b4', '#2ca02c', '#9467bd']
    for (lab, d), c in zip(runs, cols):
        r = read_run(d); t_end = r['melt'][-1, 1]
        ref = reference(d, r, t_end)
        m = r['melt']
        ax[0].plot(m[:, 1] / 1e3, m[:, 4], color=c, lw=2, label=f'{lab}: 3-D model')
        ax[0].plot(ref['t'] / 1e3, ref['Tc'], color=c, lw=1.2, ls='--', label=f'{lab}: 1-D radial')
        ax[1].plot(m[:, 1] / 1e3, m[:, 2] / 1e9, color=c, lw=2, label=f'{lab}: 3-D model')
        ax[1].plot(ref['t'] / 1e3, ref['vm'] / 1e9, color=c, lw=1.2, ls='--', label=f'{lab}: 1-D radial')
        for s, (rc, Tr) in sorted(ref['profs'].items())[::3]:
            x = r['prof'][s]; xm = (x[:, 0] - 0.5) * 225.0 - r['xc']
            ax[2].plot(xm / 1e3, x[:, 1], color=c, lw=0, marker='o', ms=3)
            ax[2].plot(np.concatenate([-rc[::-1], rc]) / 1e3, np.concatenate([Tr[::-1], Tr]), color=c, lw=1, ls='--')
        tm = m[:, 1]; Tc_ref = np.interp(tm, ref['t'], ref['Tc']); vm_ref = np.interp(tm, ref['t'], ref['vm'])
        sel = tm > 0
        half = lambda t, v: float(np.interp(0.5 * v[0], v[::-1], t[::-1])) if v[-1] < 0.5 * v[0] else float('nan')
        txt.append(f'{lab} ({d}): MELTS_DENSITY={int(os.path.exists(os.path.join(d, "DENSITY_INFO")))} MELTS_THERMO={int(r["thermo"])}  center P {r["pk"]:.2f} kbar  host material {r["host"]}  '
                   f'T_host {r["Th"]:.1f} C  T0 {r["T0"]:.1f} C  a {r["a"]:.0f} m')
        txt.append(f'   center T, model - 1-D: max |diff| {np.abs(m[sel, 4] - Tc_ref[sel]).max():.1f} C, mean {np.mean(m[sel, 4] - Tc_ref[sel]):+.1f} C')
        txt.append(f'   sphere melt volume, model - 1-D: max |diff| {np.abs(m[sel, 2] - vm_ref[sel]).max() / m[0, 2] * 100:.1f} % of the start')
        txt.append(f'   time to half the melt: model {half(tm, m[:, 2]) / 1e3:.2f} kyr, 1-D {half(ref["t"], ref["vm"]) / 1e3:.2f} kyr; '
                   f'host melt at the end: model {m[-1, 3] / 1e9:.3f}, 1-D {ref["vh"][-1] / 1e9:.3f} km3')
    ax[0].set_xlabel('time (kyr)'); ax[0].set_ylabel('center temperature (C)'); ax[0].set_title('Center of the sphere', loc='left', fontsize=10)
    ax[1].set_xlabel('time (kyr)'); ax[1].set_ylabel('melt in the sphere (km3)'); ax[1].set_title('Melt volume', loc='left', fontsize=10)
    ax[2].set_xlabel('distance from the center along x (km)'); ax[2].set_ylabel('temperature (C)')
    ax[2].set_title('Profiles (dots: model, dashed: 1-D), every 30 kyr', loc='left', fontsize=10)
    for a in ax[:2]: a.legend(fontsize=8, frameon=False)
    for a in ax:
        a.grid(color='#f0f0f0', lw=0.6)
        for s in ('top', 'right'): a.spines[s].set_visible(False)
    fig.tight_layout(); fig.savefig(os.path.join(out, 'fig_sphere_thermo.png'), dpi=130)
    open(os.path.join(out, 'SPHERE_THERMO.txt'), 'w').write('\n'.join(txt) + '\n'); print('\n'.join(txt))


main()
