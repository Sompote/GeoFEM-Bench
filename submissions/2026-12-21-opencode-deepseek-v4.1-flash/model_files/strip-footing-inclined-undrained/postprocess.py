"""Post-process FE results: load-displacement curves, mesh convergence and plots."""
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from scipy.optimize import least_squares
import json, os

def load_records(fn):
    r = np.load(fn)['records']
    return r  # columns: step, uy, V, ux, Hreact

def interp_V(records, target_uy):
    uy = records[:, 1]; V = records[:, 2]
    order = np.argsort(uy)
    return float(np.interp(target_uy, uy[order], V[order]))

def main():
    target = -0.10
    # main meshes: (file, n_in, n_side, ny, label)
    main_meshes = [
        ('res_coarse_combined_new.npz', 10, 16, 28, 'coarse'),
        ('res_fine_combined_new.npz',   16, 24, 42, 'fine'),
        ('res_finer_combined.npz',      20, 30, 54, 'finer'),
    ]
    vals = []
    for fn, ni, ns, ny, label in main_meshes:
        if not os.path.exists(fn):
            continue
        r = load_records(fn)
        v = interp_V(r, target)
        vals.append(dict(file=fn, ni=ni, ns=ns, ny=ny, label=label, v=v, rec=r))
        print(f'{label:6s} ({ni},{ns},{ny}): V({target}) = {v:.3f} kN/m; last={r[-1,2]:.3f} at uy={r[-1,1]:.5f}')

    # sensitivity runs (if available)
    sens = {}
    sens_specs = [
        ((10, 16, 28), 'baseline'),
        ((16, 16, 28), 'refine n_in only'),
        ((10, 24, 28), 'refine n_side only'),
        ((10, 16, 42), 'refine ny only'),
    ]
    for (ni, ns, ny), lab in sens_specs:
        fn = f'sens3_{ni}_{ns}_{ny}.npz'
        if os.path.exists(fn):
            r = load_records(fn)
            sens[(ni, ns, ny)] = interp_V(r, target)
            print(f'sens3 ({ni},{ns},{ny}) {lab}: V({target}) = {sens[(ni,ns,ny)]:.3f}')

    # fit V = V0 + A*n_in^-q + B*n_side^(-1.4 q) + C*ny^(-1.4 q)
    fit_entries = []
    if (10, 16, 28) in sens:
        for (ni, ns, ny), v in sens.items():
            fit_entries.append([ni, ns, ny, v])
    else:
        for d in vals:
            fit_entries.append([d['ni'], d['ns'], d['ny'], d['v']])
    # add main fine/finer not equal to sensitivity entries
    for d in vals:
        key = (d['ni'], d['ns'], d['ny'])
        if all(not (e[0] == key[0] and e[1] == key[1] and e[2] == key[2]) for e in fit_entries):
            fit_entries.append([d['ni'], d['ns'], d['ny'], d['v']])
    D = np.array(fit_entries, dtype=float)
    nin, ns, ny, Vv = D.T
    def resid(p):
        V0, A, B, C, q = p
        return V0 + A * nin**(-q) + B * ns**(-1.4 * q) + C * ny**(-1.4 * q) - Vv
    sol = least_squares(resid, [445.0, 16.0, 1000.0, 500.0, 0.82],
                        bounds=([300.0, -1e5, -1e5, -1e5, 0.1],
                                [600.0, 1e5, 1e5, 1e5, 3.0]))
    V0, A, B, C, q = sol.x
    rms = float(np.sqrt(np.mean(sol.fun**2)))
    print(f'\nMulti-direction mesh fit: V0={V0:.2f} kN/m, q={q:.3f}, '
          f'A={A:.1f}, B={B:.1f}, C={C:.1f}, rms={rms:.3f} kN/m')
    print('  points used:', len(D))
    for row, pred in zip(D, Vv + sol.fun):
        print(f'   n=({int(row[0])},{int(row[1])},{int(row[2])}): FE={row[3]:.3f}, fit={pred:.3f}')

    summary = dict(V_extrap=float(V0), fit_q=float(q), fit_rms=float(rms),
                   fit_A=float(A), fit_B=float(B), fit_C=float(C),
                   main=[{k: (float(v) if isinstance(v, (float, np.floating)) else v)
                          for k, v in d.items() if k != 'rec'} for d in vals])
    with open('fit_summary.json', 'w') as f:
        json.dump(summary, f, indent=2)

    # load-displacement plot
    fig, ax = plt.subplots(figsize=(7.2, 4.6))
    for d in vals:
        r = d['rec']
        ax.plot(-r[:, 1], r[:, 2], lw=1.4, label=f"{d['label']} ({d['ni']},{d['ns']},{d['ny']})")
    ax.axhline(V0, color='k', ls='--', lw=1, label=f'extrapolated limit = {V0:.1f} kN/m')
    ax.set_xlabel('Vertical penetration $|u_y|$ (m)')
    ax.set_ylabel('Vertical reaction $V$ (kN/m)')
    ax.set_title('Vertical reaction vs penetration at constant $H=50$ kN/m')
    ax.grid(True, alpha=0.3); ax.legend(fontsize=8)
    fig.tight_layout(); fig.savefig('load_displacement.png', dpi=160); plt.close(fig)

    # convergence plot: V vs mesh parameter plus sensitivity bars
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.3))
    ax = axes[0]
    qside = np.array([1.0 / d['ns'] for d in vals])
    Vmain = np.array([d['v'] for d in vals])
    ax.plot(qside, Vmain, 'o-', label='main meshes')
    # constrained power curve in 1/n_side matching main points with V0 fixed
    if len(vals) >= 2:
        # fit C and p to main points with V0 fixed
        def r2(p):
            cc, pp = p
            return V0 + cc * qside ** pp - Vmain
        s2 = least_squares(r2, [1000.0, 1.1])
        qq = np.linspace(0, qside.max() * 1.05, 100)
        ax.plot(qq, V0 + s2.x[0] * qq ** s2.x[1], '--',
                label=f'power fit, $V_0$={V0:.1f}')
    ax.axhline(V0, color='r', ls=':', lw=1.5, label='extrapolated $V_{ult}$')
    ax.plot(0, V0, 'r*', ms=12)
    ax.set_xlabel('$1/n_{side}$ (mesh refinement parameter)')
    ax.set_ylabel('$V$ at $u_y=-0.10$ m (kN/m)')
    ax.set_title('Mesh convergence of combined-load plateau')
    ax.grid(True, alpha=0.3); ax.legend(fontsize=8)

    ax = axes[1]
    if sens:
        labels = ['base', 'refine\n$n_{in}$', 'refine\n$n_{side}$', 'refine\n$n_y$']
        base = sens[(10, 16, 28)]
        vals_s = [base,
                  sens.get((16, 16, 28), np.nan),
                  sens.get((10, 24, 28), np.nan),
                  sens.get((10, 16, 42), np.nan)]
        ax.bar(range(4), vals_s, color=['gray', '#4c72b0', '#dd8452', '#55a868'])
        ax.set_xticks(range(4)); ax.set_xticklabels(labels)
        ax.set_ylim(470, 510)
        ax.set_ylabel('$V$ at $u_y=-0.10$ m (kN/m)')
        ax.set_title('One-at-a-time mesh sensitivity (coarse base)')
        ax.grid(True, axis='y', alpha=0.3)
        for i, v in enumerate(vals_s):
            if np.isfinite(v):
                ax.text(i, v + 0.4, f'{v:.1f}', ha='center', fontsize=8)
    fig.tight_layout(); fig.savefig('mesh_convergence.png', dpi=160); plt.close(fig)
    print('Wrote load_displacement.png, mesh_convergence.png, fit_summary.json')

if __name__ == '__main__':
    main()
