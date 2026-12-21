#!/usr/bin/env python3
"""Driver: exact checks, mesh convergence and SSR curves for infinite slope."""
import json
import math
import time
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

import fe_infinite_slope as fis
from fe_infinite_slope import (BETA, H_VERT, GAMMA, C0, PHI0, H_NORMAL,
                               Mesh, SolidModel, mc_params, gravity_bc,
                               run_gravity_to_F, solve_equilibrium)

OUT = Path(__file__).parent


def exact_classical():
    sn = GAMMA * H_VERT * math.cos(BETA) ** 2
    tau = GAMMA * H_VERT * math.sin(BETA) * math.cos(BETA)
    F = (C0 + sn * math.tan(PHI0)) / tau
    return F, sn, tau


def exact_nonassociated():
    """Closed-form critical strength reduction factor for non-associated
    (psi=0) plane-strain simple-shear mode at the base:
       F^2 = F_classical^2 - tan^2(phi)."""
    Fc, _, _ = exact_classical()
    return math.sqrt(Fc * Fc - math.tan(PHI0) ** 2)


def run_ssr(mesh, psi_deg, Fmin=1.0, Fmax=1.5, dF=0.005, ngrav=10):
    """Gravity at F=1 then increase F until Newton fails. Return record list."""
    fis.PSI = math.radians(psi_deg)
    ok, model, u, epsp, st = run_gravity_to_F(mesh, 1.0, nsteps=ngrav,
                                              verbose=False)
    recs = [{'F': 1.0, 'conv': bool(ok),
             'umax': float(np.max(np.abs(u))), 'iters': 1}]
    if not ok:
        return recs
    F = 1.0
    while F < Fmax - 1e-12:
        F = round(F + dF, 8)
        mat = mc_params(F)
        bx, by = gravity_bc()
        model = SolidModel(mesh, mat, body=(bx, by))
        conv, u2, epsp2, stats = solve_equilibrium(
            model, u, epsp, maxit=150, tol=1e-8, verbose=False)
        umax = float(np.max(np.abs(u2)))
        recs.append({'F': float(F), 'conv': bool(conv), 'umax': umax,
                     'iters': stats.get('iters'),
                     'reason': stats.get('reason', '')})
        if not conv:
            break
        u, epsp = u2, epsp2
    return recs


def critical_bracket(recs):
    last_ok = None
    first_fail = None
    for r in recs:
        if r['conv']:
            last_ok = r['F']
        else:
            first_fail = r['F']
            break
    return last_ok, first_fail


if __name__ == '__main__':
    t0 = time.time()
    Fc, sn, tau_exact = exact_classical()
    Fna = exact_nonassociated()
    print(f'Exact classical SSR F = {Fc:.6f} '
          f'(sigma_n={sn:.4f} kPa, tau={tau_exact:.4f} kPa)')
    print(f'Exact non-associated (psi=0) simple-shear limit = {Fna:.6f}')

    results = {
        'parameters': {
            'beta_deg': 25.0, 'H_vertical_m': H_VERT,
            'H_normal_m': H_NORMAL, 'gamma_kN_m3': GAMMA,
            'c_kPa': C0, 'phi_deg': 30.0, 'psi_deg': 0.0,
            'E_kPa': fis.E, 'nu': fis.NU,
        },
        'exact_infinite_slope': {
            'factor_of_safety': Fc,
            'sigma_n_base_kPa': sn,
            'tau_base_kPa': tau_exact,
            'nonassociated_psi0_limit': Fna,
        },
        'mesh_convergence_nonassociated_psi0': [],
        'ssr_curves': {},
    }

    # Mesh convergence of the non-associated (psi = 0) FE SSR calculation
    meshes = [(2, 12), (4, 12), (4, 24), (4, 48), (8, 24), (8, 48)]
    for nx, ny in meshes:
        mesh = Mesh(nx, ny, 4.0)
        recs = run_ssr(mesh, psi_deg=0.0, Fmin=1.0, Fmax=1.34,
                       dF=0.002, ngrav=10)
        last_ok, first_fail = critical_bracket(recs)
        results['mesh_convergence_nonassociated_psi0'].append({
            'nx': nx, 'ny': ny, 'nelem': mesh.nelem,
            'last_converged': last_ok, 'first_nonconverged': first_fail,
            'midpoint': None if first_fail is None else
            0.5 * (last_ok + first_fail),
        })
        print(f'mesh {nx}x{ny}: last_ok={last_ok} fail={first_fail}')
        if (nx, ny) in [(4, 24), (4, 48)]:
            results['ssr_curves'][f'psi0_{nx}x{ny}'] = recs

    # Associated-flow check (dilation angle = phi) for comparison with classical
    mesh = Mesh(4, 48, 4.0)
    recs_assoc = run_ssr(mesh, psi_deg=30.0, Fmin=1.0, Fmax=1.45,
                         dF=0.005, ngrav=10)
    last_ok, first_fail = critical_bracket(recs_assoc)
    results['associated_psi30_check'] = {
        'last_converged': last_ok, 'first_nonconverged': first_fail,
    }
    results['ssr_curves']['psi30_4x48'] = recs_assoc
    print(f'associated psi=30 (4x48): last_ok={last_ok} fail={first_fail}')

    # Save convergence/curve data
    with open(OUT / 'results.json', 'w') as f:
        json.dump(results, f, indent=2)

    # Plot SSR curves
    fig, ax = plt.subplots(figsize=(6.4, 4.4))
    for key, color, marker in [
        ('psi0_4x24', 'tab:blue', 'o'),
        ('psi0_4x48', 'tab:cyan', 's'),
        ('psi30_4x48', 'tab:red', '^'),
    ]:
        rec = results['ssr_curves'][key]
        Fs = [r['F'] for r in rec if r['conv']]
        us = [r['umax'] * 1000.0 for r in rec if r['conv']]  # mm
        ax.plot(Fs, us, marker=marker, ms=3.5, lw=1.2, color=color,
                label=key.replace('_', ' '))
    ax.axvline(Fna, color='tab:blue', ls='--', lw=1.0,
               label=f'exact psi=0 limit {Fna:.3f}')
    ax.axvline(Fc, color='tab:red', ls='--', lw=1.0,
               label=f'exact classical {Fc:.3f}')
    ax.set_xlabel('strength reduction factor F')
    ax.set_ylabel('max displacement (mm)')
    ax.set_yscale('log')
    ax.grid(True, which='both', alpha=0.3)
    ax.legend(fontsize=7)
    fig.tight_layout()
    fig.savefig(OUT / 'plot_ssr_curves.png', dpi=160)
    plt.close(fig)

    # Stress profile check at F=1.28 (non-associated, 8x48 mesh)
    fis.PSI = 0.0
    mesh = Mesh(8, 48, 4.0)
    ok, model, u, epsp, st = run_gravity_to_F(mesh, 1.0, nsteps=10,
                                              verbose=False)
    mat = mc_params(1.28)
    bx, by = gravity_bc()
    model = SolidModel(mesh, mat, body=(bx, by))
    conv, u, epsp, stats = solve_equilibrium(model, u, epsp, maxit=150,
                                             tol=1e-8)
    eps = model.strains(u)
    sig, epsp_new = fis.return_mapping(eps, epsp, model.mat)
    # y coordinate of each gauss point (element ordering in Mesh: i outer, j inner)
    ye = H_NORMAL / mesh.ny
    gp = 1.0 / math.sqrt(3.0)
    etas = [-gp, gp, gp, -gp]
    ygp = []
    for i in range(mesh.nx):
        for j in range(mesh.ny):
            for eta in etas:
                ygp.append((j + 0.5 * (1.0 + eta)) * ye)
    ygp = np.array(ygp)
    depth_vert = ygp / math.cos(BETA)   # vertical depth below slope surface
    # average over x (should be uniform)
    order = np.argsort(depth_vert)
    fig, ax = plt.subplots(figsize=(5.2, 4.6))
    ax.plot(-sig[order, 1], depth_vert[order], '.', ms=2.5,
            label=r'$-\sigma_{nn}$ FE')
    z = np.linspace(0, H_VERT, 100)
    ax.plot(GAMMA * z * math.cos(BETA) ** 2, z, 'k--', lw=1.0,
            label=r'$\gamma z\cos^2\beta$ exact')
    ax.plot(np.abs(sig[order, 2]), depth_vert[order], '.', ms=2.5,
            label=r'$|\tau|$ FE')
    ax.plot(GAMMA * z * math.sin(BETA) * math.cos(BETA), z, 'r--', lw=1.0,
            label=r'$\gamma z\sin\beta\cos\beta$ exact')
    ax.invert_yaxis()
    ax.set_xlabel('stress (kPa)')
    ax.set_ylabel('vertical depth z (m)')
    ax.grid(True, alpha=0.3)
    ax.legend(fontsize=7)
    fig.tight_layout()
    fig.savefig(OUT / 'plot_stress_profile.png', dpi=160)
    plt.close(fig)
    results['stress_profile_check'] = {
        'F': 1.28, 'converged': bool(conv),
        'fe_max_sigma_nn_kPa': float(np.max(-sig[:, 1])),
        'exact_base_sigma_nn_kPa': float(sn),
        'fe_max_abs_tau_kPa': float(np.max(np.abs(sig[:, 2]))),
        'exact_base_tau_kPa': float(tau_exact),
    }
    with open(OUT / 'results.json', 'w') as f:
        json.dump(results, f, indent=2)
    print('wrote results.json, plots; elapsed', time.time() - t0)
