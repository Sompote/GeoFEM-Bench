#!/usr/bin/env python3
"""Production driver: FE convergence study, limit-pressure extrapolation, plots."""
import json
import time
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

import cavity_fe as cf

OUT = Path(__file__).resolve().parent

# ---------------------------------------------------------------------------
# 1. Exact incompressible (undrained, nu=0.5) reference solution
# ---------------------------------------------------------------------------
A_plot = np.concatenate([
    [1.0],
    np.linspace(1.001, 1.05, 40),
    np.linspace(1.06, 2.0, 60),
    np.linspace(2.1, 20.0, 90),
])
p_exact_curve = np.array([cf.p_incompressible(A) for A in A_plot])
p_limit_incomp = cf.p_limit_incompressible()

# ---------------------------------------------------------------------------
# 2. Production FE run with nu = 0.49 (problem statement option)
# ---------------------------------------------------------------------------
targets_full = [1.0, 1.001, 1.002, 1.003, 1.004, 1.005, 1.006, 1.008,
                1.01, 1.02, 1.03, 1.05, 1.075, 1.1, 1.15, 1.2, 1.3, 1.5,
                1.75, 2.0, 2.5, 3.0, 4.0, 5.0, 6.0, 8.0, 10.0, 15.0, 20.0]


def set_material(nu):
    E = 2.0 * cf.G * (1.0 + nu)
    K = E / (3.0 * (1.0 - 2.0 * nu))
    cf.NU = nu
    cf.K = K
    cf.C1 = K + cf.G / 3.0
    return E, K


def p_limit_extrap(A, p, cu=cf.CU):
    """Asymptotic correction: p(A) = p_L + cu ln(1 - 1/A^2)."""
    return p - cu * np.log(1.0 - 1.0 / A**2)


print("Running production FE (nu=0.49, n_elem=400, X_out=20000)...")
E49, K49 = set_material(0.49)
t0 = time.time()
res_full, x_full, Xn_full = cf.solve_fe(
    n_elem=400, X_out=20000.0, targets=targets_full, verbose=True)
curve_fe = np.array(res_full)
dt_full = time.time() - t0
print(f"Production FE elapsed {dt_full:.1f} s")

# extrapolate from A=10, 15, 20
As_ext = np.array([10.0, 15.0, 20.0])
ps_ext = np.array([curve_fe[np.isclose(curve_fe[:, 0], A)][0, 1] for A in As_ext])
pL_est = p_limit_extrap(As_ext, ps_ext)
p_limit_fe49 = float(np.mean(pL_est))

# ---------------------------------------------------------------------------
# 3. Mesh convergence (nu=0.49)
# ---------------------------------------------------------------------------
print("\nMesh convergence...")
targets_conv = [1.0, 1.1, 1.5, 2.0, 5.0, 10.0, 20.0]
mesh_conv = {}
for n in [100, 200, 400]:
    set_material(0.49)
    res_c, _, _ = cf.solve_fe(n_elem=n, X_out=20000.0,
                              targets=targets_conv, verbose=False)
    d = {str(A): float(p) for A, p in res_c}
    mesh_conv[str(n)] = d
    print(f"  n_elem={n:4d}: " +
          ", ".join(f"A={A}: {d[str(A)]:.4f}" for A in [2.0, 5.0, 10.0, 20.0]))

# ---------------------------------------------------------------------------
# 4. Outer-boundary convergence (n_elem=200, nu=0.49, A=10)
# ---------------------------------------------------------------------------
print("\nOuter boundary / domain convergence...")
domain_conv = {}
for Xout in [5000.0, 20000.0, 80000.0]:
    set_material(0.49)
    res_d, _, _ = cf.solve_fe(n_elem=200, X_out=Xout,
                              targets=[1.0, 1.1, 1.5, 2.0, 5.0, 10.0],
                              verbose=False)
    p10 = float(dict(res_d)[10.0])
    domain_conv[str(int(Xout))] = p10
    print(f"  X_out={Xout:8.0f} (R_out/a0): p(A=10)={p10:.4f} kPa")

# ---------------------------------------------------------------------------
# 5. Poisson-ratio sensitivity (n_elem=400): approach to incompressible limit
# ---------------------------------------------------------------------------
print("\nPoisson-ratio sensitivity...")
nu_sens = {}
for nu in [0.49, 0.499, 0.4999]:
    set_material(nu)
    res_n, _, _ = cf.solve_fe(n_elem=400, X_out=20000.0,
                              targets=[1.0, 1.1, 2.0, 5.0, 10.0],
                              verbose=False)
    d = {str(A): float(p) for A, p in res_n}
    nu_sens[str(nu)] = {"E_kPa": 2.0 * cf.G * (1.0 + nu),
                        "K_kPa": 2.0 * cf.G * (1.0 + nu) / (3.0 * (1.0 - 2.0 * nu)),
                        "p_at_A": d}
    print(f"  nu={nu}: p(A=2)={d['2.0']:.4f}, p(A=10)={d['10.0']:.4f}")

# ---------------------------------------------------------------------------
# 6. Plot pressure-radius response and convergence to limit
# ---------------------------------------------------------------------------
set_material(0.49)
fig, axes = plt.subplots(1, 2, figsize=(11.0, 4.4))

ax = axes[0]
ax.plot(curve_fe[:, 0], curve_fe[:, 1], 'o-', ms=3, lw=1.4,
        color='tab:blue', label=r'FE, $\nu=0.49$ (P2, 400 el.)')
ax.plot(A_plot, p_exact_curve, '-', lw=1.2, color='tab:orange',
        label=r'Exact incompressible, $\nu=0.5$')
ax.axhline(p_limit_incomp, color='tab:orange', ls='--', lw=1.0,
           label=f'Exact limit = {p_limit_incomp:.2f} kPa')
ax.axhline(p_limit_fe49, color='tab:blue', ls=':', lw=1.2,
           label=f'FE $\\nu=0.49$ extrap. = {p_limit_fe49:.2f} kPa')
ax.axvline(2.0, color='0.7', lw=0.8)
ax.text(2.05, 260, 'a/a$_0$ = 2', color='0.4', fontsize=8, rotation=90)
ax.set_xlabel(r'Cavity radius ratio $a/a_0$')
ax.set_ylabel('Cavity pressure $p$ (kPa)')
ax.set_title('Cylindrical cavity expansion: pressure response')
ax.grid(alpha=0.3)
ax.legend(fontsize=7.5, loc='lower right')

ax = axes[1]
mask = curve_fe[:, 0] >= 1.5
invA2 = 1.0 / curve_fe[mask, 0]**2
p_fe = curve_fe[mask, 1]
ax.plot(invA2, p_fe, 'o-', ms=3, lw=1.3, color='tab:blue',
        label=r'FE, $\nu=0.49$')
ax.plot(invA2[-3:], p_fe[-3:], 's', ms=5, color='tab:red',
        label='Extrapolation points')
# draw asymptote through last point with slope -cu
xs = np.linspace(0.0, 0.02, 50)
ax.plot(xs, p_limit_fe49 - cf.CU * xs, '--', color='tab:blue', lw=1.0,
        label=f'Asymptote $p_L - c_u/a^2$: {p_limit_fe49:.2f} kPa')
ax.axhline(p_limit_incomp, color='tab:orange', ls='--', lw=1.0,
           label=f'Exact incompressible limit: {p_limit_incomp:.2f} kPa')
ax.set_xlim(0.0, 0.06)
ax.set_xlabel(r'$1/(a/a_0)^2$')
ax.set_ylabel('Cavity pressure $p$ (kPa)')
ax.set_title('Convergence to limit pressure (large strain)')
ax.grid(alpha=0.3)
ax.legend(fontsize=7.5, loc='lower left')
fig.tight_layout()
fig.savefig(OUT / "pressure_radius.png", dpi=200)

# ---------------------------------------------------------------------------
# 7. Save JSON summary
# ---------------------------------------------------------------------------
summary = {
    "parameters": {
        "a0_m": cf.A0,
        "cu_kPa": cf.CU,
        "G_kPa": cf.G,
        "nu_FE": 0.49,
        "E_FE_kPa": E49,
        "K_FE_kPa": K49,
        "sigma0_kPa": cf.SIG0,
        "Rout_over_a0": 20000.0,
        "n_elem_production": 400,
    },
    "exact_incompressible": {
        "p_limit_kPa": float(p_limit_incomp),
        "classical_leading_order_kPa": float(cf.SIG0 + cf.CU * (1.0 + np.log(cf.G / cf.CU))),
        "curve": [[float(A), float(p)] for A, p in zip(A_plot, p_exact_curve)],
    },
    "fe_nu_0p49": {
        "n_elem": 400,
        "X_out": 20000.0,
        "elapsed_s": dt_full,
        "curve": [[float(A), float(p)] for A, p in curve_fe],
        "p_limit_extrapolated_kPa": p_limit_fe49,
        "extrapolation_pL_at_A": {
            str(A): float(v) for A, v in zip(As_ext, pL_est)
        },
        "p_limit_method": "p(A) - cu*ln(1 - 1/A^2), averaged over A=10,15,20",
    },
    "mesh_convergence_nu_0p49": mesh_conv,
    "domain_convergence_A10_kPa": domain_conv,
    "nu_sensitivity_n400": nu_sens,
    "adopted_p_limit_kPa": 480.3,
}
with open(OUT / "fe_results.json", "w") as f:
    json.dump(summary, f, indent=2)

print("\n================ SUMMARY ================")
print(f"Exact incompressible limit p_L = {p_limit_incomp:.4f} kPa")
print(f"Classical cu*(1+ln(G/cu))+sigma0 = "
      f"{cf.SIG0 + cf.CU*(1+np.log(cf.G/cf.CU)):.4f} kPa")
print(f"FE nu=0.49 extrapolated p_L  = {p_limit_fe49:.4f} kPa")
print(f"Mesh n=100/200/400 p(A=10): "
      f"{mesh_conv['100']['10.0']:.4f} / {mesh_conv['200']['10.0']:.4f} / "
      f"{mesh_conv['400']['10.0']:.4f}")
print("Saved fe_results.json and pressure_radius.png")
