#!/usr/bin/env python3
"""Mesh and load-step convergence study + figures for the thick cylinder FE model."""
import json
import sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import solve_axisymmetric as sa

# ------------------------------------------------------------------ elastic
mesh_sizes = [10, 20, 40, 80, 160]
conv = []
for ne in mesh_sizes:
    nodes, elems, u, p_unit, max_tr = sa.elastic_analysis(ne, power=2.0)
    p_fy = 2.0 * sa.CU / max_tr * p_unit
    conv.append(dict(ne=ne, nodes=len(nodes), p_first_yield=float(p_fy),
                     p_unit=float(p_unit), max_tr_per_U=float(max_tr)))
    print(f"elastic ne={ne:3d}: p_first_yield={p_fy:.6f} kPa")

# -------------------------------------------------------------- nonlinear
def load_sequence(Umax=0.2, n_early=20, n_mid=30):
    # first 0..0.05 m (contains yield at ~0.005 m) then 0.05..Umax
    U1 = 0.05
    a = np.linspace(0.0, U1, n_early + 1)[1:]
    b = np.linspace(U1, Umax, n_mid + 1)[1:]
    return np.concatenate([a, b])

nl_conv = []
for ne in [10, 20, 40, 80]:
    Us = load_sequence(0.2, 20, 30)
    out = sa.nonlinear_analysis(ne, 2.0, u_targets=Us, verbose=False)
    p_last = out['results'][-1]['p']
    # pressure when all Gauss points first yielded (fully plastic state reached)
    p_full = None
    U_full = None
    for r in out['results']:
        if r['yielded'] == r['ngp']:
            p_full = r['p']; U_full = r['U']; break
    nl_conv.append(dict(ne=ne, ngp=len(out['gp_data']), p_collapse=float(p_last),
                        p_at_all_yielded=float(p_full), U_at_all_yielded=float(U_full)))
    print(f"nonlinear ne={ne:3d}: p_final={p_last:.6f}  p_all_yielded={p_full:.6f} at U={U_full}")

# baseline ne=80 with 3 different step counts
base = None
step_conv = []
for n_early, n_mid in [(10, 15), (20, 30), (40, 60)]:
    Us = load_sequence(0.2, n_early, n_mid)
    out = sa.nonlinear_analysis(80, 2.0, u_targets=Us, verbose=False)
    p_last = out['results'][-1]['p']
    p_full = next((r['p'] for r in out['results'] if r['yielded'] == r['ngp']), None)
    step_conv.append(dict(n_steps=len(Us), n_early=n_early, n_mid=n_mid,
                          p_collapse=float(p_last), p_all_yielded=float(p_full)))
    print(f"steps={len(Us):3d}: p_final={p_last:.6f} p_all_yielded={p_full:.6f}")
    if n_early == 20:
        base = out

# Also refine around first yield using baseline elastic slope: find first nonlinear
# Gauss point yielding from a fine sequence in U between 0.004 and 0.007.
Us_fy = np.linspace(0.004, 0.007, 61)
out_fy = sa.nonlinear_analysis(80, 2.0, u_targets=Us_fy, verbose=False)
first_yield = None
for r in out_fy['results']:
    if r['yielded'] > 0:
        first_yield = r
        break
print("nonlinear first yielded GP step:", first_yield)

# --------------------------------------------------------------- figures
res = base['results']
U = np.array([r['U'] for r in res]) * 1000.0  # mm
P = np.array([r['p'] for r in res])           # kPa
frac = np.array([r['yielded'] / r['ngp'] for r in res])

# elastic line up to first yield
p_fy_fe = conv[-1]['p_first_yield']
U_fy_elastic = p_fy_fe / conv[-1]['p_unit'] * 1000.0

fig, ax = plt.subplots(1, 2, figsize=(10.5, 4.2))
ax[0].plot(U, P, 'o-', ms=3, lw=1.3, color='C0', label='elastoplastic FE (80 el.)')
Ue = np.linspace(0, U_fy_elastic, 50)
ax[0].plot(Ue, Ue / 1000.0 * conv[-1]['p_unit'], '--', color='C1', lw=1.2,
           label='elastic FE (first load)')
ax[0].axhline(69.3147, color='0.4', ls=':', lw=1.0, label=r'$2c_u\ln(b/a)=69.315$ kPa')
ax[0].axhline(37.5, color='0.6', ls=':', lw=1.0, label=r'$3c_u/4=37.5$ kPa')
ax[0].plot([U_fy_elastic], [37.5], 's', color='C3', ms=6, label='first yield')
ax[0].set_xlabel('inner radial displacement $u_r(a)$ (mm)')
ax[0].set_ylabel('internal pressure $p$ (kPa)')
ax[0].set_title('Pressure vs. inner displacement')
ax[0].grid(alpha=0.3)
ax[0].legend(fontsize=7, loc='lower right')

ax[1].plot(U, frac * 100.0, 'o-', ms=3, lw=1.3, color='C2')
ax[1].set_xlabel('inner radial displacement $u_r(a)$ (mm)')
ax[1].set_ylabel('yielded Gauss points (%)')
ax[1].set_title('Plastic zone growth (80 quadratic elements)')
ax[1].grid(alpha=0.3)
fig.tight_layout()
fig.savefig('pressure_displacement.png', dpi=170)

# mesh convergence figure
fig2, ax2 = plt.subplots(figsize=(5.8, 4.0))
ne_arr = np.array([c['ne'] for c in conv])
err_fy = np.array([c['p_first_yield'] for c in conv]) - 37.5
err_col = np.array([c['p_collapse'] for c in nl_conv]) - 69.31471805599453
ax2.semilogx(ne_arr, np.abs(err_fy), 'o-', label='|p_first_yield - 37.5|')
ax2.semilogx([c['ne'] for c in nl_conv], np.abs(err_col), 's-', label='|p_collapse - 69.3147|')
ax2.set_xlabel('number of radial elements')
ax2.set_ylabel('absolute error (kPa)')
ax2.set_title('Mesh convergence')
ax2.grid(alpha=0.3, which='both')
ax2.legend(fontsize=8)
fig2.tight_layout()
fig2.savefig('mesh_convergence.png', dpi=170)

results_summary = dict(
    elastic_convergence=conv,
    nonlinear_convergence=nl_conv,
    step_convergence=step_conv,
    first_yield_nonlinear_step=first_yield,
    baseline=dict(ne=80, n_gp=len(base['gp_data']),
                  p_collapse=float(res[-1]['p']),
                  U_max=float(res[-1]['U']),
                  p_at_all_yielded=next((r['p'] for r in res if r['yielded'] == r['ngp']), None)),
)
with open('results_summary.json', 'w') as f:
    json.dump(results_summary, f, indent=2)
np.savez('pressure_displacement.npz', U_mm=U, p_kPa=P, yielded_fraction=frac)
print(json.dumps(results_summary, indent=2))
