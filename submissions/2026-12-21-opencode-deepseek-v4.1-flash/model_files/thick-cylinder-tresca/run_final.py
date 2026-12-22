#!/usr/bin/env python3
"""Final baseline run (80 quadratic elements) with fine load steps and final plots."""
import json
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import solve_axisymmetric as sa

ne = 80
# Fine near first yield (~4.99 mm), coarser later
U1 = np.linspace(0.0, 0.008, 33)[1:]          # 0.25 mm steps to 8 mm
U2 = np.linspace(0.008, 0.04, 65)[1:]         # 0.5 mm steps to 40 mm
U3 = np.linspace(0.04, 0.05, 11)[1:]           # 1 mm steps to 50 mm
Us = np.concatenate([U1, U2, U3])
out = sa.nonlinear_analysis(ne, 2.0, u_targets=Us, verbose=False)
res = out['results']
U = np.array([r['U'] for r in res]) * 1000.0
P = np.array([r['p'] for r in res])
frac = np.array([r['yielded'] / r['ngp'] for r in res])

# elastic reference from a dedicated elastic solve
nodes, elems, u_el, p_unit, max_tr = sa.elastic_analysis(ne, 2.0)
p_fy = 2.0 * sa.CU / max_tr * p_unit
U_fy = p_fy / p_unit * 1000.0
p_col = res[-1]['p']
p_all = next(r['p'] for r in res if r['yielded'] == r['ngp'])
U_all = next(r['U'] for r in res if r['yielded'] == r['ngp'])

# find first nonlinear increment with any yielding and bracket first yield
first = next((i for i, r in enumerate(res) if r['yielded'] > 0), None)
print(f"p_first_yield (elastic FE, scaled to Tresca) = {p_fy:.6f} kPa at U={U_fy:.4f} mm")
print(f"p_collapse (plateau) = {p_col:.6f} kPa; all-yielded at U={U_all*1000:.2f} mm, p={p_all:.6f} kPa")
print("first nonlinear step with yield:", res[first] if first is not None else None)

fig, ax = plt.subplots(1, 2, figsize=(10.5, 4.2))
ax[0].plot(U, P, '-', lw=1.5, color='C0', label='elastoplastic FE (80 quadratic elements)')
# plot elastic stiffness line only in elastic range
Ue = np.linspace(0, U_fy, 100)
ax[0].plot(Ue, Ue / 1000.0 * p_unit, '--', color='C1', lw=1.2, label='elastic FE response')
ax[0].axhline(69.3147, color='0.4', ls=':', lw=1.0, label=r'$2c_u\ln(b/a)=69.315$ kPa')
ax[0].axhline(37.5, color='0.6', ls=':', lw=1.0, label=r'$3c_u/4=37.5$ kPa')
ax[0].plot([U_fy], [p_fy], 's', color='C3', ms=6, label=f'first yield ({p_fy:.2f} kPa)')
ax[0].plot([U_all * 1000], [p_col], '^', color='C2', ms=6, label='full plastic plateau')
ax[0].set_xlabel('inner radial displacement $u_r(a)$ (mm)')
ax[0].set_ylabel('internal pressure $p$ (kPa)')
ax[0].set_title('Pressure vs. inner displacement')
ax[0].grid(alpha=0.3)
ax[0].legend(fontsize=7, loc='lower right')

ax[1].plot(U, frac * 100.0, '-', lw=1.5, color='C2')
ax[1].set_xlabel('inner radial displacement $u_r(a)$ (mm)')
ax[1].set_ylabel('yielded Gauss points (%)')
ax[1].set_title('Plastic zone growth (80 quadratic elements)')
ax[1].grid(alpha=0.3)
fig.tight_layout()
fig.savefig('pressure_displacement.png', dpi=170)

summary = dict(
    ne=ne, n_gauss_points=len(out['gp_data']),
    p_first_yield_elastic_FE=float(p_fy),
    p_first_yield_U_mm=float(U_fy),
    p_collapse=float(p_col),
    p_at_all_yielded=float(p_all),
    U_all_yielded_mm=float(U_all * 1000.0),
    n_load_steps=len(Us),
    first_yielded_step=res[first] if first is not None else None,
)
with open('final_summary.json', 'w') as f:
    json.dump(summary, f, indent=2)
np.savez('pressure_displacement.npz', U_mm=U, p_kPa=P, yielded_fraction=frac,
         p_unit=p_unit, p_first_yield=p_fy)
print(json.dumps(summary, indent=2))
