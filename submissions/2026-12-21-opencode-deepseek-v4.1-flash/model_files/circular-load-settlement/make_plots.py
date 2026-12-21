#!/usr/bin/env python3
"""Generate convergence/profile plots and results.json for the circular load."""
import json
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.special import ellipe, ellipk
from axisymmetric_fem import solve_axisymmetric

E = 20000.0  # kPa
nu = 0.3
q = 100.0    # kPa
a = 1.0      # m

# ----------------------------------------------------------------------
# Convergence data computed with the axisymmetric Q4 code
# (near-field uniform spacing h = 1/80 m in [0,2] m; 400 geometric
#  elements from 2 m to R, both horizontally and vertically)
# ----------------------------------------------------------------------
domain = [
    # R=D [m], nf, ng, centre [mm], edge [mm]
    (250.0,  80, 400, 9.074329, 5.766936),
    (500.0,  80, 400, 9.087261, 5.779868),
    (1000.0, 80, 400, 9.093715, 5.786322),
    (2000.0, 80, 400, 9.096928, 5.789536),
]
# Far-field mesh grading convergence at R=D=500 m, nf=80
grading = [
    (100, 9.091540, 5.784177),
    (200, 9.093324, 5.785937),
    (300, 9.093618, 5.786226),
    (400, 9.093715, 5.786322),
]
# Near-field mesh convergence at R=D=2000 m, ng=200
nearfield = [
    (80,  9.096464, 5.789078),
    (160, 9.096177, 5.789247),
]

# Linear extrapolation in 1/R using the three largest domains
Rs = np.array([r[0] for r in domain[-3:]])
wc = np.array([r[3] for r in domain[-3:]])
we = np.array([r[4] for r in domain[-3:]])
A = np.vstack([np.ones_like(Rs), 1.0 / Rs]).T
coef_c, *_ = np.linalg.lstsq(A, wc, rcond=None)
coef_e, *_ = np.linalg.lstsq(A, we, rcond=None)
wc_inf = coef_c[0]
we_inf = coef_e[0]
print("extrapolated centre, edge [mm]:", wc_inf, we_inf)

# ----------------------------------------------------------------------
# Surface settlement profile: final FE run R=D=2000 m, nf=80, ng=400
# ----------------------------------------------------------------------
res = solve_axisymmetric(R=2000.0, D=2000.0, nr_fine=80, nz_fine=80,
                         nr_geom=400, nz_geom=400)

nr = len(res["r"]) - 1
top_nodes = np.arange(nr + 1)  # j=0 -> node ids 0..nr
r_top = res["r"]
w_top = res["u"][2 * top_nodes + 1] * 1000.0  # mm

r_plot = np.linspace(0.0, 4.0, 801)


def w_exact(r):
    r = np.asarray(r, dtype=float)
    out = np.empty_like(r)
    inside = r <= a
    m_in = (r[inside] / a) ** 2
    out[inside] = 4.0 * (1 - nu**2) * q / (np.pi * E) * a * ellipe(m_in)
    outside = ~inside
    m_out = (a / r[outside]) ** 2
    out[outside] = (4.0 * (1 - nu**2) * q / (np.pi * E) * r[outside] *
                    (ellipe(m_out) - (1 - m_out) * ellipk(m_out)))
    return out * 1000.0  # mm


# ----------------------------------------------------------------------
# Plot 1: convergence
# ----------------------------------------------------------------------
fig, axes = plt.subplots(1, 2, figsize=(9, 3.6))
for ax, vals, label, lim in [
    (axes[0], wc, "centre", wc_inf),
    (axes[1], we, "edge (r = 1 m)", we_inf),
]:
    invR = 1.0 / Rs
    ax.plot(invR * 1000, vals, "o-", color="C0", label="Q4 FEM")
    xx = np.linspace(0, invR[0] * 1.1, 100)
    ax.plot(xx * 1000, coef_c[0] + coef_c[1] * xx if label == "centre"
            else coef_e[0] + coef_e[1] * xx, "--", color="C1",
            label="linear fit in 1/R")
    ax.plot([0], [lim], "s", color="C2", ms=7, label=f"extrapolated = {lim:.4f} mm")
    ax.set_xlabel("1000 / R  [1/m]")
    ax.set_ylabel(f"settlement {label} [mm]")
    ax.set_title(label)
    ax.grid(True, alpha=0.3)
    ax.legend(fontsize=8)
fig.tight_layout()
fig.savefig("convergence.png", dpi=150)
plt.close(fig)

# ----------------------------------------------------------------------
# Plot 2: surface settlement profile
# ----------------------------------------------------------------------
fig, ax = plt.subplots(figsize=(7, 4.2))
mask = r_top <= 4.0
ax.plot(r_top[mask], w_top[mask], "o", ms=3, color="C0", label="FE (Q4, R=D=2000 m)")
ax.plot(r_plot, w_exact(r_plot), "-", color="C1", lw=1.5,
        label="Boussinesq elastic half-space (validation)")
ax.axvline(1.0, color="0.6", ls=":", lw=1)
ax.axvspan(0, 1, color="0.92", zorder=0)
ax.set_xlabel("radial coordinate r [m]")
ax.set_ylabel("surface settlement w [mm]")
ax.set_title("Surface settlement of flexible circular uniform load (q = 100 kPa)")
ax.grid(True, alpha=0.3)
ax.legend(fontsize=8)
fig.tight_layout()
fig.savefig("settlement_profile.png", dpi=150)
plt.close(fig)

# ----------------------------------------------------------------------
# Save results.json and update answer.json
# ----------------------------------------------------------------------
results = {
    "parameters": {"E_kPa": E, "nu": nu, "q_kPa": q, "radius_m": a},
    "domain_convergence_nf80_ng400": [
        {"R_D_m": d[0], "nf": d[1], "ng": d[2],
         "settlement_centre_mm": d[3], "settlement_edge_mm": d[4]}
        for d in domain
    ],
    "grading_convergence_R500": [
        {"ng": g[0], "settlement_centre_mm": g[1], "settlement_edge_mm": g[2]}
        for g in grading
    ],
    "nearfield_convergence_R2000_ng200": [
        {"nf": n[0], "settlement_centre_mm": n[1], "settlement_edge_mm": n[2]}
        for n in nearfield
    ],
    "extrapolated": {
        "settlement_centre_mm": round(float(wc_inf), 4),
        "settlement_edge_mm": round(float(we_inf), 4),
    },
}
with open("results.json", "w") as f:
    json.dump(results, f, indent=2)

answer = {
    "task": "circular-load-settlement",
    "software": "In-house axisymmetric Q4 finite-element code (Python 3.11, NumPy 2.4.6, SciPy 1.17.1)",
    "quantities": {
        "settlement_centre": round(float(wc_inf), 4),
        "settlement_edge": round(float(we_inf), 4),
    },
}
with open("answer.json", "w") as f:
    json.dump(answer, f, indent=2)
print(json.dumps(answer, indent=2))
print("Exact Boussinesq values [mm]:", w_exact(np.array([0.0, 1.0])))
