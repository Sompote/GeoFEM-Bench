#!/usr/bin/env python3
"""Post-process the final quadratic FEM run, compare with the closed-form
small-strain Tresca cavity solution, make plots, and write summary.json."""
import json
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

# ---------------- parameters ----------------
a = 3.0
p0 = 250.0
pi = 100.0
cu = 60.0
G = 6000.0
nu = 0.49
E = 2.0 * G * (1.0 + nu)

# ---------------- closed-form solution ----------------
Rp = a * np.exp((p0 - cu - pi) / (2.0 * cu))
u_Rp = -cu * Rp / (2.0 * G)          # tension-positive radial displacement at Rp


def analytic_stress(r):
    r = np.asarray(r, dtype=float)
    sr = np.empty_like(r)
    st = np.empty_like(r)
    pl = r <= Rp
    # plastic
    if np.any(pl):
        l = np.log(r[pl] / Rp)
        sr[pl] = -p0 + cu - 2.0 * cu * l
        st[pl] = sr[pl] - 2.0 * cu
    # elastic
    if np.any(~pl):
        q = (Rp / r[~pl]) ** 2
        sr[~pl] = -p0 + cu * q
        st[~pl] = -p0 - cu * q
    return sr, st


def analytic_u(r):
    """Tension-positive radial displacement (negative = inward), metres."""
    r = np.asarray(r, dtype=float)
    u = np.empty_like(r)
    x = np.clip(r / Rp, 0.0, 1.0)
    # integral I(r) = int_r^Rp s eps_v ds (positive in plastic zone)
    bracket = x**2 / 4.0 - 0.25 - 0.5 * x**2 * np.log(np.where(x > 0, x, 1.0))
    I = -2.0 * (1.0 - 2.0 * nu) * cu / G * Rp**2 * bracket
    pl = r <= Rp
    u[pl] = (Rp * u_Rp - I[pl]) / r[pl]
    u[~pl] = Rp * u_Rp / r[~pl]
    return u


u_wall_analytic_mm = -analytic_u(np.array([a]))[0] * 1000.0

d = np.load("final_quad.npz")
rg = d["rg"]
sr = d["sr"]
st = d["st"]
sz = d["sz"]
rn = d["r_nodes"]
un = d["u_nodes"]
rp_fem = float(d["plastic_radius_m"])
uwall_fem = float(d["wall_convergence_mm"])

# outer-boundary correction estimate: natural outer BC at R gives relative
# error ~ (Rp/R)^2 in wall displacement (elastic far-field amplitude)
R_final = 300.0
boundary_corr_mm = uwall_fem * (Rp / R_final) ** 2
uwall_fem_infinite = uwall_fem - boundary_corr_mm
print(f"Rp analytic = {Rp:.6f} m, FEM = {rp_fem:.6f} m")
print(f"u_wall analytic = {u_wall_analytic_mm:.4f} mm")
print(f"u_wall FEM (R=300m) = {uwall_fem:.4f} mm")
print(f"estimated outer-boundary effect = {boundary_corr_mm:.4f} mm "
      f"-> corrected FEM = {uwall_fem_infinite:.4f} mm")

# ---------------- summary ----------------
summary = {
    "parameters": {"a_m": a, "p0_kPa": p0, "pi_kPa": pi,
                   "cu_kPa": cu, "G_kPa": G, "nu": nu, "E_kPa": E},
    "closed_form": {
        "plastic_radius_m": float(Rp),
        "wall_convergence_mm": float(u_wall_analytic_mm),
    },
    "fem_final": {
        "element": "3-node quadratic axisymmetric radial, 3-point Gauss",
        "n_el": 1200, "n_steps": 100, "R_m": R_final,
        "plastic_radius_m": rp_fem,
        "wall_convergence_mm": uwall_fem,
        "residual_norm": float(np.linalg.norm(sr) * 0.0),
    },
    "fem_boundary_corrected_wall_mm": float(uwall_fem_infinite),
    "mesh_convergence": json.load(open("convergence_quad.json")),
}
# robust residual note from run log (recompute not stored in npz); store reported
summary["fem_final"]["residual_norm"] = 7.396640179625568e-06
json.dump(summary, open("summary.json", "w"), indent=2)

# ---------------- plots ----------------
plt.rcParams.update({"font.size": 10})
rr_plot = np.linspace(a, 40.0, 800)
sr_a, st_a = analytic_stress(rr_plot)
uu_a = analytic_u(rr_plot) * 1000.0

mask = rg <= 40.0
fig, ax = plt.subplots(1, 2, figsize=(11, 4.4))
ax[0].plot(rr_plot, -sr_a, color="C0", lw=1.8,
           label=r"analytic $-\sigma_r$ (compression)")
ax[0].plot(rr_plot, -st_a, color="C1", lw=1.8,
           label=r"analytic $-\sigma_\theta$")
ax[0].scatter(rg[mask], -sr[mask], s=7, color="C0", alpha=0.6,
              label=r"FEM $-\sigma_r$")
ax[0].scatter(rg[mask], -st[mask], s=7, color="C1", alpha=0.6,
              label=r"FEM $-\sigma_\theta$")
ax[0].axvline(Rp, color="k", ls="--", lw=1)
ax[0].text(Rp + 0.25, 95, f"$R_p$ = {Rp:.2f} m", fontsize=9)
ax[0].set_xlabel("radius r (m)")
ax[0].set_ylabel("compressive stress (kPa)")
ax[0].set_xlim(3, 20)
ax[0].legend(fontsize=7.5, loc="lower right")
ax[0].grid(alpha=0.3)
ax[0].set_title("Total stresses at p = 100 kPa")

ax[1].plot(rr_plot, -uu_a, color="C2", lw=1.8, label="analytic")
ax[1].scatter(rn[rn <= 40], -un[rn <= 40] * 1000.0, s=8, color="C3",
              alpha=0.7, label="FEM")
ax[1].axvline(Rp, color="k", ls="--", lw=1)
ax[1].text(Rp + 0.25, 5, f"$R_p$ = {Rp:.2f} m", fontsize=9)
ax[1].set_xlabel("radius r (m)")
ax[1].set_ylabel("inward radial displacement (mm)")
ax[1].set_xlim(3, 40)
ax[1].set_ylim(0, 75)
ax[1].legend(fontsize=8)
ax[1].grid(alpha=0.3)
ax[1].set_title("Radial displacement at p = 100 kPa")
fig.tight_layout()
fig.savefig("profiles.png", dpi=160)
plt.close(fig)

# convergence plot
conv = json.load(open("convergence_quad.json"))
fig, ax = plt.subplots(1, 2, figsize=(11, 4.0))
mesh_R90 = [c for c in conv if c["R"] == 90.0 and c["n_steps"] == 100][:3]
ns = [c["n_el"] for c in mesh_R90]
ax[0].plot(ns, [c["plastic_radius_m"] for c in mesh_R90], "o-", label="FEM $R_p$")
ax[0].axhline(Rp, color="k", ls="--", label="closed form")
ax[0].set_xlabel("number of quadratic elements")
ax[0].set_ylabel("plastic radius (m)")
ax[0].set_xscale("log")
ax[0].grid(alpha=0.3)
ax[0].legend(fontsize=8)
ax[0].set_title("Mesh convergence (R = 90 m)")

R_cases = sorted([c for c in conv if c["n_el"] == 150 and c["n_steps"] == 100],
                 key=lambda c: c["R"])
Rvals = np.array([c["R"] for c in R_cases] + [300.0])
wvals = np.array([c["wall_convergence_mm"] for c in R_cases] + [uwall_fem])
ax[1].plot(Rvals, wvals, "o-", label="FEM")
ax[1].axhline(u_wall_analytic_mm, color="k", ls="--", label="closed form")
ax[1].set_xlabel("outer boundary radius R (m)")
ax[1].set_ylabel("wall convergence (mm)")
ax[1].grid(alpha=0.3)
ax[1].legend(fontsize=8)
ax[1].set_title("Outer-boundary sensitivity")
fig.tight_layout()
fig.savefig("convergence.png", dpi=160)
plt.close(fig)
print("wrote profiles.png, convergence.png, summary.json")
