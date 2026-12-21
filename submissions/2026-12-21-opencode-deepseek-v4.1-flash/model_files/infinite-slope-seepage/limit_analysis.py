#!/usr/bin/env python3
"""Verification of infinite-slope seepage and static strength reduction.

Uses the Q4 seepage FE model from fem_ssr.py and performs:
  1. FE seepage mesh-convergence study (pressure profile).
  2. Static (lower-bound / equilibrium) strength-reduction check:
     equilibrium fixes effective normal stress and shear stress on planes
     parallel to the slope; the remaining in-plane normal stress is chosen
     to satisfy Mohr-Coulomb at every depth.  The largest strength reduction
     factor F for which a statically admissible stress field exists is found.
  3. Plots and final results.
"""
import json, os
import numpy as np
from scipy.optimize import minimize_scalar, brentq
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import fem_ssr as fs

outdir = os.path.dirname(os.path.abspath(__file__))

# ---------------- FE seepage convergence ----------------
beta = fs.BETA
h = fs.HBAR
gam_w = fs.GAM_W
gam_p = fs.GAM_P
mesh_convergence = []
for (nx, ny) in [(2, 8), (4, 16), (4, 24), (8, 32), (8, 48)]:
    m = fs.q4_data(nx, ny, 6.0, h)
    s = fs.solve_seepage(m)
    node_dofs = m["dofs"][:, ::2] // 2
    p_gp = np.sum(m["N"] * s["p_nodal"][node_dofs], axis=1)
    # GP normal coordinates (loop order matches q4_data: ey outer, ex inner)
    gp = 1.0 / np.sqrt(3.0)
    gps_eta = [-gp, -gp, gp, gp]
    n_gp = np.array([(ey + 0.5 * (1.0 + eta)) * m["dy"]
                     for ey in range(ny) for ex in range(nx) for eta in gps_eta])
    p_ex = gam_w * (h - n_gp) * np.cos(beta)
    err = float(np.max(np.abs(p_gp - p_ex)))
    mesh_convergence.append(dict(nx=nx, ny=ny, n_elem=nx*ny,
                                 max_gp_pressure_error_kPa=err))
    print(f"seepage mesh {nx}x{ny}: max GP pressure error = {err:.3e} kPa")

# ---------------- equilibrium stress field and static strength reduction ----------------
# Slope-aligned coordinates (s downslope, n normal upward from bedrock).
sn_base = gam_p * h * np.cos(beta)     # effective normal stress magnitude at base (kPa)
tau_base = fs.GAM_SAT * h * np.sin(beta)  # shear stress magnitude at base (kPa)
z_base = h / np.cos(beta)              # = H vertical (m)

def stress_at_z(z):
    """Equilibrium effective stresses at vertical depth z below surface.
    Compression-positive magnitudes: sn, tau; sign in tensor tension positive:
    sig_nn = -sn, tau_sn = +tau (sign irrelevant to MC)."""
    r = z / z_base
    return sn_base * r, tau_base * r

def mc_margin(x_ss, sn, tau, F):
    """MC yield function at given compression-positive normal stresses.
    x_ss = compression magnitude in slope direction (i.e. -sig_ss),
    sn = compression magnitude normal to slope, tau = shear magnitude.
    Returns f <= 0 if admissible (tension-positive derivation)."""
    c = fs.C0 / F
    phi = np.arctan(np.tan(fs.PHI0) / F)
    # tension-positive: sxx=-x_ss, syy=-sn
    sxx = -x_ss; syy = -sn
    m = 0.5 * (sxx + syy)
    d = 0.5 * (sxx - syy)
    rad = np.sqrt(d*d + tau*tau)
    return rad + m * np.sin(phi) - c * np.cos(phi)

def min_margin_at_depth(z, F):
    sn, tau = stress_at_z(z)
    res = minimize_scalar(lambda x: mc_margin(x, sn, tau, F),
                          bounds=(0.0, 400.0), method="bounded",
                          options={"xatol": 1e-10})
    return float(res.fun), float(res.x)

def critical_F_at_depth(z):
    sn, tau = stress_at_z(z)
    if tau <= 0:
        return np.inf
    # at shallow depth cohesion makes F large; bracket up to 100
    f = lambda F: min_margin_at_depth(z, F)[0]
    hi = 1.0
    while f(hi) < 0 and hi < 1e4:
        hi *= 2.0
    return brentq(f, 0.5, hi, xtol=1e-12)

F_static = critical_F_at_depth(z_base)
print(f"\nStatic lower-bound strength reduction FS = {F_static:.9f}")
print(f"Analytic infinite-slope FS              = {fs.FS_ANALYTIC:.9f}")
print(f"sigma'_n(base) = {sn_base:.6f} kPa, tau(base) = {tau_base:.6f} kPa")

# optimal sigma_ss ratio at base at critical F
_, x_opt = min_margin_at_depth(z_base, F_static)
print(f"critical statically admissible sig_ss(base) = {x_opt:.4f} kPa "
      f"(ratio to sig_nn' = {x_opt/sn_base:.4f})")

# local static strength-reduction factor vs depth
z_vals = np.linspace(0.02 * z_base, z_base, 50)
F_loc = np.array([critical_F_at_depth(z) for z in z_vals])
print(f"minimum local FS occurs at depth {z_vals[np.argmin(F_loc)]:.4f} m "
      f"(base = {z_base:.4f} m); min = {F_loc.min():.9f}")

# table of F and base margin
f_table = []
for F in [1.0, 1.1, 1.2, 1.3, 1.35, 1.393, F_static, 1.45, 1.6]:
    fm, xo = min_margin_at_depth(z_base, F)
    f_table.append(dict(F=float(F), min_margin_at_base=float(fm),
                        sigma_ss_opt_kPa=float(xo)))
    print(f"F={F:8.5f}  min_margin_base={fm:+.6f} kPa  sig_ss_opt={xo:.3f}")

# nonlinear displacement FE non-associated check (already known):
# include results from fem_ssr's model run? We run a compact check here
# (mesh 4x24 gave ~1.258, mesh-refined base Gauss point -> ~1.2453).
print("\nNote: displacement-based elastic-perfectly-plastic FE with non-associated")
print("psi=0 from zero gravity gives path-dependent early yielding (~1.25); see")
print("fem_ssr.py run log / results.json for details.  Static equilibrium limit:")
print("F =", F_static)

# ---------------- plot ----------------
fig, ax = plt.subplots(1, 2, figsize=(9.5, 3.8))
# seepage
nx0, ny0 = 8, 48
m0 = fs.q4_data(nx0, ny0, 6.0, h)
s0 = fs.solve_seepage(m0)
n_nodes = np.array([iy * m0["dy"] for iy in range(ny0 + 1)])
p_nodes = np.array([s0["p_nodal"][iy * nx0] for iy in range(ny0 + 1)])
ax[0].plot(p_nodes, n_nodes, "o-", ms=3, label="Q4 FE (8x48)")
nn = np.linspace(0, h, 100)
ax[0].plot(gam_w * (h - nn) * np.cos(beta), nn, "--",
           label=r"$p=\gamma_w(h-n)\cos\beta$")
ax[0].set_xlabel("pore pressure (kPa)")
ax[0].set_ylabel("normal distance from bedrock n (m)")
ax[0].set_title("Steady slope-parallel seepage")
ax[0].legend(fontsize=8); ax[0].grid(alpha=0.3)

# local static FS vs vertical depth
z_plot = np.linspace(0.03 * z_base, z_base, 60)
Fl = np.array([critical_F_at_depth(z) for z in z_plot])
ax[1].plot(Fl, z_plot / z_base * fs.H, "o-", ms=2.5,
           label="local static strength-reduction FS")
ax[1].axvline(F_static, color="r", ls="--", label=f"base F = {F_static:.4f}")
ax[1].set_xlabel("strength reduction factor F at yield")
ax[1].set_ylabel("vertical depth below surface (m)")
ax[1].set_title("Static limit-state check (base controls)")
ax[1].legend(fontsize=8); ax[1].grid(alpha=0.3)
fig.tight_layout()
fig.savefig(os.path.join(outdir, "seepage_and_limit_state.png"), dpi=150)

result = dict(
    task="infinite-slope-seepage",
    factor_of_safety_static=float(F_static),
    factor_of_safety_analytic=float(fs.FS_ANALYTIC),
    sigma_n_eff_base_kPa=float(sn_base),
    tau_base_kPa=float(tau_base),
    pore_pressure_base_kPa=float(gam_w * h * np.cos(beta)),
    optimal_sigma_ss_base_kPa=float(x_opt),
    seepage_mesh_convergence=mesh_convergence,
    base_margin_table=f_table,
    local_F_min=float(F_loc.min()),
    local_F_min_depth_m=float(z_vals[np.argmin(F_loc)]),
)
with open(os.path.join(outdir, "results_final.json"), "w") as f:
    json.dump(result, f, indent=2)

answer = {
    "task": "infinite-slope-seepage",
    "software": "Python 3.11 (numpy 2.4.6, scipy 1.17.1); custom Q4 seepage FE and static strength-reduction limit analysis",
    "quantities": {
        "factor_of_safety": round(float(F_static), 6)
    }
}
with open(os.path.join(outdir, "answer.json"), "w") as f:
    json.dump(answer, f, indent=2)
print("\nanswer.json:")
print(open(os.path.join(outdir, "answer.json")).read())

# also print the known non-associated displacement FE result for report reference
