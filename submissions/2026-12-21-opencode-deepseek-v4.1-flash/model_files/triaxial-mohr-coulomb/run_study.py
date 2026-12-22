#!/usr/bin/env python3
"""Convergence study and plots for the triaxial Mohr-Coulomb FE model."""
import json
import time
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from triaxial_fem import run_fem, q_exact, p_cell, M, k_coh, K, G, c, phi

outdir = "."
# ---------------------------------------------------------------------------
# 1) Mesh convergence (fixed 40 load steps)
# ---------------------------------------------------------------------------
mesh_cases = [(1, 1), (2, 4), (4, 8), (8, 16)]
mesh_results = {}
for nr, nz in mesh_cases:
    t0 = time.time()
    res = run_fem(nr, nz, nsteps=40, delta_strain_max=0.03)
    dt = time.time() - t0
    ne = nr * nz
    q = res["q_failure_gp"]
    mesh_results[f"{nr}x{nz}"] = {
        "nr": nr, "nz": nz, "elements": ne,
        "q_failure_gp_kPa": q,
        "q_failure_reaction_kPa": res["q_failure_reaction"],
        "abs_error_vs_analytic_kPa": abs(q - q_exact),
        "rel_error_vs_analytic": abs(q - q_exact) / q_exact,
        "wall_time_s": dt,
    }
    print(f"mesh {nr}x{nz} ({ne} elem): q_gp={q:.6f}, "
          f"q_react={res['q_failure_reaction']:.6f}, "
          f"err={q-q_exact:.2e} kPa, {dt:.2f}s")

# ---------------------------------------------------------------------------
# 2) Load-step convergence on 4x8 mesh
# ---------------------------------------------------------------------------
step_cases = [5, 10, 20, 40, 80]
step_results = {}
for ns in step_cases:
    res = run_fem(4, 8, nsteps=ns, delta_strain_max=0.03)
    q = res["q_failure_gp"]
    step_results[str(ns)] = {
        "nsteps": ns,
        "q_failure_gp_kPa": q,
        "abs_error_vs_analytic_kPa": abs(q - q_exact),
        "rel_error_vs_analytic": abs(q - q_exact) / q_exact,
    }
    print(f"nsteps {ns:3d} (4x8): q_gp={q:.6f}, err={q-q_exact:.2e} kPa")

# ---------------------------------------------------------------------------
# 3) Baseline response curve (4x8 mesh, 60 steps)
# ---------------------------------------------------------------------------
res0 = run_fem(4, 8, nsteps=60, delta_strain_max=0.03)
eps_ax = res0["hist_axial_strain"]
q_hist = res0["hist_q"]
q_react = res0["hist_reaction_q"]
np.savetxt("triaxial_response_4x8.csv",
           np.column_stack([eps_ax, q_hist, q_react]),
           delimiter=",", header="axial_strain_from_consolidation,q_gp_kPa,q_reaction_kPa",
           comments="")
# elastic slope and yield estimate from last elastic point before first q>=0.999*q_exact
iy = int(np.argmax(q_hist >= 0.999 * q_exact))
print(f"yield reached between step {max(iy-1,0)+1} and {iy+1}; "
      f"axial strain at yield ~ {eps_ax[iy]:.5f}")
print(f"baseline q_failure_gp={res0['q_failure_gp']:.6f}, "
      f"q_failure_reaction={res0['q_failure_reaction']:.6f}")

# ---------------------------------------------------------------------------
# 4) Plots
# ---------------------------------------------------------------------------
# Fig 1: stress-strain response for three meshes + analytic failure line
fig, axes = plt.subplots(1, 2, figsize=(10, 4.2))
ax = axes[0]
styles = {"1x1": "-", "2x4": "--", "4x8": ":"}
for key in ["1x1", "2x4", "4x8"]:
    nr, nz = [int(v) for v in key.split("x")]
    rr = run_fem(nr, nz, nsteps=60, delta_strain_max=0.03)
    ax.plot(rr["hist_axial_strain"] * 100.0, rr["hist_q"],
            linestyle=styles[key], linewidth=1.8, label=f"{key} mesh")
ax.axhline(q_exact, color="k", linewidth=1.0, linestyle="-.",
           label=f"analytic $q_f$ = {q_exact:.2f} kPa")
ax.set_xlabel("additional axial strain (%)")
ax.set_ylabel("deviator stress $q = \\sigma_1-\\sigma_3$ (kPa)")
ax.set_title("Drained triaxial compression response")
ax.grid(True, alpha=0.3)
ax.legend(fontsize=8)

# Zoom on the plastic plateau / final part
ax2 = axes[1]
for key in ["1x1", "2x4", "4x8"]:
    nr, nz = [int(v) for v in key.split("x")]
    rr = run_fem(nr, nz, nsteps=60, delta_strain_max=0.03)
    ax2.plot(rr["hist_axial_strain"] * 100.0, rr["hist_q"] - q_exact,
             linestyle=styles[key], linewidth=1.8, label=f"{key} mesh")
ax2.set_xlabel("additional axial strain (%)")
ax2.set_ylabel("$q - q_{\\mathrm{analytic}}$ (kPa)")
ax2.set_title("Deviation from closed-form MC failure")
ax2.set_yscale("symlog", linthresh=1e-6)
ax2.grid(True, alpha=0.3)
ax2.legend(fontsize=8)
fig.tight_layout()
fig.savefig("stress_strain.png", dpi=200)
plt.close(fig)

# Fig 2: stress path in p-q plane and MC failure envelope
fig, ax = plt.subplots(figsize=(5.5, 4.5))
p_hist = p_cell + q_hist / 3.0  # since sigma3 = p_cell constant throughout shear
p_line = np.linspace(80, 200, 200)
q_line = M * p_line + k_coh
ax.plot(p_line, q_line, "r-", linewidth=1.5,
        label=f"MC failure: $q = {M:.2f}p + {k_coh:.2f}$ kPa")
ax.plot(p_hist, q_hist, "b-", linewidth=2.0, label="FE stress path (4x8)")
ax.plot(p_hist[-1], q_hist[-1], "ko", ms=5,
        label=f"failure: $p$={p_hist[-1]:.1f}, $q$={q_hist[-1]:.2f} kPa")
ax.set_xlabel("mean stress $p=(\\sigma_1+2\\sigma_3)/3$ (kPa)")
ax.set_ylabel("deviator stress $q=\\sigma_1-\\sigma_3$ (kPa)")
ax.set_title("Stress path during shearing")
ax.grid(True, alpha=0.3)
ax.legend(fontsize=8)
fig.tight_layout()
fig.savefig("stress_path_pq.png", dpi=200)
plt.close(fig)

# Fig 3: convergence plot
fig, axes = plt.subplots(1, 2, figsize=(10, 4.0))
ax = axes[0]
keys = list(mesh_results.keys())
elems = [mesh_results[k]["elements"] for k in keys]
errs = [max(mesh_results[k]["rel_error_vs_analytic"], 1e-16) for k in keys]
ax.loglog(elems, errs, "o-", linewidth=1.5)
ax.set_xlabel("number of Q4 elements")
ax.set_ylabel("relative error in $q_f$ vs closed form")
ax.set_title("Mesh convergence (40 load steps)")
ax.grid(True, which="both", alpha=0.3)

ax = axes[1]
ns = [step_results[str(k)]["nsteps"] for k in step_cases]
errs_step = [max(step_results[str(k)]["rel_error_vs_analytic"], 1e-16)
             for k in step_cases]
ax.loglog(ns, errs_step, "s-", color="tab:orange", linewidth=1.5)
ax.set_xlabel("number of displacement load steps")
ax.set_ylabel("relative error in $q_f$ vs closed form")
ax.set_title("Load-step convergence (4x8 mesh)")
ax.grid(True, which="both", alpha=0.3)
fig.tight_layout()
fig.savefig("convergence.png", dpi=200)
plt.close(fig)

# Save summary
summary = {
    "analytic": {
        "formula": "q_f = 2 c cos(phi)/(1-sin(phi)) + 2 sigma3 sin(phi)/(1-sin(phi))",
        "M": M, "k_kPa": k_coh,
        "q_failure_kPa": q_exact,
        "p_failure_kPa": p_cell + q_exact / 3.0,
    },
    "baseline_4x8_60steps": {
        "q_failure_gp_kPa": res0["q_failure_gp"],
        "q_failure_reaction_kPa": res0["q_failure_reaction"],
    },
    "mesh_convergence": mesh_results,
    "step_convergence": step_results,
}
with open("convergence_summary.json", "w") as f:
    json.dump(summary, f, indent=2)
print("saved plots and convergence_summary.json")
