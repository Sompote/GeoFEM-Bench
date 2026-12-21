#!/usr/bin/env python3
"""Convergence study and figures for the drained circular tunnel seepage problem."""
import json, time
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.tri as mtri
from matplotlib.patches import Circle
import tunnel_fem as tf

OUT = "/Users/coala/Documents/geofem-runs2/workspaces/tunnel-inflow/output"
exact = tf.exact_inflow()
results = {"exact_inflow": exact, "mesh_convergence": [], "domain_convergence": []}

t0 = time.time()
# ---------------------------------------------------------------- mesh convergence
# Exact analytical Dirichlet values on the outer boundaries isolate discretisation error.
print("Mesh convergence (exact far-field Dirichlet, W=D=200 m):")
for h in [0.4, 0.2, 0.1, 0.05]:
    coords, tri = tf.make_mesh(200.0, 200.0, h, 10.0 * h, 100.0)
    fb, fr, info, u = tf.solve_fem(coords, tri, exact_outer=True)
    row = dict(h_near=h, h_far=10.0 * h, **info,
               inflow_boundary=fb, inflow_reaction=fr,
               rel_err_boundary=fb / exact - 1.0,
               rel_err_reaction=fr / exact - 1.0)
    results["mesh_convergence"].append(row)
    print(f"  h={h:5.2f} N={info['n_nodes']:7d} M={info['n_tri']:7d} "
          f"boundary={fb:.8e} ({row['rel_err_boundary']:+.3e}) "
          f"reaction={fr:.8e} ({row['rel_err_reaction']:+.3e})")

# -------------------------------------------------------------- domain-size study
# Engineering BC: zero drawdown on finite outer boundaries (approximating infinity).
print("Domain truncation study (s=0 on outer boundary, h_near=0.2, h_far=5 m):")
for W in [100.0, 200.0, 400.0, 800.0, 1600.0]:
    coords, tri = tf.make_mesh(W, W, 0.2, 5.0, 100.0)
    fb, fr, info, u = tf.solve_fem(coords, tri, exact_outer=False)
    row = dict(h_near=0.2, h_far=5.0, **info,
               inflow_boundary=fb, inflow_reaction=fr,
               rel_err_boundary=fb / exact - 1.0,
               rel_err_reaction=fr / exact - 1.0)
    results["domain_convergence"].append(row)
    print(f"  W={W:6.0f} N={info['n_nodes']:7d} M={info['n_tri']:7d} "
          f"boundary={fb:.8e} reaction={fr:.8e} "
          f"rel_r={row['rel_err_reaction']:+.3e}")

# --------------------------------------------------------------- field solve / mesh
coords, tri = tf.make_mesh(200.0, 200.0, 0.2, 2.0, 100.0, save_path=f"{OUT}/tunnel_mesh.msh")
fb, fr, info, u = tf.solve_fem(coords, tri, exact_outer=False)
results["production_run"] = dict(h_near=0.2, h_far=2.0,
                                 inflow_boundary=fb, inflow_reaction=fr,
                                 rel_err_reaction=fr / exact - 1.0, **info)
print("Production mesh W=D=200, h_near=0.2, h_far=2:",
      fr, "rel", fr / exact - 1.0, "nodes", info["n_nodes"])
coords_c, tri_c = tf.make_mesh(100.0, 100.0, 0.5, 10.0, 100.0)

# save results
with open(f"{OUT}/fem_results.json", "w") as f:
    json.dump(results, f, indent=2)

# ------------------------------------------------------------------- convergence plot
fig, axes = plt.subplots(1, 2, figsize=(11, 4.3))
ax = axes[0]
hs = np.array([r["h_near"] for r in results["mesh_convergence"]])
eb = np.abs([r["rel_err_boundary"] for r in results["mesh_convergence"]])
er = np.abs([r["rel_err_reaction"] for r in results["mesh_convergence"]])
ax.loglog(hs, eb, "o-", label="direct boundary integral")
ax.loglog(hs, er, "s-", label="consistent nodal (reaction) flux")
# reference slopes
h_ref = np.array([hs.min(), hs.max()])
ax.loglog(h_ref, eb[0] * (h_ref / hs[0]) ** 1.0, "k--", lw=1, alpha=0.5, label=r"$O(h)$")
ax.loglog(h_ref, er[0] * (h_ref / hs[0]) ** 2.0, "k:", lw=1, alpha=0.7, label=r"$O(h^2)$")
ax.set_xlabel("near-tunnel mesh size $h_{near}$ (m)")
ax.set_ylabel("relative error of inflow")
ax.set_title("Mesh convergence (exact outer Dirichlet BC)")
ax.grid(True, which="both", alpha=0.3)
ax.legend(fontsize=8, loc="lower left")

ax = axes[1]
Ws = np.array([r["W"] for r in results["domain_convergence"]])
err = np.abs([r["rel_err_reaction"] for r in results["domain_convergence"]])
ax.loglog(Ws, err, "o-", label="zero-drawdown outer boundary")
ax.loglog(Ws, err[0] * (Ws / Ws[0]) ** -1.0, "k--", lw=1, alpha=0.5, label=r"$O(1/W)$ reference")
ax.set_xlabel("half-width / depth of truncated domain $W=D$ (m)")
ax.set_ylabel("relative error of inflow (reaction)")
ax.set_title("Domain truncation check")
ax.grid(True, which="both", alpha=0.3)
ax.legend(fontsize=8)
fig.tight_layout()
fig.savefig(f"{OUT}/convergence.png", dpi=160)
plt.close(fig)

# --------------------------------------------------------------- mesh + field figure
fig, axes = plt.subplots(2, 1, figsize=(8, 9.2))

# (a) zoom of coarse mesh, mirrored to full domain
ax = axes[0]
xs = coords_c[:, 0]; ys = coords_c[:, 1]; ts = tri_c
# plot half-domain mesh in [0,40] x [0,45]
ax.triplot(xs, ys, ts, color="#4a6fa5", lw=0.25)
ax.add_patch(Circle((0, tf.H), tf.r, facecolor="white", edgecolor="crimson", lw=1.6, zorder=5))
ax.set_xlim(-0.5, 32)
ax.set_ylim(45, -0.5)  # depth downward
ax.set_aspect("equal")
ax.set_xlabel("x (m)")
ax.set_ylabel("depth y (m)")
ax.set_title("(a) Half-domain mesh near tunnel (h_near = 0.5 m), symmetry plane x=0")
ax.text(2, 2, "ground surface: s = 0", fontsize=8, color="black")
ax.annotate("drained tunnel wall\ns = 20 m (h = -20 m)", xy=(tf.r * 0.7, tf.H - tf.r * 0.7),
            xytext=(11, 27), fontsize=8, color="crimson",
            arrowprops=dict(arrowstyle="->", color="crimson", lw=1))

# (b) drawdown contours, mirrored to full domain
ax = axes[1]
x = np.concatenate([-coords[:, 0], coords[:, 0]])
y = np.concatenate([coords[:, 1], coords[:, 1]])
s = np.concatenate([u, u])
nt = len(tri)
tri_full = np.vstack([tri[:, [0, 2, 1]], tri[:, [0, 1, 2]] + len(coords)])
triang = mtri.Triangulation(x, y, tri_full)
levels = np.linspace(0, 20, 21)
cf = ax.tricontourf(triang, s, levels=levels, cmap="viridis")
cs = ax.tricontour(triang, s, levels=[1, 2, 5, 10, 15, 19], colors="white", linewidths=0.6)
ax.clabel(cs, fmt="%g m", fontsize=7)
ax.add_patch(Circle((0, tf.H), tf.r, facecolor="white", edgecolor="crimson", lw=1.2, zorder=5))
# restrict view
ax.set_xlim(-45, 45)
ax.set_ylim(55, -0.5)
ax.set_aspect("equal")
ax.set_xlabel("x (m)")
ax.set_ylabel("depth y (m)")
ax.set_title("(b) Steady drawdown s = h_surface - h_total (m) from P1 FEM")
cb = fig.colorbar(cf, ax=ax, fraction=0.035, pad=0.02)
cb.set_label("drawdown s (m)")
fig.tight_layout()
fig.savefig(f"{OUT}/mesh_field.png", dpi=160)
plt.close(fig)

print("done in", time.time() - t0, "s")
print(json.dumps(results["production_run"], indent=2))
