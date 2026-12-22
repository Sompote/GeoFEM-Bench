#!/usr/bin/env python3
"""Run the production finite-element analysis, convergence tests and plots."""
import json
import sys
from pathlib import Path

import numpy as np
from scipy.special import exp1
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, str(Path(__file__).resolve().parent))
from theis_fem import solve, theis, Q, b, K, Ss, T, S, D, make_time_grid

OUT = Path(__file__).resolve().parent

# ---------------------------------------------------------------- production
prod = solve(rw=0.1, R=50000.0, n_elem=8000, theta=0.5, ratio=1.005,
             t_out=(3600.0, 86400.0), t_end=86400.0, return_profile=True)
s1 = prod["drawdown"]["3600.0"]
s2 = prod["drawdown"]["86400.0"]
print(f"Production FEM: 1 h = {s1:.9f} m, 1 d = {s2:.9f} m")
print(f"Theis reference: 1 h = {theis(20., 3600.):.9f} m, "
      f"1 d = {theis(20., 86400.):.9f} m")

# time-grid diagnostics
times = make_time_grid(86400.0, [3600.0], ratio=1.005)
dts = np.diff(times)
print(f"Production time steps: {len(dts)}, first {dts[0]:.3f} s, "
      f"last {dts[-1]:.3f} s")

# ---------------------------------------------------------------- convergence
mesh_rows = []
for n in [250, 500, 1000, 2000, 4000, 8000]:
    r = solve(n_elem=n, ratio=1.02, theta=0.5)
    mesh_rows.append({
        "n_elem": n,
        "n_steps": r["n_steps"],
        "s_1h": r["drawdown"]["3600.0"],
        "s_1d": r["drawdown"]["86400.0"],
    })

time_rows = []
for ratio in [1.05, 1.02, 1.01, 1.005, 1.002]:
    r = solve(n_elem=4000, ratio=ratio, theta=0.5)
    time_rows.append({
        "ratio": ratio,
        "n_steps": r["n_steps"],
        "s_1h": r["drawdown"]["3600.0"],
        "s_1d": r["drawdown"]["86400.0"],
    })

theta_rows = []
for theta in [1.0, 0.5]:
    r = solve(n_elem=4000, ratio=1.005, theta=theta)
    theta_rows.append({
        "theta": theta,
        "n_steps": r["n_steps"],
        "s_1h": r["drawdown"]["3600.0"],
        "s_1d": r["drawdown"]["86400.0"],
    })

rw_rows = []
for rw in [0.02, 0.05, 0.1, 0.2, 0.5]:
    r = solve(n_elem=4000, ratio=1.02, theta=0.5, rw=rw)
    rw_rows.append({
        "rw": rw,
        "s_1h": r["drawdown"]["3600.0"],
        "s_1d": r["drawdown"]["86400.0"],
    })

R_rows = []
for R in [5000.0, 20000.0, 50000.0, 100000.0]:
    r = solve(n_elem=4000, ratio=1.02, theta=0.5, R=R)
    R_rows.append({
        "R": R,
        "s_1h": r["drawdown"]["3600.0"],
        "s_1d": r["drawdown"]["86400.0"],
    })

summary = {
    "parameters": {"Q": Q, "b": b, "K": K, "Ss": Ss, "T": T, "S": S, "D": D},
    "production": {
        "n_elem": prod["n_elem"], "n_steps": prod["n_steps"],
        "theta": prod["theta"], "ratio": prod["ratio"],
        "rw": prod["rw"], "R": prod["R"],
        "drawdown_1h": s1, "drawdown_1d": s2,
        "theis_1h": theis(20., 3600.), "theis_1d": theis(20., 86400.),
        "first_dt": float(dts[0]), "last_dt": float(dts[-1]),
    },
    "mesh_convergence": mesh_rows,
    "time_convergence": time_rows,
    "theta_check": theta_rows,
    "well_radius_sensitivity": rw_rows,
    "outer_radius_sensitivity": R_rows,
}
with open(OUT / "analysis_results.json", "w") as f:
    json.dump(summary, f, indent=2)

# ---------------------------------------------------------------- plots
nodes = prod["nodes"]
prof = prod["profiles"]

fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.4))

ax = axes[0]
for t, label, col in [(3600.0, "t = 1 h", "tab:blue"),
                      (86400.0, "t = 1 day", "tab:red")]:
    mask = nodes >= 0.5
    r = nodes[mask]
    s_fem = prof[t][mask]
    s_th = Q / (4.0 * np.pi * T) * exp1(r * r * Ss / (4.0 * K * t))
    ax.semilogx(r, s_fem, color=col, lw=2.0, label=f"FEM, {label}")
    ax.semilogx(r, s_th, color=col, ls="--", lw=1.2,
                label=f"Theis, {label}")
    ax.plot([20.0], [prof[t][np.argmin(abs(nodes - 20.0))]], "o",
            color=col, ms=6)
ax.set_xlim(0.5, 3000)
ax.set_xlabel("Radial distance r (m)")
ax.set_ylabel("Drawdown s (m)")
ax.set_title("Radial drawdown profiles")
ax.grid(True, which="both", alpha=0.3)
ax.legend(fontsize=8, loc="upper right")

ax = axes[1]
# time response at r=20 from FEM snapshots? recompute time history with one run
# Use exact output of an auxiliary run with many saved target times instead.
# Build targeted solve by modifying t_out to selected times.
t_targets = np.geomspace(10.0, 86400.0, 80).tolist()
# make_time_grid in solve hits all t_out targets
r_time = solve(n_elem=4000, ratio=1.005, theta=0.5, t_out=tuple(t_targets),
               t_end=86400.0, return_profile=False)
tt = np.array(t_targets)
ss_fem = np.array([r_time["drawdown"][str(t)] for t in t_targets])
ss_th = theis(20.0, tt)
ax.semilogx(tt, ss_fem, "o-", ms=3, lw=1.5, color="tab:blue",
            label="FEM (n=4000, ratio=1.005)")
ax.semilogx(tt, ss_th, "--", lw=1.4, color="black", label="Theis solution")
ax.plot([3600.0], [s1], "s", color="tab:red", ms=7,
        label=f"1 h: {s1:.4f} m")
ax.plot([86400.0], [s2], "s", color="tab:green", ms=7,
        label=f"1 day: {s2:.4f} m")
ax.set_xlabel("Time t (s)")
ax.set_ylabel("Drawdown at r = 20 m (m)")
ax.set_title("Drawdown history at r = 20 m")
ax.grid(True, which="both", alpha=0.3)
ax.legend(fontsize=8, loc="upper left")
fig.tight_layout()
fig.savefig(OUT / "drawdown_results.png", dpi=180)

fig, axes = plt.subplots(1, 2, figsize=(10.5, 3.8))
ax = axes[0]
ns = np.array([row["n_elem"] for row in mesh_rows])
e1 = np.abs(np.array([row["s_1h"] for row in mesh_rows]) - theis(20., 3600.))
e2 = np.abs(np.array([row["s_1d"] for row in mesh_rows]) - theis(20., 86400.))
ax.loglog(ns, e1, "o-", label="1 h")
ax.loglog(ns, e2, "s-", label="1 day")
ax.set_xlabel("Number of radial elements n")
ax.set_ylabel("|FEM - Theis| (m)")
ax.set_title("Mesh convergence (ratio=1.02)")
ax.grid(True, which="both", alpha=0.3)
ax.legend()

ax = axes[1]
rr = np.array([row["ratio"] for row in time_rows])
te1 = np.abs(np.array([row["s_1h"] for row in time_rows]) - theis(20., 3600.))
te2 = np.abs(np.array([row["s_1d"] for row in time_rows]) - theis(20., 86400.))
ax.loglog(rr - 1.0, te1, "o-", label="1 h")
ax.loglog(rr - 1.0, te2, "s-", label="1 day")
ax.set_xlabel("Geometric time-step growth ratio minus 1")
ax.set_ylabel("|FEM - Theis| (m)")
ax.set_title("Time-step convergence (n=4000)")
ax.grid(True, which="both", alpha=0.3)
ax.legend()
fig.tight_layout()
fig.savefig(OUT / "convergence.png", dpi=180)
print("Saved analysis_results.json, drawdown_results.png, convergence.png")
