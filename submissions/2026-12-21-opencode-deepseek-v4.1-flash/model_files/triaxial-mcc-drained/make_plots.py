#!/usr/bin/env python3
import os, csv
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

here = os.path.dirname(os.path.abspath(__file__))

def load_hist(path):
    with open(path) as f:
        rows = list(csv.DictReader(f))
    return {k: np.array([float(r[k]) for r in rows]) for k in rows[0]}

fe = load_hist(os.path.join(here, "hist_long_2_200.csv"))
fe_fine = load_hist(os.path.join(here, "hist_step_400.csv"))
ana = np.loadtxt(os.path.join(here, "analytic_history.csv"), delimiter=",", skiprows=1)

q_lim = 300.0
ev_lim = 0.02 * np.log(300.0 / 200.0) + 0.08 * np.log(600.0 / 200.0)

fig, axes = plt.subplots(1, 2, figsize=(11.0, 4.2))

ax = axes[0]
ax.plot(fe["eps_a"], fe["q"], "-", color="#1f77b4", lw=2.0, label="FE axisymmetric MCC (1x1, 200 steps)")
ax.plot(ana[:, 0], ana[:, 2], "--", color="#d62728", lw=1.4, label="Semi-analytical triaxial integration")
ax.axhline(q_lim, color="0.35", ls=":", lw=1.2)
ax.plot([fe["eps_a"][-1]], [fe["q"][-1]], "o", color="#1f77b4", ms=5)
ax.annotate(f"critical state: q = {q_lim:.1f} kPa",
            xy=(1.2, q_lim), xytext=(0.55, 285),
            arrowprops=dict(arrowstyle="->", color="0.3", lw=0.9), fontsize=9)
ax.set_xlabel("Axial strain $\\varepsilon_a$ (compression positive)")
ax.set_ylabel("Deviator stress $q$ (kPa)")
ax.set_title("Deviator stress")
ax.set_xlim(0, 2.0)
ax.set_ylim(0, 315)
ax.grid(alpha=0.3)
ax.legend(fontsize=8, loc="lower right")

ax = axes[1]
ax.plot(fe["eps_a"], fe["eps_v"], "-", color="#2ca02c", lw=2.0, label="FE axisymmetric MCC (1x1, 200 steps)")
ax.plot(ana[:, 0], ana[:, 3], "--", color="#d62728", lw=1.4, label="Semi-analytical triaxial integration")
ax.axhline(ev_lim, color="0.35", ls=":", lw=1.2)
ax.plot([fe["eps_a"][-1]], [fe["eps_v"][-1]], "o", color="#2ca02c", ms=5)
ax.annotate(f"critical state: $\\varepsilon_v$ = {ev_lim:.6f}",
            xy=(1.2, ev_lim), xytext=(0.35, 0.075),
            arrowprops=dict(arrowstyle="->", color="0.3", lw=0.9), fontsize=9)
ax.set_xlabel("Axial strain $\\varepsilon_a$ (compression positive)")
ax.set_ylabel("Volumetric strain $\\varepsilon_v$ (compression positive)")
ax.set_title("Volumetric strain")
ax.set_xlim(0, 2.0)
ax.set_ylim(0, 0.105)
ax.grid(alpha=0.3)
ax.legend(fontsize=8, loc="lower right")

fig.tight_layout()
fig.savefig(os.path.join(here, "plot_results.png"), dpi=180)
fig.savefig(os.path.join(here, "plot_results.pdf"))

# Second figure: time-step convergence at eps_a = 1
steps = np.array([50, 100, 200, 400], dtype=float)
q_vals = []
ev_vals = []
for s in steps.astype(int):
    h = load_hist(os.path.join(here, f"hist_step_{s}.csv"))
    q_vals.append(h["q"][-1])
    ev_vals.append(h["eps_v"][-1])
q_vals = np.array(q_vals)
ev_vals = np.array(ev_vals)
# linear fit vs 1/N
invN = 1.0 / steps
cq = np.polyfit(invN, q_vals, 1)
cev = np.polyfit(invN, ev_vals, 1)
fig2, axes2 = plt.subplots(1, 2, figsize=(10.0, 3.8))
ax = axes2[0]
ax.plot(invN, q_vals, "o-", color="#1f77b4")
xx = np.linspace(0, invN.max() * 1.05, 50)
ax.plot(xx, np.polyval(cq, xx), "--", color="0.4")
ax.set_xlabel("1 / number of load steps")
ax.set_ylabel("q at $\\varepsilon_a=1$ (kPa)")
ax.set_title("Time-step convergence of q")
ax.grid(alpha=0.3)
ax = axes2[1]
ax.plot(invN, ev_vals, "o-", color="#2ca02c")
ax.plot(xx, np.polyval(cev, xx), "--", color="0.4")
ax.set_xlabel("1 / number of load steps")
ax.set_ylabel("$\\varepsilon_v$ at $\\varepsilon_a=1$")
ax.set_title("Time-step convergence of $\\varepsilon_v$")
ax.grid(alpha=0.3)
fig2.tight_layout()
fig2.savefig(os.path.join(here, "plot_convergence.png"), dpi=180)
print("plots written")
print("q extrapolated N->inf:", cq[1])
print("eps_v extrapolated N->inf:", cev[1])
