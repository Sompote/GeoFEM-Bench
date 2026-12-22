#!/usr/bin/env python3
"""Make convergence figure for the axisymmetric circular-load FEM study."""
import json
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

with open("output/fem_results.json") as fh:
    res = json.load(fh)["results"]
with open("output/fem_extra.json") as fh:
    extra = json.load(fh)

q, a = 100.0, 1.0
exact1 = q * (1.0 - 1.0 / (1.0 + 1.0) ** 1.5)
exact2 = q * (1.0 - 8.0 / (1.0 + 4.0) ** 1.5)

# (label, h_near, n_elem, sigma1, sigma2)
pts = [
    ("coarse", 1/60, res["coarse"]["nelem"], res["coarse"]["sigma_z_1m"], res["coarse"]["sigma_z_2m"]),
    ("medium", 1/90, res["medium"]["nelem"], res["medium"]["sigma_z_1m"], res["medium"]["sigma_z_2m"]),
    ("fine", 1/130, res["fine"]["nelem"], res["fine"]["sigma_z_1m"], res["fine"]["sigma_z_2m"]),
    ("very fine", 1/180, extra["R20_vfine"]["nelem"], extra["R20_vfine"]["sigma_z_1m"], extra["R20_vfine"]["sigma_z_2m"]),
]
h = np.array([p[1] for p in pts])
s1 = np.array([p[3] for p in pts])
s2 = np.array([p[4] for p in pts])

fig, axs = plt.subplots(2, 2, figsize=(10, 8))
ax = axs[0, 0]
ax.plot(h, s1, "o-", label="FEM (Q4 axisymmetric)")
ax.axhline(exact1, color="k", ls="--", label="closed form (64.6447 kPa)")
ax.set_xlabel("near-field radial element size h (m)")
ax.set_ylabel("$\\sigma_z$ at 1 m (kPa)")
ax.set_title("(a) On-axis stress at z = 1 m")
ax.grid(alpha=0.3); ax.legend(fontsize=8)

ax = axs[0, 1]
ax.plot(h, s2, "s-", color="tab:orange", label="FEM (Q4 axisymmetric)")
ax.axhline(exact2, color="k", ls="--", label="closed form (28.4458 kPa)")
ax.set_xlabel("near-field radial element size h (m)")
ax.set_ylabel("$\\sigma_z$ at 2 m (kPa)")
ax.set_title("(b) On-axis stress at z = 2 m")
ax.grid(alpha=0.3); ax.legend(fontsize=8)

ax = axs[1, 0]
ax.loglog(h, np.abs(s1 - exact1) / exact1 * 100, "o-", label="z = 1 m")
ax.loglog(h, np.abs(s2 - exact2) / exact2 * 100, "s--", label="z = 2 m")
# reference slope 2
h0 = h[0]
ax.loglog(h, 0.02 * (h / h[0]) ** 2, ":", color="gray", label="$\\propto h^2$ reference")
ax.set_xlabel("h (m)")
ax.set_ylabel("relative error vs closed form (%)")
ax.set_title("(c) Convergence with mesh refinement")
ax.grid(alpha=0.3, which="both"); ax.legend(fontsize=8)

ax = axs[1, 1]
labels = [p[0] for p in pts]
x = np.arange(len(labels))
ax.bar(x - 0.2, s1, 0.4, label="1 m")
ax.bar(x + 0.2, s2, 0.4, label="2 m")
ax.axhline(exact1, color="tab:blue", ls=":", lw=1)
ax.axhline(exact2, color="tab:orange", ls=":", lw=1)
ax.set_xticks(x); ax.set_xticklabels(labels, fontsize=8)
ax.set_ylabel("$\\sigma_z$ (kPa)")
ax.set_title("(d) Refinement sequence")
ax.grid(alpha=0.3, axis="y"); ax.legend(fontsize=8)

fig.tight_layout()
fig.savefig("output/convergence.png", dpi=160)
print("wrote output/convergence.png")
