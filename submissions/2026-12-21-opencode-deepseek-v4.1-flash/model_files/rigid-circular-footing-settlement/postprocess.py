#!/usr/bin/env python3
"""Make convergence figure/table for the rigid circular footing FEM study."""
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

# Q2 mesh refinement study: R=H=1e4 m, p=2 near-field clustering, g=1.1 far growth
n_in = np.array([15, 30, 45, 60, 75, 90], dtype=float)
nodes = np.array([53361, 76729, 99225, 123201, 148225, 175561], dtype=float)
settle = np.array([7.117303, 7.132028, 7.136869, 7.139279,
                   7.140722, 7.141683])

# Linear fit in 1/n_in (the punch-edge singularity makes convergence ~O(1/n))
A = np.vstack([np.ones_like(n_in), 1.0 / n_in]).T
coef, *_ = np.linalg.lstsq(A, settle, rcond=None)
L_fit, C_fit = coef

# Domain-truncation study: Q2 n_in=30, g=1.1
R = np.array([1e2, 3e2, 1e3, 3e3, 1e4, 3e4])
settle_R = np.array([7.067914, 7.111087, 7.126199, 7.130516,
                     7.132028, 7.132459])

fig, ax = plt.subplots(1, 2, figsize=(10.5, 4.2))
ax[0].plot(1000.0 / n_in, settle, "o-", color="C0", label="Q2 FEM")
xline = np.linspace(0, 1000.0 / n_in[0] * 1.05, 100)
ax[0].plot(xline, L_fit + C_fit * xline / 1000.0, "--", color="C1",
           label=f"linear 1/n fit: $w_\\infty$={L_fit:.3f} mm")
ax[0].plot(0, L_fit, "*", ms=12, color="C3", label="extrapolated")
ax[0].set_xlabel(r"$1000/n_{\rm in}$ (near-field mesh parameter)")
ax[0].set_ylabel("footing settlement (mm)")
ax[0].set_title("Mesh convergence (R = H = $10^4$ m)")
ax[0].grid(True, alpha=0.3)
ax[0].legend(fontsize=8)

ax[1].semilogx(R, settle_R, "s-", color="C2")
ax[1].axhline(L_fit, color="C3", ls=":", label=f"mesh-extrapolated {L_fit:.3f} mm")
ax[1].set_xlabel("domain extent R = H (m)")
ax[1].set_ylabel("footing settlement (mm)")
ax[1].set_title(r"Domain-size check ($n_{\rm in}$=30, $g$=1.1)")
ax[1].grid(True, which="both", alpha=0.3)
ax[1].legend(fontsize=8)

fig.tight_layout()
fig.savefig("output/convergence.png", dpi=160)
print("Saved output/convergence.png")
print(f"Linear 1/n fit: L = {L_fit:.6f} mm, C = {C_fit:.6f}")
print("printf('%s' % '\\n'.join(f'{a:.0f},{b:.0f},{c:.6f}' for a,b,c in zip(n_in,nodes,settle)))")
with open("output/convergence_results.csv", "w") as f:
    f.write("n_in,nodes,settlement_mm\n")
    for a, b, c in zip(n_in, nodes, settle):
        f.write(f"{int(a)},{int(b)},{c:.6f}\n")
    f.write("\nR_m,settlement_mm (n_in=30, g=1.1)\n")
    for a, b in zip(R, settle_R):
        f.write(f"{a:.0f},{b:.6f}\n")
