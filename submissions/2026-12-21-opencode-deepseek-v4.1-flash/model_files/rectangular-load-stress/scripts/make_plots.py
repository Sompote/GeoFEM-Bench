#!/usr/bin/env python3
"""Make convergence and vertical stress profile plots from FE run outputs."""
import json, glob, os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))

def analytic_sigma(z, p=100.0, a=1.0, n=80):
    # tensor-product Gauss-Legendre quadrature on quadrant [0,a]^2, x4 quadrants
    xi, wi = np.polynomial.legendre.leggauss(n)
    x = 0.5 * a * (xi + 1.0); wx = 0.5 * a * wi
    X, Y = np.meshgrid(x, x, indexing="ij")
    W = np.outer(wx, wx)
    R2 = X*X + Y*Y + z*z
    integ = np.sum(W * R2**(-2.5))
    return 4.0 * (3.0 * p * z**3) / (2.0 * np.pi) * integ

# ---- load convergence runs ----
runs = []
for path in sorted(glob.glob(os.path.join(BASE, "scripts", "run_*.json"))):
    with open(path) as fh:
        d = json.load(fh)
    runs.append((d.get("n_load", 0), d, os.path.basename(path)))
# include coarse L=50 run if present
for name, label in [("test_small_L50.json", "coarse L50"), ("test_small.json", "coarse L20")]:
    path = os.path.join(BASE, "scripts", name)
    if os.path.exists(path):
        with open(path) as fh:
            d = json.load(fh)
        # annotate L from file
        runs.append((d.get("n_load", 0), d, name))

dct = {(nl, name): (nl, d, name) for nl, d, name in runs if nl > 0}
# de-duplicate by (n_load, L approximations)
seen = set(); unique_runs = []
for nl, d, name in dct.values():
    key = (nl, d.get("n_z_per_m"), d.get("L"))
    if key in seen: continue
    seen.add(key); unique_runs.append((nl, d, name))
unique_runs.sort(key=lambda x: x[0])
# For convergence use L=50 family
conv = [(nl, d) for nl, d, name in unique_runs if abs(d.get("L", 50) - 50) < 1e-9 or d.get("L") is None]
if not conv:
    conv = [(nl, d) for nl, d, name in unique_runs]

exact1 = analytic_sigma(1.0)
exact2 = analytic_sigma(2.0)

fig, axes = plt.subplots(1, 2, figsize=(10, 4.2))
for ax, key, exact, lab in [(axes[0], "sigma_z_1m", exact1, "z = 1 m"),
                             (axes[1], "sigma_z_2m", exact2, "z = 2 m")]:
    h = [1.0 / nl for nl, d in conv]
    val = [d["results"][key] for nl, d in conv]
    ax.plot(h, val, "o-", label="FE (scikit-fem hex)")
    ax.axhline(exact, color="k", ls="--", lw=1.2, label="Boussinesq quadrature")
    for hh, vv, (nl, d) in zip(h, val, conv):
        ax.annotate(f"n={nl}", (hh, vv), textcoords="offset points", xytext=(0, 7), ha="center", fontsize=8)
    ax.set_xlabel("horizontal element size in loaded area, h = 1/n [m]")
    ax.set_ylabel("sigma_z [kPa]")
    ax.set_title(f"Convergence at centre, {lab}")
    ax.grid(True, alpha=0.3)
    ax.legend(fontsize=8)
fig.tight_layout()
fig.savefig(os.path.join(BASE, "plots", "convergence.png"), dpi=180)
plt.close(fig)

# ---- stress profile along centreline for the finest L=50 run ----
finest = conv[-1][1]
prof = np.array(finest["profile"])
zvals = prof[:, 0]
sig_fe = prof[:, 1]
# exclude z=0 nodal extrapolation (surface pressure discontinuity); plot z>=0.05
mask = zvals >= 0.05
zplot = zvals[mask]
zline = np.linspace(0.15, 3.75, 120)
sig_exact = np.array([analytic_sigma(z) for z in zline])
fig, ax = plt.subplots(figsize=(6.4, 4.4))
ax.plot(zplot, sig_fe[mask], "o-", ms=3, label="FE nodal recovery (finest mesh)")
ax.plot(zline, sig_exact, "-", color="k", lw=1.3, label="Boussinesq quadrature")
ax.axvline(1.0, color="0.6", ls=":", lw=1)
ax.axvline(2.0, color="0.6", ls=":", lw=1)
ax.set_xlabel("depth z [m]")
ax.set_ylabel("vertical stress increase sigma_z [kPa]")
ax.set_title("Vertical stress below centre of loaded square")
ax.grid(True, alpha=0.3)
ax.legend()
fig.tight_layout()
fig.savefig(os.path.join(BASE, "plots", "stress_profile.png"), dpi=180)
plt.close(fig)

print("Convergence runs used:")
for nl, d in conv:
    print(f"  n_load={nl:2d}  sigma1={d['results']['sigma_z_1m']:.5f}  sigma2={d['results']['sigma_z_2m']:.5f}  L={d.get('L')}")
print(f"Analytic quadrature: sigma1={exact1:.5f}  sigma2={exact2:.5f}")
