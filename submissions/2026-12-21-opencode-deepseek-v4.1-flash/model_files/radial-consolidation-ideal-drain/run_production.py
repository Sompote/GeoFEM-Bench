#!/usr/bin/env python3
"""Production run: fine-mesh axisymmetric Biot consolidation + comparison plots."""
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.special import j0, j1, y0, y1
from scipy.optimize import brentq
from scipy.integrate import quad
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import axisymmetric_biot as ab

OUT = os.path.dirname(os.path.abspath(__file__))
day = 86400.0

# --- production FE model (free radial traction at ideal drain) ---
nr, nz, grade, dt_days = 160, 2, 1.05, 0.01
mesh = ab.make_mesh(nr, nz, grade=grade)
sysd = ab.build_system(mesh, inner_bc="free", verbose=True)
save_path = os.path.join(OUT, "unit_cell_mesh.msh")
try:
    mesh.save(save_path)
except Exception as exc:
    print("mesh save failed:", exc)

target_days = [0.01, 0.02, 0.05, 0.1, 0.2, 0.5, 1.0, 1.5, 2.0, 3.0, 4.0, 5.0,
               6.0, 7.0, 8.0, 9.0, 10.0, 12.0, 15.0, 20.0, 25.0, 30.0, 35.0, 40.0]
schedule = [
    (0.01 * day, 0.002 * day),
    (0.05 * day, 0.01 * day),
    (0.2 * day, 0.05 * day),
    (1.0 * day, 0.1 * day),
    (40.0 * day, dt_days * day),
]
outputs = ab.solve_transient(sysd, schedule, target_days, verbose=False)

times_fe, settle_fe, U_fe = [], [], []
for td in target_days:
    if td in outputs:
        tsec, s, _ = outputs[td]
        times_fe.append(tsec / day)
        settle_fe.append(s)
        U_fe.append(s / 0.25)
times_fe = np.array(times_fe); settle_fe = np.array(settle_fe)
np.savetxt(os.path.join(OUT, "fe_time_history.csv"),
           np.column_stack([times_fe, settle_fe, np.array(U_fe)]),
           delimiter=",", header="time_days,settlement_m,U", comments="")

# --- analytical Barron equal-strain closed form ---
rw, re, H, E, q = ab.rw, ab.re, ab.H, ab.E, ab.q_load
n = re / rw
F = n**2 / (n**2 - 1) * np.log(n) - (3 * n**2 - 1) / (4 * n**2)
ch = ab.ch
t_grid = np.linspace(0.0, 40.0, 401)
U_barron = 1.0 - np.exp(-8.0 * ch * t_grid * day / ((2 * re)**2 * F))
s_barron = q * H / E * U_barron

# --- exact free-strain / radial-diffusion Bessel series ---
def g(x):
    return j0(x / n) * y1(x) - y0(x / n) * j1(x)

xs = []
for x in np.linspace(1e-3, 120.0, 30000):
    if x == 1e-3:
        prev = g(x); continue
    v = g(x)
    if prev * v < 0:
        r = brentq(g, x - 0.1, x + 0.1)
        if not xs or abs(r - xs[-1]) > 1e-3:
            xs.append(r)
    prev = v
A = (re**2 - rw**2) / 2.0
weights, lams = [], []
for x in xs[:15]:
    lam = x / re
    Im, _ = quad(lambda r: r * (j0(x * r / re) * y1(x) - y0(x * r / re) * j1(x)),
                 rw, re, limit=200)
    Nm, _ = quad(lambda r: r * (j0(x * r / re) * y1(x) - y0(x * r / re) * j1(x))**2,
                 rw, re, limit=200)
    weights.append(Im**2 / (A * Nm))
    lams.append(lam)
weights = np.array(weights); lams = np.array(lams)
U_exact = 1.0 - sum(w * np.exp(-ch * lam**2 * t_grid * day)
                    for w, lam in zip(weights, lams))
s_exact = q * H / E * U_exact

# print key values
print("Barron equal-strain closed form:",
      [f"{q*H/E*(1-np.exp(-8*ch*td*day/((2*re)**2*F))):.6f}" for td in (10, 40)])
print("Exact free-strain series:      ",
      [f"{q*H/E*(1-sum(w*np.exp(-ch*lam**2*td*day) for w,lam in zip(weights,lams))):.6f}" for td in (10, 40)])
for td in (10.0, 40.0):
    tsec, s, _ = outputs[td]
    print(f"FE free drain {td:g} d: {s:.6f} m (U={s/0.25:.5f})")

# --- plot ---
fig, ax = plt.subplots(1, 2, figsize=(11, 4.2))
ax[0].plot(t_grid, s_barron, "k--", label="Barron equal-strain closed form")
ax[0].plot(t_grid, s_exact, "b-.", label="Exact radial-diffusion Bessel series")
ax[0].plot(times_fe, settle_fe, "o-", ms=4, color="tab:red",
           label="Axisymmetric coupled FE (free drain)")
for td in (10, 40):
    s = outputs[td][1]
    ax[0].axvline(td, color="gray", lw=0.6, ls=":")
    ax[0].plot(td, s, "ks", ms=6)
ax[0].set_xlabel("Time (days)")
ax[0].set_ylabel("Surface settlement (m)")
ax[0].set_title("Settlement vs time")
ax[0].grid(alpha=0.3)
ax[0].legend(fontsize=8)

ax[1].plot(t_grid, U_barron, "k--", label="Barron equal-strain")
ax[1].plot(t_grid, U_exact, "b-.", label="Exact diffusion series")
ax[1].plot(times_fe, U_fe, "o-", ms=4, color="tab:red", label="Coupled FE")
ax[1].set_xlabel("Time (days)")
ax[1].set_ylabel("Average degree of consolidation U")
ax[1].set_title("Degree of consolidation")
ax[1].grid(alpha=0.3)
ax[1].legend(fontsize=8)
fig.tight_layout()
fig.savefig(os.path.join(OUT, "settlement_history.png"), dpi=150)
print("saved plot and csv")
