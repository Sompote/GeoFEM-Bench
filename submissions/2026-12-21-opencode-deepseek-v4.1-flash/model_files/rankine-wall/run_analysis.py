"""Run convergence study for the smooth translating wall and save results/plots."""
import sys, os, json, time, csv
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from rankine_fem import FE

H = 5.0
L = 20.0          # 4 H behind wall
gamma = 18.0
phi = 30.0
Ka = (1 - np.sin(np.radians(phi))) / (1 + np.sin(np.radians(phi)))
Kp = 1.0 / Ka
P_act_c0 = 0.5 * Ka * gamma * H**2
P_pas_c0 = 0.5 * Kp * gamma * H**2
print(f"Rankine analytical c=0: Ka={Ka:.6f}, Kp={Kp:.6f}, "
      f"P_active={P_act_c0:.4f}, P_passive={P_pas_c0:.4f}")

meshes = [(10, 5), (20, 10), (30, 15), (40, 20)]
summary = {"analytical_c0": {"Ka": Ka, "Kp": Kp,
                              "thrust_active": P_act_c0,
                              "thrust_passive": P_pas_c0},
           "runs": []}
curves_rows = []
curves = {}  # (c, nx, ny, kind) -> (disps, thrusts)

for c in [0.0, 0.1]:
    for (nx, ny) in meshes:
        # ---- active: wall away, negative displacement ----
        t0 = time.time()
        fe = FE(nx=nx, ny=ny, L=L, H=H, E=20000.0, nu=0.3, phi=phi,
                c=c, gamma=gamma, K0=0.5)
        inc = 0.0001 if nx >= 40 else 0.0002
        nsteps = int(round(0.020 / inc))
        d = -np.arange(1, nsteps + 1) * inc
        ra = fe.run(d, verbose=False)
        arr_a = np.array(ra)
        imin = int(np.argmin(arr_a[:, 1]))
        Pa = float(arr_a[imin, 1])
        da = float(arr_a[imin, 0])
        ta = time.time() - t0
        curves[(c, nx, ny, 'active')] = (arr_a[:, 0], arr_a[:, 1])
        for dd, PP in ra:
            curves_rows.append((c, nx, ny, 'active', dd, PP))
        print(f"c={c:.1f} mesh {nx:2d}x{ny:2d} ACTIVE  Pmin={Pa:8.4f} at disp={da:+.4f}  "
              f"({ta:.2f}s)  theory c={c}: {P_act_c0 - 2*c*H*np.sqrt(Ka):.4f}")

        # ---- passive: separate analysis from initial state, positive displacement ----
        t0 = time.time()
        fe = FE(nx=nx, ny=ny, L=L, H=H, E=20000.0, nu=0.3, phi=phi,
                c=c, gamma=gamma, K0=0.5)
        d = np.arange(1, 41) * 0.01
        rp = fe.run(d, verbose=False)
        arr_p = np.array(rp)
        imax = int(np.argmax(arr_p[:, 1]))
        Pp = float(arr_p[imax, 1])
        dp = float(arr_p[imax, 0])
        tp = time.time() - t0
        curves[(c, nx, ny, 'passive')] = (arr_p[:, 0], arr_p[:, 1])
        for dd, PP in rp:
            curves_rows.append((c, nx, ny, 'passive', dd, PP))
        print(f"c={c:.1f} mesh {nx:2d}x{ny:2d} PASSIVE Pmax={Pp:8.4f} at disp={dp:+.4f}  "
              f"({tp:.2f}s)  theory c={c}: {P_pas_c0 + 2*c*H*np.sqrt(Kp):.4f}")

        summary["runs"].append({
            "cohesion_kPa": c,
            "nx": nx, "ny": ny,
            "element_size_m": [L / nx, H / ny],
            "thrust_active_kN_per_m": Pa,
            "active_displacement_at_min_m": da,
            "thrust_passive_kN_per_m": Pp,
            "passive_displacement_at_max_m": dp,
            "runtime_s": {"active": ta, "passive": tp},
        })

with open(os.path.join(os.path.dirname(os.path.abspath(__file__)),
                       'results_summary.json'), 'w') as f:
    json.dump(summary, f, indent=2)

with open(os.path.join(os.path.dirname(os.path.abspath(__file__)),
                       'results_curves.csv'), 'w', newline='') as f:
    w = csv.writer(f)
    w.writerow(['cohesion_kPa', 'nx', 'ny', 'analysis', 'wall_displacement_m', 'thrust_kN_per_m'])
    for row in curves_rows:
        w.writerow(row)

# ---- plot convergence curves for c=0 ----
fig, axes = plt.subplots(1, 2, figsize=(10, 4.2))
colors = ['tab:blue', 'tab:orange', 'tab:green', 'tab:red']
for (nx, ny), col in zip(meshes, colors):
    xa, ya = curves[(0.0, nx, ny, 'active')]
    axes[0].plot(-xa, ya, lw=1.4, color=col, label=f'{nx}x{ny} Q4')
    xp, yp = curves[(0.0, nx, ny, 'passive')]
    axes[1].plot(xp, yp, lw=1.4, color=col, label=f'{nx}x{ny} Q4')
axes[0].axhline(P_act_c0, color='k', ls='--', lw=1, label='Rankine $K_a$ = 75 kN/m')
axes[0].set_xlabel('Wall displacement away from soil, $-\\delta$ (m)')
axes[0].set_ylabel('Horizontal thrust (kN/m)')
axes[0].set_title('Active (smooth wall, H=5 m)')
axes[0].grid(alpha=0.3); axes[0].legend(fontsize=8)
axes[1].axhline(P_pas_c0, color='k', ls='--', lw=1, label='Rankine $K_p$ = 675 kN/m')
axes[1].set_xlabel('Wall displacement into soil, $\\delta$ (m)')
axes[1].set_ylabel('Horizontal thrust (kN/m)')
axes[1].set_title('Passive (smooth wall, H=5 m)')
axes[1].grid(alpha=0.3); axes[1].legend(fontsize=8)
fig.tight_layout()
fig.savefig(os.path.join(os.path.dirname(os.path.abspath(__file__)),
                         'thrust_curves.png'), dpi=160)
print('saved results_summary.json, results_curves.csv, thrust_curves.png')
