import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import sys
sys.path.insert(0,'output')
from mandel_solution import p_exact, P_exact, e_exact, roots, c, a, q, beta, Eeff, m, p0
from biot_convergence import run

# get fine FE fields for overlay markers
res, stuff = run(32, 32, 300.0, 'CN', verbose=False, save_fields=True)
m_fe, bu, bp, K, B, S, T, master, fields = stuff
results_fe = res

# --- Panel a: p_center history ---
t_hours = np.geomspace(0.01, 24.0, 400)
pc = np.array([p_exact(0.0, t*3600.0, 40) for t in t_hours])
Pavg = np.array([P_exact(t*3600.0, 40) for t in t_hours])
strain = np.array([e_exact(t*3600.0, 40) for t in t_hours])

fig, axes = plt.subplots(1, 3, figsize=(14, 4.2))
ax = axes[0]
ax.plot(t_hours, pc, 'b-', lw=2, label='exact semi-analytical')
pc1, e1 = results_fe[3600.0]
pc24, e24 = results_fe[86400.0]
ax.plot([1.0], [pc1], 'ro', ms=7, label='2D Biot FE (32x32, dt=300 s)')
ax.plot([24.0], [pc24], 'ro', ms=7)
ax.axhline(50.0, color='gray', ls='--', lw=1, label='initial uniform p = 50 kPa')
ax.set_xscale('log')
ax.set_xlim(0.01, 30)
ax.set_xlabel('time (hours)')
ax.set_ylabel('excess pore pressure at centre (kPa)')
ax.set_title('(a) Mandel-Cryer effect at specimen centre')
ax.grid(True, which='both', alpha=0.3)
ax.legend(fontsize=8, loc='lower left')
# mark 1h and 24h
ax.annotate(f'1 h: {pc1:.2f} kPa', xy=(1.0, pc1), xytext=(0.08, 56.0),
            arrowprops=dict(arrowstyle='->', lw=0.8), fontsize=8)
ax.annotate(f'24 h: {pc24:.2f} kPa', xy=(24.0, pc24), xytext=(3.0, 25.0),
            arrowprops=dict(arrowstyle='->', lw=0.8), fontsize=8)

# --- Panel b: pressure profiles at 1h and 24h ---
ax = axes[1]
x = np.linspace(-1, 1, 401)
for t_h, col in [(1.0, 'C0'), (24.0, 'C1')]:
    prof = np.array([p_exact(xx, t_h*3600.0, 40) for xx in x])
    ax.plot(x, prof, color=col, lw=2, label=f'exact, t={t_h:g} h')
# FE pressure along y=0 (nodes on symmetry line)
P1 = fields[3600.0][1]; P24 = fields[86400.0][1]
dofx, dofy = bp.doflocs
mask = (np.abs(dofy) < 1e-9)
order = np.argsort(dofx[mask])
ax.plot(dofx[mask][order], P1[mask][order], 'o', color='C0', ms=3, mfc='none',
        label='FE nodes, t=1 h')
ax.plot(dofx[mask][order], P24[mask][order], 'o', color='C1', ms=3, mfc='none',
        label='FE nodes, t=24 h')
ax.set_xlabel('x (m)')
ax.set_ylabel('excess pore pressure (kPa)')
ax.set_title('(b) Pore pressure across width (y=0)')
ax.grid(True, alpha=0.3)
ax.legend(fontsize=8)

# --- Panel c: vertical strain history ---
ax = axes[2]
ax.plot(t_hours[1:], strain[1:], 'b-', lw=2, label='exact semi-analytical')
ax.plot([1.0], [e1], 'ro', ms=7, label='2D Biot FE')
ax.plot([24.0], [e24], 'ro', ms=7)
ax.axhline(q/Eeff, color='gray', ls='--', lw=1, label='final drained strain')
ax.set_xlim(0, 24)
ax.set_xlabel('time (hours)')
ax.set_ylabel('vertical strain (compression positive)')
ax.set_title('(c) Vertical strain history')
ax.grid(True, alpha=0.3)
ax.legend(fontsize=8, loc='lower right')
ax.annotate(f'24 h: {e24:.5f}', xy=(24.0, e24), xytext=(10.0, 0.0068),
            arrowprops=dict(arrowstyle='->', lw=0.8), fontsize=8)

plt.tight_layout()
plt.savefig('output/mandel_results.png', dpi=160)
print('saved plot')
