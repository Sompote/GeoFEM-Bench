#!/usr/bin/env python3
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

plt.rcParams.update({'font.size': 10})

fig, axes = plt.subplots(1, 2, figsize=(10, 4.2))

# (a) Elastoplastic FE load-settlement
ax = axes[0]
for fname, label, ls in [
    ('fe_coarse_history.csv', 'coarse (1296 el.)', '-'),
    ('fe_medium_history.csv', 'medium (2916 el.)', '--'),
    ('fe_fine_history.csv', 'fine (4900 el.)', ':'),
]:
    d = np.loadtxt(fname, delimiter=',', skiprows=1)
    ax.plot(100 * d[:, 0] / 2.0, d[:, 1], ls, lw=1.6, label=label)
# c=0 fine on same plot
d = np.loadtxt('fe_fine_c0_history.csv', delimiter=',', skiprows=1)
ax.plot(100 * d[:, 0] / 2.0, d[:, 1], '-.', lw=1.4, label='fine, c=0')
ax.axhline(271.0, color='k', lw=1.0, alpha=0.7, label=r'$q_{ult}$ adopted (~271 kPa)')
ax.set_xlabel(r'settlement / footing width  $s/B$ (%)')
ax.set_ylabel('average footing pressure $q$ (kPa)')
ax.set_title('(a) Elastoplastic FE push (c=0.2 kPa except noted)')
ax.set_xlim(0, 4)
ax.set_ylim(0, 460)
ax.grid(alpha=0.3)
ax.legend(fontsize=8, loc='lower right')

# (b) Upper-bound limit analysis mesh/cone convergence
ax = axes[1]
h = np.array([0.125, 0.0625, 0.041667, 0.03125, 0.025])
q_raw = np.array([561.17, 407.10, 364.10, 343.65, 331.28])
q_cone = np.array([525.93, 383.53, 343.28, 324.3, 312.7])
ax.plot(h, q_raw, 'o-', label=r'$N_f=16$ (raw UB)')
ax.plot(h, q_cone, 's-', label=r'$N_f\to\infty$ cone-extrap.')
# power-law fit line
hfit = np.linspace(0, 0.07, 100)
Q = 271.5; p = 1.10
C = (324.3 - Q) / (0.03125 ** p)
ax.plot(hfit[1:], Q + C * hfit[1:] ** p, '--', color='gray',
        label=r'$q_\infty + C h^{1.09}$')
ax.scatter([0], [Q], color='red', zorder=5, label=r'extrapolated $q_\infty\approx271$ kPa')
ax.set_xlabel('near-footing element size $h$ (m)')
ax.set_ylabel('upper-bound pressure $q_{ub}$ (kPa)')
ax.set_title('(b) Upper-bound limit-analysis convergence')
ax.set_xlim(0, 0.13)
ax.set_ylim(250, 590)
ax.grid(alpha=0.3)
ax.legend(fontsize=8)

plt.tight_layout()
plt.savefig('convergence.png', dpi=150)
print('wrote convergence.png')
