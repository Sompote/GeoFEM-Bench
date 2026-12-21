import numpy as np, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import os
here = os.path.dirname(os.path.abspath(__file__))
d = np.load(os.path.join(here, 'final_final.npz'))
hist = d['history']
day, surf, s3, s6 = hist[:,0], hist[:,1], hist[:,2], hist[:,3]
zc, eps = d['zc'], d['eps_mean']
dz = 0.25

fig, ax = plt.subplots(1, 2, figsize=(11, 4.2))
ax[0].plot(day, surf, '-o', ms=3, label='surface (z=0)')
ax[0].plot(day, s3, '-s', ms=3, label='z = -3 m')
ax[0].plot(day, s6, '^-', ms=3, label='z = -6 m')
ax[0].set_xlabel('time (days)')
ax[0].set_ylabel('settlement (m)')
ax[0].set_title('Settlement at centre vs time')
ax[0].grid(alpha=0.3); ax[0].legend()
ax[1].plot(eps, zc, '-', lw=1.5, label='vertical strain')
ax[1].set_xlabel('vertical strain (-)')
ax[1].set_ylabel('elevation z (m)')
ax[1].set_title('Vertical strain profile at 145 days')
for zb in [-1,-8.5,-10.5,-13,-18]:
    ax[1].axhline(zb, color='gray', lw=0.5, ls='--')
ax[1].grid(alpha=0.3)
ax[1].legend()
plt.tight_layout()
plt.savefig(os.path.join(here, 'results_plot.png'), dpi=150)

# displacement profile at 145 d
disp_center = np.array([np.sum(eps[k+1:])*dz + 0.5*eps[k]*dz for k in range(len(zc))])
zplot = np.concatenate([[0.0], zc, [-18.0]])
dplot = np.concatenate([[hist[-1,1]], disp_center, [0.0]])
fig2, ax2 = plt.subplots(figsize=(4.4,4.4))
ax2.plot(dplot, zplot, 'o-', ms=2)
ax2.set_xlabel('settlement (m)')
ax2.set_ylabel('elevation z (m)')
ax2.set_title('Settlement profile at 145 days')
ax2.grid(alpha=0.3)
plt.tight_layout()
plt.savefig(os.path.join(here, 'displacement_profile.png'), dpi=150)
print('saved plots')
