#!/usr/bin/env python3
"""Make result figures from saved FE runs."""
import os
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.tri as mtri

OUT = os.path.dirname(os.path.abspath(__file__))
RUNS = os.path.join(OUT, 'runs')

runs = [
    ('coarse L=10 m (952 Q4)', 'coarse_L10.npz', '#888888', '-'),
    ('medium L=10 m (3150 Q4)', 'med_L10_reg05.npz', '#1f77b4', '-'),
    ('fine L=10 m (6624 Q4)', 'fine_L10.npz', '#2ca02c', '-'),
    ('coarse L=14 m (1064 Q4)', 'coarse_L14.npz', '#cccccc', '--'),
    ('medium L=14 m (3850 Q4)', 'med_L14.npz', '#ff7f0e', '--'),
    ('fine L=14 m (7546 Q4)', 'fine_L14.npz', '#d62728', '--'),
]

plt.figure(figsize=(7.0, 4.5))
for label, fn, color, ls in runs:
    path = os.path.join(RUNS, fn)
    if not os.path.exists(path):
        continue
    d = np.load(path)
    dl = d['deltas']
    q = d['q']
    plt.plot(dl, q, color=color, ls=ls, lw=1.8, label=label)
plt.axhline((2 + np.pi) * 50.0, color='k', ls=':', lw=1.2,
            label=r'Classical Prandtl $(2+\pi)c_u$ = 257.1 kPa')
plt.xlabel('Footing settlement $\\delta$ (m)')
plt.ylabel('Average bearing pressure $q$ (kPa)')
plt.title('Load-displacement response, smooth rigid strip footing')
plt.xlim(0, 0.305)
plt.ylim(0, 285)
plt.grid(alpha=0.25)
plt.legend(fontsize=7.5, loc='lower right')
plt.tight_layout()
plt.savefig(os.path.join(OUT, 'load_displacement.png'), dpi=200)
plt.close()

# mesh convergence plot using plateau averages (delta >= 0.20 m)
pts = []
for label, fn, color, ls in runs:
    path = os.path.join(RUNS, fn)
    if not os.path.exists(path):
        continue
    d = np.load(path)
    dl = d['deltas']
    q = d['q']
    Ne = d['conn'].shape[0]
    qplat = q[dl >= 0.20].mean()
    L = 10.0 if 'L=10' in label else 14.0
    pts.append((Ne, qplat, L, color, label))

plt.figure(figsize=(6.0, 4.0))
for L, marker, base in [(10.0, 'o', '#1f77b4'), (14.0, 's', '#d62728')]:
    p = [x for x in pts if x[2] == L]
    if not p:
        continue
    p = sorted(p, key=lambda x: x[0])
    plt.plot([x[0] for x in p], [x[1] for x in p], marker=marker,
             color=base, lw=1.5, label=f'L = {L:.0f} m')
    for x in p:
        plt.annotate(f'{x[1]:.1f}', (x[0], x[1]), textcoords='offset points',
                     xytext=(4, 5), fontsize=7, color=base)
plt.axhline((2 + np.pi) * 50.0, color='k', ls=':', lw=1.2)
plt.xlabel('Number of Q4 elements')
plt.ylabel('Plateau bearing pressure (kPa)')
plt.title('Mesh and domain-size convergence')
plt.grid(alpha=0.25)
plt.legend(fontsize=8)
plt.tight_layout()
plt.savefig(os.path.join(OUT, 'mesh_convergence.png'), dpi=200)
plt.close()

# deformed mesh + plastic zone from the finest L=14 run (fall back to fine L=10)
for fn in ['fine_L14.npz', 'fine_L10.npz', 'med_L14.npz', 'med_L10.npz']:
    path = os.path.join(RUNS, fn)
    if os.path.exists(path):
        break
d = np.load(path)
X = d['X']; Y = d['Y']; conn = d['conn']; disp = d['d']; sig = d['sig']
# nodal displacement
ux = disp[0::2]; uy = disp[1::2]
# element centre and average max-min principal stress (Tresca measure) over 4 GPs
xc = X[conn].mean(axis=1); yc = Y[conn].mean(axis=1)
sxx = sig[:, :, 0].mean(axis=1)
syy = sig[:, :, 1].mean(axis=1)
szz = sig[:, :, 2].mean(axis=1)
sxy = sig[:, :, 3].mean(axis=1) / np.sqrt(2.0)
mid = 0.5 * (sxx + syy)
rad = np.sqrt((0.5 * (sxx - syy)) ** 2 + sxy ** 2)
lmax = mid + rad
lmin = mid - rad
pall = np.sort(np.stack([lmax, lmin, szz], axis=1), axis=1)
tresca = pall[:, 2] - pall[:, 0]
plastic = tresca > 0.98 * 100.0

# plot deformed mesh scaled, near footing region
scale = 10.0  # exaggerate displacement
fig, axes = plt.subplots(1, 2, figsize=(9.0, 4.3))
for ax in axes:
    ax.set_aspect('equal')
# left: vertical displacement contours via triangulation of element centres
tri = mtri.Triangulation(xc, yc)
cf = axes[0].tricontourf(tri, uy[conn].mean(axis=1) * 1000.0, levels=20, cmap='viridis')
axes[0].set_xlim(0, min(7.0, float(X.max())))
axes[0].set_ylim(0, min(5.0, float(Y.max())))
axes[0].set_title('Vertical displacement (mm), deformed scale x10')
axes[0].set_xlabel('x (m)'); axes[0].set_ylabel('y (m)')
# overlay deformed mesh lines for near region
# right: plastic zone (Tresca stress at yield) on deformed mesh
axes[1].triplot(mtri.Triangulation(xc, yc), color='0.85', lw=0.25)
axes[1].scatter(xc[plastic], yc[plastic], s=4, c='#d62728', marker='s')
axes[1].set_xlim(0, min(4.0, float(X.max())))
axes[1].set_ylim(0, min(3.5, float(Y.max())))
axes[1].set_title('Plastic zone (Tresca difference = 2$c_u$)')
axes[1].set_xlabel('x (m)'); axes[1].set_ylabel('y (m)')
plt.tight_layout()
plt.savefig(os.path.join(OUT, 'plastic_zone.png'), dpi=200)
plt.close()
print('plots written using', path)
