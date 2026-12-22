"""Make a schematic of the FE model and a zoom of the graded Q8 mesh."""
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, FancyArrowPatch
import fe_model as fm

# Rebuild finest mesh for plotting mesh lines
mesh = fm.build_mesh(L=10.0, D=10.0, n_in=20, n_side=30, ny=54, p_side=1.4, p_y=1.4)
coords = mesh['coords']; conn = mesh['conn']

fig, axes = plt.subplots(1, 2, figsize=(11, 4.5))
# ---- left: schematic ----
ax = axes[0]
ax.add_patch(Rectangle((-10, -10), 20, 10, facecolor='#e8eef5', edgecolor='k', lw=1))
ax.plot([-1, 1], [0, 0], color='#c0392b', lw=5, solid_capstyle='butt')
ax.text(0, 0.55, 'rigid rough footing B = 2 m\nH = 50 kN/m (held), V increased', ha='center', va='bottom', fontsize=9)
ax.annotate('', xy=(-1.0, 0), xytext=(-3.8, 0),
            arrowprops=dict(arrowstyle='->', lw=2, color='#c0392b'))
ax.text(-3.9, .25, 'H', color='#c0392b', fontsize=11, ha='right')
ax.annotate('', xy=(0, 0), xytext=(0, -1.9),
            arrowprops=dict(arrowstyle='->', lw=2, color='#27ae60'))
ax.text(0.25, -1.2, 'V', color='#27ae60', fontsize=11)
# boundary labels
for y in np.linspace(-9, -1, 5):
    ax.plot([-10, -9.6], [y, y], color='k', lw=1)
    ax.plot([10, 9.6], [y, y], color='k', lw=1)
for x in np.linspace(-8, 8, 9):
    ax.plot([x, x], [-10, -9.6], color='k', lw=1)
ax.text(0, -8.0, r'clay: Tresca $c_u=50$ kPa, $E=15000$ kPa, $\nu=0.49$, weightless', ha='center', fontsize=9)
ax.text(-9.7, 0.3, 'free surface', fontsize=8, rotation=0)
ax.text(-9.9, -9.8, 'fixed base ($u_x=u_y=0$)', fontsize=8)
ax.text(9.7, -9.8, 'rollers $u_x=0$', fontsize=8, ha='right')
ax.set_xlim(-11, 11); ax.set_ylim(-10.8, 2.2); ax.set_aspect('equal')
ax.set_xlabel('x (m)'); ax.set_ylabel('y (m)')
ax.set_title('Model geometry and boundary conditions')
ax.grid(False)

# ---- right: mesh zoom ----
ax = axes[1]
# plot element edges for elements whose centroid in zoom window
cent = coords[conn].mean(axis=1)
mask = (cent[:, 0] > -2.6) & (cent[:, 0] < 2.6) & (cent[:, 1] > -2.3) & (cent[:, 1] < 0.1)
conn_z = conn[mask]
# edge node pairs for Q8: around perimeter corners-mids
edge_pairs = [(0, 4), (4, 1), (1, 5), (5, 2), (2, 6), (6, 3), (3, 7), (7, 0)]
for el in conn_z:
    for a, b in edge_pairs:
        ax.plot([coords[el[a], 0], coords[el[b], 0]],
                [coords[el[a], 1], coords[el[b], 1]], color='0.45', lw=0.35)
ax.plot([-1, 1], [0, 0], color='#c0392b', lw=4)
ax.set_xlim(-2.6, 2.6); ax.set_ylim(-2.3, 0.15); ax.set_aspect('equal')
ax.set_xlabel('x (m)'); ax.set_ylabel('y (m)')
ax.set_title('Graded Q8 mesh zoom near footing (finest mesh)')
fig.tight_layout()
fig.savefig('model_schematic.png', dpi=160)
print('wrote model_schematic.png')
