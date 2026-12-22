import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

d = np.load('last_state_final.npz')
z = d['zprof']
u = d['deflect'] * 1000.0  # mm, positive towards excavation
depth = -z
i = np.argmax(u)
# quadratic fit around peak for smooth max location
sel = slice(max(0, i-5), min(len(z), i+6))
coef = np.polyfit(z[sel], u[sel], 2)
zv = -coef[1]/(2*coef[0])
uv = np.polyval(coef, zv)
print('node max', u[i], 'at depth', depth[i], 'poly max', uv, 'at depth', -zv)

# save CSV
np.savetxt('wall_profile_final.csv', np.column_stack((depth, u)),
           delimiter=',', header='depth_m,deflection_towards_excavation_mm', comments='')

fig, ax = plt.subplots(figsize=(5.0, 7.0))
ax.plot(u, depth, 'b-', lw=2, label='Final excavation (stage 8)')
ax.axhline(1.5, color='0.7', ls='--', lw=0.8)
ax.axhline(7.5, color='0.7', ls='--', lw=0.8)
ax.axhline(12.5, color='0.7', ls='--', lw=0.8)
ax.axhline(21.0, color='0.7', ls='--', lw=0.8)
ax.plot([uv], [-zv], 'ro', ms=5, label=f'max {uv:.2f} mm at {(-zv):.2f} m')
ax.set_xlabel('Wall lateral deflection towards excavation (mm)')
ax.set_ylabel('Depth below ground surface (m)')
ax.invert_yaxis()
ax.set_title('Diaphragm wall deflection at IN4 section (plane strain)')
ax.grid(True, alpha=0.3)
ax.legend(fontsize=8)
fig.tight_layout()
fig.savefig('wall_deflection.png', dpi=180)
print('saved wall_deflection.png and wall_profile_final.csv')

# optional stage history plot from fine run if available
hz = d.get('hist_z')
hp = d.get('hist_prof')
if hz is not None and hp is not None:
    hz = hz[0]
    fig2, ax2 = plt.subplots(figsize=(5.0, 7.0))
    for idx in [0, 1, 7, 12, 21]:
        if idx < len(hp):
            ax2.plot(hp[idx]*1000.0, -hz, lw=1, label=f'step {idx+1}')
    ax2.invert_yaxis(); ax2.set_xlabel('deflection (mm)'); ax2.set_ylabel('depth (m)')
    ax2.grid(True, alpha=0.3); ax2.legend(fontsize=7)
    fig2.tight_layout(); fig2.savefig('wall_history.png', dpi=160)
    print('saved wall_history.png')
