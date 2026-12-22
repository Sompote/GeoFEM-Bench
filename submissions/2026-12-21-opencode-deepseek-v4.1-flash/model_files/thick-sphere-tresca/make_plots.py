import json
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import axisym_fem as af

# load convergence data
d = json.load(open('output/convergence.json'))
keys = ['16x8', '24x12', '32x16', '48x24', '64x32']
deltas = np.array(d['delta'])
p_all = np.array([d['meshes'][k]['p'] for k in keys])
h2 = np.array(d['h2'])
p_quad = np.array([np.polyfit(h2, p_all[:, j], 2)[2] for j in range(len(deltas))])
exact = 4.0 * af.cu * np.log(2.0)

# pressure-displacement
plt.figure(figsize=(7.2, 4.8))
colors = plt.cm.viridis(np.linspace(0.05, 0.85, len(keys)))
labels = ['16x8', '24x12', '32x16', '48x24', '64x32']
for c, k in zip(colors, keys):
    plt.plot(d['meshes'][k]['delta'], d['meshes'][k]['p'], '-o', ms=2.5,
             lw=1.2, color=c, label=f'Axisym. Q4 mesh {k}')
plt.plot(deltas, p_quad, 'k-', lw=2.2, label='Extrapolation $h\\to 0$ (quadratic in $h^2$)')
plt.axhline(exact, color='r', ls='--', lw=1.3,
            label=r'$4c_u\ln(b/a)=%.2f$ kPa' % exact)
plt.xlabel('Prescribed inner-boundary radial displacement $\\delta$ (m)')
plt.ylabel('Internal pressure $p$ (kPa)')
plt.title('Thick spherical shell: internal pressure vs. inner displacement')
plt.grid(True, alpha=0.3)
plt.legend(fontsize=7.8, loc='lower right')
plt.tight_layout()
plt.savefig('output/pressure_displacement.png', dpi=160)
plt.close()

# mesh convergence at delta = 0.05
idx = int(np.argmin(np.abs(deltas - 0.05)))
fit = np.polyfit(h2, p_all[:, idx], 2)
hh = np.linspace(0, h2.max()*1.05, 100)
plt.figure(figsize=(5.8, 4.3))
plt.plot(h2, p_all[:, idx], 'o', ms=7, color='tab:blue', label='FE solutions')
plt.plot(hh, np.polyval(fit, hh), '-', color='tab:blue', lw=1.3,
         label='fit $p=p_0+c_2 h^2+c_4 h^4$')
plt.plot([0], [fit[2]], 'r*', ms=14, label='extrapolated $p_0=%.2f$ kPa' % fit[2])
plt.axhline(exact, color='k', ls=':', lw=1.2, label='$4c_u\\ln(b/a)=%.2f$ kPa' % exact)
plt.xlim(left=0)
plt.xlabel('$(1/n_\\rho)^2$')
plt.ylabel('Pressure at $\\delta=0.05$ m (kPa)')
plt.title('Mesh convergence and Richardson extrapolation')
plt.grid(True, alpha=0.3)
plt.legend(fontsize=8)
plt.tight_layout()
plt.savefig('output/mesh_convergence.png', dpi=160)
plt.close()

# stress profile from high-resolution 1D spherically symmetric radial check
from radial_check import radial_run
rad = radial_run(ne=800, delta_max=0.05, nsteps=25, verbose=False)
rho_s = rad['RG']
sig_rad = rad['sig']
sr = sig_rad[:, 0]
st = sig_rad[:, 1]
diff = st - sr
order = np.argsort(rho_s)
rho_s = rho_s[order]; sr = sr[order]; st = st[order]; diff = diff[order]
bins = np.linspace(1.0, 2.0, 41)
xc = 0.5*(bins[:-1] + bins[1:])
def bavg(v):
    idxb = np.digitize(rho_s, bins) - 1
    out = np.full(len(xc), np.nan)
    for k in range(len(xc)):
        sel = idxb == k
        if np.any(sel): out[k] = np.mean(v[sel])
    return out
sr_b = bavg(sr); diff_b = bavg(diff); st_b = bavg(st)
sr_ex = -2.0*af.sig_y*np.log(2.0/xc)
st_ex = sr_ex + af.sig_y

fig, axes = plt.subplots(1, 2, figsize=(10.2, 4.0))
ax = axes[0]
ax.plot(xc, sr_b, 'o-', ms=3, lw=1.2, label='FE $\\sigma_{\\rho\\rho}$')
ax.plot(xc, st_b, 's-', ms=3, lw=1.2, label='FE $\\sigma_{\\theta\\theta}$')
ax.plot(xc, sr_ex, 'k--', lw=1.2, label='limit-analysis $\\sigma_{\\rho\\rho}$')
ax.plot(xc, st_ex, 'k:', lw=1.2, label='limit-analysis $\\sigma_{\\theta\\theta}$')
ax.set_xlabel('Spherical radius $\\rho=r$ (m)')
ax.set_ylabel('Stress (kPa)')
ax.set_title('Stress profile at $\\delta=0.05$ m (800 radial elements)')
ax.grid(True, alpha=0.3); ax.legend(fontsize=7.5)
ax = axes[1]
ax.plot(xc, diff_b, 'o-', ms=3, lw=1.2, label='FE $\\sigma_{\\theta}-\\sigma_{\\rho}$')
ax.axhline(af.sig_y, color='r', ls='--', lw=1.2,
           label='yield $2c_u=%.0f$ kPa' % af.sig_y)
ax.set_xlabel('Spherical radius $\\rho=r$ (m)')
ax.set_ylabel('Principal stress difference (kPa)')
ax.set_title('Yield saturation across shell')
ax.set_ylim(0, 130)
ax.grid(True, alpha=0.3); ax.legend(fontsize=7.5)
plt.tight_layout()
plt.savefig('output/stress_profile.png', dpi=160)
plt.close()
print('quad extrapolated plateau (delta>=0.032):',
      np.mean(p_quad[deltas >= 0.032]),
      'std:', np.std(p_quad[deltas >= 0.032]))
print('exact 4cu ln2 =', exact)
print('radial p final:', rad['hist'][-1])
