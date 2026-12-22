"""Mesh convergence study for the axisymmetric thick-sphere collapse model."""
import json, time
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import axisym_fem as af

meshes = [(16, 8), (24, 12), (32, 16), (48, 24), (64, 32)]
delta_max = 0.06
nsteps = 30
results = {}
for nr, nph in meshes:
    t0 = time.time()
    out = af.run_elastoplastic(nrho=nr, nphi=nph, delta_max=delta_max,
                               nsteps=nsteps, verbose=False)
    h = out['hist']
    key = f'{nr}x{nph}'
    results[key] = {
        'nr': nr, 'nphi': nph,
        'delta': [float(x) for x in h['delta']],
        'p': [float(x) for x in h['p']],
        'iters': [int(x) for x in h['iters']],
    }
    if (nr, nph) == meshes[-1]:
        np.savez('output/final_state_%dx%d.npz' % (nr, nph),
                 nodes=out['nodes'], elems=out['elems'], u=out['u'],
                 sig=out['sig'], eps=out['eps'], epsp=out['epsp'],
                 delta=np.array(h['delta']), p=np.array(h['p']))
    print(f'{key}: {time.time()-t0:.2f}s  p(end)={h["p"][-1]:.4f}  '
          f'max_iters={max(h["iters"])}')

# Richardson extrapolation in h^2 = (1/nr)^2 for each delta using all meshes
deltas = np.array(results['16x8']['delta'])
p_all = np.array([results[k]['p'] for k in results])
h2 = np.array([(1.0 / results[k]['nr'])**2 for k in results])
coefs = np.polyfit(h2, p_all, 1)  # [slope, intercept] per delta
p_extrap = coefs[1, :]
print('\nExtrapolated (h->0) pressure at selected deltas:')
for i in range(len(deltas)):
    if i % 5 == 4 or i == len(deltas)-1:
        print(f'  delta={deltas[i]:.4f}  p_extrap={p_extrap[i]:.4f}  '
              f'p_finest={p_all[-1,i]:.4f}')

out_json = {
    'meshes': results,
    'h2': h2.tolist(),
    'p_extrap': p_extrap.tolist(),
    'delta': deltas.tolist(),
}
with open('output/convergence.json', 'w') as f:
    json.dump(out_json, f, indent=1)

# ---- plot pressure vs displacement
plt.figure(figsize=(7.0, 4.6))
colors = plt.cm.viridis(np.linspace(0.05, 0.85, len(meshes)))
for c, (nr, nph) in zip(colors, meshes):
    key = f'{nr}x{nph}'
    plt.plot(results[key]['delta'], results[key]['p'], '-o', ms=2.5,
             lw=1.2, color=c, label=f'Axisym. Q4 mesh {nr}x{nph} (thickness x arc)')
plt.plot(deltas, p_extrap, 'k-', lw=2.2, label='Richardson extrap. $h\\to0$')
plt.axhline(4*af.cu*np.log(2.0), color='r', ls='--', lw=1.3,
            label=r'$4 c_u \ln(b/a)=%.2f$ kPa' % (4*af.cu*np.log(2.0)))
plt.xlabel('Prescribed inner-boundary radial displacement $\\delta$ (m)')
plt.ylabel('Internal pressure $p$ (kPa)')
plt.title('Thick spherical shell: pressure vs. inner displacement')
plt.grid(True, alpha=0.3)
plt.legend(fontsize=7.5)
plt.tight_layout()
plt.savefig('output/pressure_displacement.png', dpi=160)
plt.close()

# ---- convergence at fixed delta (plateau ~0.05 m)
idx = int(np.argmin(np.abs(deltas - 0.05)))
plt.figure(figsize=(5.6, 4.2))
plt.plot(h2, p_all[:, idx], 'o-', color='tab:blue', label='FE pressure')
p0 = p_extrap[idx]
plt.plot([0.0], [p0], 'r*', ms=12, label=f'extrapolated = {p0:.2f} kPa')
plt.axhline(4*af.cu*np.log(2.0), color='k', ls=':', lw=1.0,
            label='exact limit = 138.63 kPa')
plt.xlim(left=0)
plt.xlabel('$(1/n_\\rho)^2$')
plt.ylabel('Pressure at $\\delta=%.2f$ m (kPa)' % deltas[idx])
plt.grid(True, alpha=0.3)
plt.legend(fontsize=8)
plt.tight_layout()
plt.savefig('output/mesh_convergence.png', dpi=160)
plt.close()
print('\nExtrapolated plateau (avg over delta>=0.045):',
      np.mean(p_extrap[deltas >= 0.045]),
      'median:', np.median(p_extrap[deltas >= 0.045]))
