"""Convergence study, analytical verification and plots for the undrained MCC test."""
import json
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from mcc_driver import (run, LAM, KAP, M, NU, P0, SIG3_TOT)

# Analytical critical state
x_f = 0.5 ** ((LAM - KAP) / LAM)
pf_ex = P0 * x_f
qf_ex = M * pf_ex
uf_ex = SIG3_TOT - pf_ex * (1.0 - M / 3.0)

print('Analytical: p_f=%.8f q_f=%.8f u_f=%.8f p_cf=%.8f'
      % (pf_ex, qf_ex, uf_ex, 2.0 * pf_ex))

# Convergence study: number of strain increments to eps_1 = 0.30
rows = []
for n in [100, 200, 400, 800, 1600, 3200]:
    res = run(nsteps=n, eps1_max=0.30)
    q_f, u_f, p_f = res['q'][-1], res['u'][-1], res['p'][-1]
    rows.append((n, p_f, q_f, u_f,
                 abs(q_f - qf_ex), abs(u_f - uf_ex),
                 np.max(np.abs(res['q']**2 + M**2 * res['p'] * (res['p'] - res['pc'])))))
    print('n=%5d  p_f=%.6f  q_f=%.6f  u_f=%.6f  |dq|=%.2e  |du|=%.2e  max|f|=%.2e'
          % rows[-1])

with open('convergence.csv', 'w') as fh:
    fh.write('nsteps,p_f,q_f,u_f,abs_err_q,abs_err_u,max_yield_residual\n')
    for r in rows:
        fh.write(','.join('%g' % v for v in r) + '\n')

# Time-step convergence at an intermediate stage (eps_1 = 0.10, not yet at CS)
ref10 = run(nsteps=4000, eps1_max=0.10)
print('\nConvergence at eps1=0.10 (reference n=4000: q=%.6f, u=%.6f)'
      % (ref10['q'][-1], ref10['u'][-1]))
with open('convergence_intermediate.csv', 'w') as fh:
    fh.write('nsteps,step_size,q,u,dq,du\n')
    for n in [10, 20, 40, 80, 160, 320, 640, 1280]:
        r = run(nsteps=n, eps1_max=0.10)
        row = (n, 0.10 / n, r['q'][-1], r['u'][-1],
               r['q'][-1] - ref10['q'][-1], r['u'][-1] - ref10['u'][-1])
        fh.write(','.join('%g' % v for v in row) + '\n')
        print('n=%5d  q=%.6f  u=%.6f  dq=%+.3e  du=%+.3e'
              % (n, row[2], row[3], row[4], row[5]))

# Reference fine run for plots
fine = run(nsteps=4000, eps1_max=0.30)

# Analytical stress path in p'-q plane:
# p_c(p') = P0 * (p'/P0)^(-KAP/(LAM-KAP)), q = M sqrt(p' (p_c - p'))
p_path = np.linspace(P0, pf_ex, 400)
pc_path = P0 * (p_path / P0) ** (-KAP / (LAM - KAP))
q_path = M * np.sqrt(np.maximum(p_path * (pc_path - p_path), 0.0))
# check invariant on numerical path
inv = fine['pc'] * fine['p'] ** (KAP / (LAM - KAP))
inv_ex = P0 ** (1.0 + KAP / (LAM - KAP))
print('Path invariant max relative deviation:', np.max(np.abs(inv / inv_ex - 1.0)))

fig, ax = plt.subplots(1, 3, figsize=(13.5, 4.2))

# (a) stress-strain
ax[0].plot(fine['eps_q'] * 100, fine['q'], 'b-', lw=2, label='MCC driver')
ax[0].axhline(qf_ex, color='k', ls='--', lw=1, label=f'critical state q={qf_ex:.2f} kPa')
ax[0].set_xlabel('axial strain $\\varepsilon_1$ (%)')
ax[0].set_ylabel('deviator stress $q$ (kPa)')
ax[0].set_title('(a) Deviator stress vs axial strain')
ax[0].grid(True, alpha=0.3)
ax[0].legend(fontsize=8)

# (b) stress path
ax[1].plot(fine['p'], fine['q'], 'b-', lw=2, label='MCC driver')
ax[1].plot(p_path, q_path, 'r--', lw=1, label='analytical path')
ax[1].plot([0, P0], [0, M * P0], 'k:', lw=1, label='CSL $q=Mp\'$')
ax[1].plot([pf_ex, pf_ex], [0, qf_ex], 'g--', lw=1)
ax[1].plot(pf_ex, qf_ex, 'go', ms=6, label=f'CS ({pf_ex:.1f}, {qf_ex:.1f})')
ax[1].set_xlim(0, 210)
ax[1].set_ylim(0, 150)
ax[1].set_xlabel("mean effective stress $p'$ (kPa)")
ax[1].set_ylabel("deviator stress $q$ (kPa)")
ax[1].set_title("(b) Effective stress path")
ax[1].grid(True, alpha=0.3)
ax[1].legend(fontsize=8)

# (c) excess pore pressure
ax[2].plot(fine['eps_q'] * 100, fine['u'], 'b-', lw=2, label='MCC driver')
ax[2].axhline(uf_ex, color='k', ls='--', lw=1, label=f'critical state u={uf_ex:.2f} kPa')
ax[2].set_xlabel('axial strain $\\varepsilon_1$ (%)')
ax[2].set_ylabel('excess pore pressure $u$ (kPa)')
ax[2].set_title('(c) Excess pore pressure vs axial strain')
ax[2].grid(True, alpha=0.3)
ax[2].legend(fontsize=8)

fig.tight_layout()
fig.savefig('mcc_undrained_results.png', dpi=160)

# Save final results
out = {
    'p_f': float(fine['p'][-1]),
    'q_f': float(fine['q'][-1]),
    'u_f': float(fine['u'][-1]),
    'pc_f': float(fine['pc'][-1]),
    'analytical': {'p_f': pf_ex, 'q_f': qf_ex, 'u_f': uf_ex},
}
with open('results_summary.json', 'w') as fh:
    json.dump(out, fh, indent=2)
print(json.dumps(out, indent=2))
