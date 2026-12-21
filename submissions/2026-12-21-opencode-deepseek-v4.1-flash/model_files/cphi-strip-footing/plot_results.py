import os, json
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

outdir = os.path.dirname(os.path.abspath(__file__))

def load_rows(name):
    d = np.load(os.path.join(outdir, name))
    return d['rows'], d

fig, axes = plt.subplots(1, 2, figsize=(11, 4.2))

ax = axes[0]
for name, label, ls in [
    ('res_s07.npz', 'FE L=10,H=8, 5280 el.', '-'),
    ('res_s10.npz', 'FE L=10,H=8, 11616 el.', '-'),
    ('res_b16_long.npz', 'FE L=16,H=12, 3774 el.', '--'),
    ('res_b24.npz', 'FE L=24,H=18, 3774 el.', ':'),
]:
    path = os.path.join(outdir, name)
    if not os.path.exists(path):
        continue
    rows, _ = load_rows(name)
    ax.plot(rows[:, 0], rows[:, 1], ls, lw=1.5, label=label)
qex = 212.34105
ax.axhline(qex, color='k', lw=1.2, ls='-.', label='MoC q_ult = 212.34 kPa')
ax.set_xlabel('Footing vertical displacement d (m)')
ax.set_ylabel('Average footing pressure q (kPa)')
ax.set_title('Elastoplastic FE load-displacement')
ax.grid(alpha=0.3)
ax.legend(fontsize=7)
ax.set_ylim(0, 280)

ax = axes[1]
with open(os.path.join(outdir, 'moc_results.json')) as fh:
    mres = json.load(fh)
tr = mres['trap_rows']
n = np.array([r['n'] for r in tr], dtype=float)
qu = np.array([r['q_ult'] for r in tr], dtype=float)
qconv = mres['q_ult']
ax.semilogx(n, qu, 'o-', label='trapezoidal characteristic integration')
rk = mres['rows']
nr = np.array([r['n'] for r in rk], dtype=float)
qr = np.array([r['q_ult'] for r in rk], dtype=float)
ax.semilogx(nr, qr, 's-', label='RK4 characteristic integration')
ax.axhline(qconv, color='k', lw=1.2, ls='-.', label=f'converged = {qconv:.3f} kPa')
ax.set_xlabel('Number of integration steps in fan (0 to pi/2)')
ax.set_ylabel('q_ult (kPa)')
ax.set_title('Method-of-characteristics convergence')
ax.grid(alpha=0.3, which='both')
ax.legend(fontsize=8)
ax.set_ylim(211.5, 212.6)

fig.tight_layout()
fig.savefig(os.path.join(outdir, 'results.png'), dpi=160)
print('saved results.png')
