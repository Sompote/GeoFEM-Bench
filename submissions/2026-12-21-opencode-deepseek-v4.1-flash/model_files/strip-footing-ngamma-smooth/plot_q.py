import json, os
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

files = []
for f, label in [
    ('q9_nx18_c0.json', 'Q9 18x24, c=0'),
    ('q9_nx18_c0_long.json', 'Q9 18x24, c=0 (long)'),
    ('q9_nx24_c0.json', 'Q9 24x32, c=0'),
    ('q9_18x24.json', 'Q9 18x24, c=0.1'),
]:
    if os.path.exists(f):
        recs = json.load(open(f))
        if isinstance(recs, dict):
            recs = recs.get('records', [])
        if recs:
            files.append((label, recs))

fig, ax = plt.subplots(figsize=(6.4, 4.2))
for label, recs in files:
    d = np.array([r['disp'] for r in recs])
    q = np.array([r['q'] for r in recs])
    # filter maybe all
    ax.plot(d, q, marker='.', ms=4, lw=1.2, label=label)
ax.set_xlabel('Footing settlement (m)')
ax.set_ylabel('Average bearing pressure q (kPa)')
ax.set_title('Smooth strip footing on sand (phi=35 deg, gamma=18 kN/m3)')
ax.grid(True, alpha=0.3)
ax.legend(fontsize=8)
ax.set_xlim(left=0)
fig.tight_layout()
fig.savefig('load_displacement.png', dpi=160)

# table of selected points
for label, recs in files:
    print(label)
    for frac in [0.25, 0.5, 0.75, 1.0]:
        idx = int(round(frac * (len(recs) - 1)))
        r = recs[idx]
        print(f"  disp={r['disp']:.4f} q={r['q']:.2f} conv={r['converged']} it={r['it']}")
