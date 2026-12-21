#!/usr/bin/env python3
"""Plot mesh convergence of the P2 upper-bound FE limit analysis."""
import glob, json
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

files = sorted(glob.glob('output/ub_h*_K16.json'))
d = [json.load(open(f)) for f in files]
d.sort(key=lambda z: z['h'])
h = np.array([z['h'] for z in d])
p = np.array([z['p_ub'] for z in d])
exact = 174.2477796077
plt.figure(figsize=(6.0, 4.0))
plt.plot(h, p, 'o-', label='P2 upper-bound FE')
for x, y, z in zip(h, p, d):
    plt.annotate(f"h={x:g} m\n{z['elements']} el.", (x, y),
                 textcoords='offset points', xytext=(6, 6), fontsize=8)
if len(h) >= 2:
    coef = np.polyfit(h, p, min(2, len(h) - 1))
    hh = np.linspace(0, h.max()*1.05, 100)
    pp = np.polyval(coef, hh)
    plt.plot(hh, pp, '--', label=f'poly fit, h=0 → {coef[-1]:.2f} kPa')
plt.axhline(exact, color='k', ls=':', label=f'slip-line solution {exact:.2f} kPa')
plt.xlabel('mesh size h (m)')
plt.ylabel('upper-bound average footing pressure (kPa)')
plt.title('Mesh convergence, smooth strip footing + 20 kPa surcharge')
plt.grid(alpha=0.3)
plt.legend(fontsize=8, loc='best')
plt.tight_layout()
plt.savefig('output/convergence.png', dpi=160)
print('saved output/convergence.png; data:', list(zip(h.tolist(), p.tolist())))
