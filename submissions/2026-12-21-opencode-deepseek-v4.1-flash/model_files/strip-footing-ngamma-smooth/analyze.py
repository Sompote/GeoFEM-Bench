import json, os
import numpy as np

def load(f):
    if not os.path.exists(f):
        return None
    d = json.load(open(f))
    if isinstance(d, dict):
        d = d.get('records', [])
    return d

for f in ['q9_nx18_c0.json', 'q9_nx18_c0_long.json', 'q9_nx24_c0.json', 'q9_18x24.json']:
    recs = load(f)
    if not recs:
        print(f, 'missing')
        continue
    d = np.array([r['disp'] for r in recs])
    q = np.array([r['q'] for r in recs])
    conv = np.array([r['converged'] for r in recs])
    print(f, 'n', len(recs), 'dmax', d[-1], 'qmax', q.max(), 'qlast', q[-1],
          'conv', conv.sum(), '/', len(recs))
    # print value near selected settlements
    for s in [0.05, 0.075, 0.10, 0.125, 0.15, 0.2, 0.3, 0.4, 0.5, 0.6]:
        if s <= d.max() + 1e-9:
            idx = np.searchsorted(d, s)
            idx = min(idx, len(d) - 1)
            print(f'   s={s:.3f}: q={q[idx]:.2f}')
