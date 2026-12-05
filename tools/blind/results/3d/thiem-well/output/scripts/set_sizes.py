"""Set the global element size g and per-cluster sizes (clamped to [0.0625 g, 8 g])."""
import json, sys
src, dst, g, fac = sys.argv[1], sys.argv[2], float(sys.argv[3]), float(sys.argv[4])
m = json.load(open(src))
m['element_size'] = g
radii = [0.1, 0.3, 1, 3, 10, 30, 100, 300, 500]
for v in m['volumes']:
    i = int(v['name'][1:])
    want = 0.4*radii[i]*fac
    v['size'] = round(min(max(want, 0.0625*g), 8*g), 5)
json.dump(m, open(dst, 'w'))
print(dst, g, [v['size'] for v in m['volumes']][:8])
