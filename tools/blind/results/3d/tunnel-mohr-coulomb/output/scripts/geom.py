"""Geometry generator for the Tellus3D half-model (tunnel axis along y, section in x-z).
Writes geom.json with circle section polylines (lower/upper) and the graded plan polygon."""
import json, math, sys
import numpy as np
R, zc = 3.0, 60.0
W = float(sys.argv[1]) if len(sys.argv) > 1 else 0.25   # slice thickness (m)
d = float(sys.argv[2]) if len(sys.argv) > 2 else 0.1    # plan spacing near tunnel
dth = float(sys.argv[3]) if len(sys.argv) > 3 else 5.0  # angular step of circle (deg)
# circle points by angle from crown (0) to springline (90); drop those making columns < 0.4 d wide
ths = list(np.arange(0, 90, dth)) + [90.0]
xs_c = [R*math.sin(math.radians(t)) for t in ths]
keep = [0]
for i in range(1, len(xs_c)):
    if xs_c[i] - xs_c[keep[-1]] >= 0.4*d or i == len(xs_c)-1:
        if i == len(xs_c)-1 and xs_c[i]-xs_c[keep[-1]] < 0.4*d:
            keep[-1] = i
        else:
            keep.append(i)
xs_c = [round(xs_c[i], 5) for i in keep]
lo = [[x, round(zc - math.sqrt(max(R*R - x*x, 0)), 5)] for x in xs_c]
up = [[x, round(2*zc - z, 5)] for x, z in lo]
# plan grid
g = list(np.arange(0, 7.5, d)) + list(np.arange(7.5, 12, 2.5*d)) + list(np.arange(12, 20, 5*d)) + list(np.arange(20, 60, 1.5)) + [60.0]
g = [round(x, 4) for x in g]
xs = sorted(set(xs_c) | {x for x in g if all(abs(x - c) >= 0.4*d for c in xs_c) or x == 0})
plan = [[x, 0] for x in xs] + [[x, W] for x in reversed(xs)]
json.dump({"lo": lo, "up": up, "plan": plan, "W": W}, open(sys.argv[4] if len(sys.argv) > 4 else "geom.json", "w"))
print("circle pts", len(lo), "min dx", min(np.diff(xs)), "plan pts", len(xs))
