"""Build polygon and point-load data for the Lame half-cylinder model (Tellus3D)."""
import math, json, sys
a, b, p = 1.0, 3.0, 100.0
NT = int(sys.argv[1]) if len(sys.argv) > 1 else 36   # load points over 180 deg
L  = float(sys.argv[2]) if len(sys.argv) > 2 else 0.25
NY = int(sys.argv[3]) if len(sys.argv) > 3 else 2
NO = 48  # outer arc segments per quarter
dth = math.pi / NT
th_load = [-math.pi/2 + (k+0.5)*dth for k in range(NT)]
r6 = lambda v: round(v, 7)
# upper quarter (z>=0): (a,0)->(b,0)-> outer arc -> (0,b)->(0,a)-> inner arc down
outer = [[r6(b*math.cos(math.pi/2*i/NO)), r6(b*math.sin(math.pi/2*i/NO))] for i in range(1, NO)]
inner_up = [[r6(a*math.cos(t)), r6(a*math.sin(t))] for t in sorted([t for t in th_load if t > 0], reverse=True)]
upper = [[a, 0], [b, 0]] + outer + [[0, b], [0, a]] + inner_up
lower = [[x, -z] for x, z in upper]
dy = L / NY
ys = [(j+0.5)*dy for j in range(NY)]
F = p * a * dth * dy
loads = []
for t in th_load:
    for y in ys:
        loads.append({"name": f"P_{math.degrees(t):+.2f}_{y:.4f}",
                      "geom": {"kind": "point", "at": [r6(a*math.cos(t)), r6(y), r6(a*math.sin(t))]},
                      "dir": [math.cos(t), 0.0, math.sin(t)]})
print(json.dumps({"upper": upper, "lower": lower, "loads": loads, "F": F,
                  "phase_loads": [[True, F]]*len(loads)}))
