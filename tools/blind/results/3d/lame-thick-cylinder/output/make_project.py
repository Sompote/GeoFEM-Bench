"""Write a Tellus3D project for the Lame half-cylinder (plane strain, axis along y).
usage: make_project.py NT L NY element_size out.tellus3d"""
import math, json, sys, copy
NT, L, NY, h, out = int(sys.argv[1]), float(sys.argv[2]), int(sys.argv[3]), float(sys.argv[4]), sys.argv[5]
a, b, p = 1.0, 3.0, 100.0
NO = int(sys.argv[6]) if len(sys.argv) > 6 else 48
tmpl = json.load(open('/home/agent3d/runs/lame-thick-cylinder/app/output/test.tellus3d'))
m = copy.deepcopy(tmpl)
dth = math.pi / NT
th_load = [-math.pi/2 + (k+0.5)*dth for k in range(NT)]
r = lambda v: round(v, 7)
outer = [[r(b*math.sin(math.pi/2*i/NO)), r(b*math.cos(math.pi/2*i/NO))] for i in range(0, NO+1)]  # x from 0 to 3
inner = [[0.0, a]] + sorted([[r(a*math.cos(t)), r(a*math.sin(t))] for t in th_load if t > 0]) + [[a, 0.0]]
inner_full = inner + [[b, 0.0]]
plan = [[0, 0], [b, 0], [b, L], [0, L]]
up = {"name": "Upper", "min": [0, 0, 0], "max": [b, L, b], "material": 2, "plan": plan,
      "top": {"section": {"along": "x", "points": outer}},
      "bottom": {"section": {"along": "x", "points": inner_full}}}
lo = {"name": "Lower", "min": [0, 0, -b], "max": [b, L, 0], "material": 2, "plan": plan,
      "top": {"section": {"along": "x", "points": [[x, -z] for x, z in inner_full]}},
      "bottom": {"section": {"along": "x", "points": [[x, -z] for x, z in outer]}}}
for k in list(tmpl['volumes'][0].keys()):
    if k not in up: up[k] = tmpl['volumes'][0][k]; lo[k] = tmpl['volumes'][0][k]
m['volumes'] = [up, lo]
m['extent'] = [0, 0, b, L]
m['element_size'] = h
m['sides'] = {'x_min': 'normal', 'x_max': 'free', 'y_min': 'normal', 'y_max': 'normal', 'bottom': 'fixed'}
dy = L / NY
F = p * a * dth * dy
m['loads'] = [{"name": f"P{k}_{j}", "geom": {"kind": "point", "at": [r(a*math.cos(t)), r((j+0.5)*dy), r(a*math.sin(t))]},
               "dir": [math.cos(t), 0.0, math.sin(t)]} for k, t in enumerate(th_load) for j in range(NY)]
m['initial']['volumes_on'] = [True, True]
m['initial']['head'] = -10.0
ph = m['phases'][0]
ph['volumes_on'] = [True, True]; ph['head'] = -10.0; ph['name'] = 'Internal pressure'
ph['loads'] = [[True, F] for _ in m['loads']]
json.dump(m, open(out, 'w'), indent=1)
print(len(m['loads']), 'loads, F =', F, 'sum radial-x =', sum(F*math.cos(t) for t in th_load)*NY)
