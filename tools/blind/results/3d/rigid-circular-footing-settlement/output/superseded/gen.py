"""Generate Tellus3D project variants for the rigid circular footing benchmark.
usage: python3 gen.py base.tellus3d out.tellus3d L scale plate(0/1) [smooth(0/1)]
L      : quarter-model extent and depth [m]
scale  : multiplies all element sizes (mesh convergence study)
plate  : 1 = horizontal plate with interface under the footing (slip sheet)
"""
import json, sys, math, copy

base, out, L, scale, plate = sys.argv[1], sys.argv[2], float(sys.argv[3]), float(sys.argv[4]), int(sys.argv[5])
smooth = int(sys.argv[6]) if len(sys.argv) > 6 else 1
smooth_layer = int(sys.argv[7]) if len(sys.argv) > 7 else 0
m = json.load(open(base))
m['extent'] = [0.0, 0.0, L, L]
m['boreholes'][0].update(x=L / 2, y=L / 2, top=0.0, thicknesses=[L])

foot = [v for v in m['volumes'] if v['name'] == 'FootingBlock'][0]
n = 24  # segments of the quarter circle
foot['plan'] = [[0.0, 0.0]] + [[round(math.cos(math.pi / 2 * i / n), 6), round(math.sin(math.pi / 2 * i / n), 6)] for i in range(n + 1)]
foot['size'] = 0.1 * scale
tmpl = [v for v in m['volumes'] if v['name'] != 'FootingBlock'][0]
vols = [foot]
# nested refinement boxes (later ones lie over earlier ones)
for R, h in [(75, 6.0), (30, 2.5), (12, 1.0), (5, 0.4), (2, 0.12)]:
    if R >= L:
        continue
    m.setdefault('refine_new', []).append(dict(name=f'R{R}', min=[0.0, 0.0, -R], max=[R, R, 0.0], size=h * scale))
m['refine'] = m.pop('refine_new', [])
if smooth_layer:
    # thin, nearly incompressible layer with negligible shear stiffness under the rigid block = smooth base
    t = 0.03
    mats = m['materials']
    slip = copy.deepcopy(mats[1]); slip.update(name='SlipLayer', e=300.0, nu=0.49999, colour=[200, 80, 80])
    mats[:] = mats[:2] + [slip]
    foot['bottom'] = t; foot['min'][2] = t
    sl = copy.deepcopy(foot); sl.update(name='SlipLayer', material=2, top=t, bottom=0.0, size=0.06 * scale)
    sl['min'][2] = 0.0; sl['max'][2] = t
    vols.append(sl)
m['volumes'] = vols
m['element_size'] = min(15.0, L / 6) * scale
m['initial']['volumes_on'] = [False] * len(vols)
m['phases'][0]['volumes_on'] = [True] * len(vols)
if plate:
    p = m['plates'][0]
    p['e'] = 10.0
    p['interface'] = dict(r_inter=None, g=None, nu=None, thickness=None, k_n=1e8,
                          k_s=1.0 if smooth else 1e8, c=0.0 if smooth else 1e5, phi=0.0 if smooth else 45.0, tension=1e6)
    m['phases'][0]['plates_on'] = [True]
else:
    m['plates'] = []
    m['phases'][0]['plates_on'] = []
json.dump(m, open(out, 'w'), indent=1)
print('written', out, 'volumes', [v['name'] for v in vols], 'global size', m['element_size'])
