"""Generate Tellus3D projects (quarter model) of a rigid circular footing (a = 1 m) on a weightless elastic soil.
usage: python3 gen2.py base.tellus3d out.tellus3d L h_global "R1:h1,R2:h2,..." h_near smooth(0/1)
  L        extent of the quarter model in x, y and depth [m]
  h_global element size outside the refinement clusters [m]
  R:h      nested soil clusters [0,R]x[0,R]x[-R,0] with element size h (listed from the outermost inwards;
           a later cluster lies over the earlier ones)
  h_near   element size of the footing block and slip layer
  smooth   1: a 0.03 m thick layer (E = 300 kPa, nu = 0.49999: G = 100 kPa, K = 5e6 kPa) between the
           rigid block and the soil, which transmits normal stress but practically no shear (smooth base);
           0: rigid block bonded directly to the soil (rough base)
The rigid block (E = 2e8 kPa) is loaded by a point load P/4 = 78.54 kN at its top on the axis.
"""
import json, sys, math, copy

base, out, L, hg, zones, hn, smooth = sys.argv[1:8]
L, hg, hn, smooth = float(L), float(hg), float(hn), int(smooth)
m = json.load(open(base))
m['extent'] = [0.0, 0.0, L, L]
m['boreholes'][0].update(x=L / 2, y=L / 2, top=0.0, thicknesses=[L])
m['refine'] = []
m['plates'] = []
m['element_size'] = hg

import os
RINGS = [float(r) for r in os.environ.get('RINGS', '0.2,0.4,0.6,0.75,0.88,1.0').split(',')]
NSEG = [int(k) for k in os.environ.get('NSEG', '4,8,12,16,20,24').split(',')]


def arc(r, n):
    return [[round(r * math.cos(math.pi / 2 * i / n), 6), round(r * math.sin(math.pi / 2 * i / n), 6)] for i in range(n + 1)]


def ring_plans():
    """the quarter disc split into a centre sector and annular sectors, sharing the arc points between rings"""
    plans = []
    for k, (r, n) in enumerate(zip(RINGS, NSEG)):
        if k == 0:
            plans.append([[0.0, 0.0]] + arc(r, n))
        else:
            plans.append(arc(r, n) + arc(RINGS[k - 1], NSEG[k - 1])[::-1])
    return plans


foot0 = [v for v in m['volumes'] if v['name'] == 'FootingBlock'][0]
tmpl = [v for v in m['volumes'] if v['name'] != 'FootingBlock'][0]
mats = m['materials'][:2]
t = 0.03 if smooth else 0.0
if smooth:
    slip = copy.deepcopy(mats[1]); slip.update(name='SlipLayer', e=float(os.environ.get('SLIP_E', 300)), nu=0.49999, colour=[200, 80, 80])
    mats.append(slip)
m['materials'] = mats
vols = []
for k, pl in enumerate(ring_plans()):
    f = copy.deepcopy(foot0)
    f.update(name=f'Footing_{k}', plan=pl, size=hn, top=0.5, bottom=t, min=[0.0, 0.0, t], max=[1.0, 1.0, 0.5], material=1)
    vols.append(f)
    if smooth:
        s_ = copy.deepcopy(f); s_.update(name=f'Slip_{k}', material=2, top=t, bottom=0.0, min=[0.0, 0.0, 0.0], max=[1.0, 1.0, t])
        vols.append(s_)
nabove = len(vols)
zl = [tuple(map(float, z.split(':'))) for z in zones.split(',')]
zl = [z for z in zl if z[0] < L]
# disjoint pieces: innermost box, then for each outer zone the shell between it and the next inner one,
# as an L-shaped prism (beside the inner box) and a square slab (below it)
for k, (R, h) in enumerate(zl):
    Ri = zl[k + 1][0] if k + 1 < len(zl) else None
    if Ri is None:
        pieces = [(f'R{R:g}', [[0, 0], [R, 0], [R, R], [0, R]], 0.0, -R)]
    else:
        pieces = [(f'R{R:g}a', [[Ri, 0], [R, 0], [R, R], [0, R], [0, Ri], [Ri, Ri]], 0.0, -Ri),
                  (f'R{R:g}b', [[0, 0], [R, 0], [R, R], [0, R]], -Ri, -R)]
    for name, pl, top, bot in pieces:
        v = copy.deepcopy(tmpl)
        xs = [p[0] for p in pl]; ys = [p[1] for p in pl]
        v.update(name=name, min=[min(xs), min(ys), bot], max=[max(xs), max(ys), top], plan=pl, top=top, bottom=bot, size=h, material=0)
        vols.append(v)
m['volumes'] = vols
m['initial']['volumes_on'] = [False] * nabove + [True] * (len(vols) - nabove)
m['phases'][0]['volumes_on'] = [True] * len(vols)
m['phases'][0]['plates_on'] = []
json.dump(m, open(out, 'w'), indent=1)
print('written', out, [(v['name'], v['size']) for v in vols], 'global', hg)
