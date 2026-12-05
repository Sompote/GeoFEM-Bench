"""Build the Tellus3D octant model of the thick spherical shell (a=1 m, b=2 m).
- Geometry: one drawn cluster, plan = quarter disc r<=2; bottom surface = inner sphere (r<1) / z=0 (r>=1),
  top surface = outer sphere; both given as point sets (piecewise linear), which include the load points.
- Symmetry: x=0, y=0, z=0 planes are rollers ('normal').
- Confinement (avoid the MC tension cut-off): free water at level H acts on all exposed faces (inner and
  outer sphere) and the soil weighs gamma = gamma_w = 10 kN/m3 (dry, phreatic level below): the stress
  sigma = -gamma_w (H - z) I is then an exact isotropic equilibrium state (no deviator).
- Net internal pressure dp: radial point loads on equal-area patches of the cavity face (n^2 patches)."""
import json, math, sys, copy
src, dst = sys.argv[1], sys.argv[2]
n_in, n_top, H, h = int(sys.argv[3]), int(sys.argv[4]), float(sys.argv[5]), float(sys.argv[6])
dps = [float(v) for v in sys.argv[7].split(',')]

def patches(n, R):
    out = []
    for k in range(n):
        c0, c1 = 1 - k**2/n**2, 1 - (k+1)**2/n**2
        th = math.acos(0.5*(c0+c1)); m = 2*k+1
        A = R*R*(math.pi/2)*(c0-c1)/m
        for j in range(m):
            ph = (j+0.5)*(math.pi/2)/m
            out.append(([math.sin(th)*math.cos(ph), math.sin(th)*math.sin(ph), math.cos(th)], A))
    return out
def sph(R, th, ph): return [R*math.sin(th)*math.cos(ph), R*math.sin(th)*math.sin(ph), R*math.cos(th)]
def rnd(p): return [round(v, 6) for v in p]

inner = patches(n_in, 1.0)
# bottom surface: inner sphere at load points + pole + rings on symmetry planes + rim r=1, z=0; z=0 for 1<r<=2
bot = [[0, 0, 1.0]] + [rnd(nv) for nv, _ in inner]
nedge = n_in
for i in range(1, nedge+1):          # points along the two symmetry-plane arcs and the rim
    th = (math.pi/2)*i/nedge
    bot += [rnd(sph(1, th, 0)), rnd(sph(1, th, math.pi/2))]
for j in range(1, n_in):
    bot.append(rnd(sph(1, math.pi/2, (math.pi/2)*j/n_in)))
for R in (1.33, 1.67, 2.0):
    nj = max(4, int(round(R*math.pi/2/0.25)))
    for j in range(nj+1):
        ph = (math.pi/2)*j/nj; bot.append(rnd([R*math.cos(ph), R*math.sin(ph), 0]))
# top surface: outer sphere
top = [[0, 0, 2.0]] + [rnd([2*v for v in nv]) for nv, _ in patches(n_top, 1.0)]
nedge = n_top
for i in range(1, nedge+1):
    th = (math.pi/2)*i/nedge
    top += [rnd(sph(2, th, 0)), rnd(sph(2, th, math.pi/2))]
for j in range(1, n_top):
    top.append(rnd(sph(2, math.pi/2, (math.pi/2)*j/n_top)))
def dedup(ps):
    seen = set(); out = []
    for p in ps:
        k = (round(p[0], 4), round(p[1], 4))
        if k not in seen: seen.add(k); out.append(p)
    return out
bot, top = dedup(bot), dedup(top)
nplan = 2*n_top
plan = [[0, 0]] + [rnd([2*math.cos((math.pi/2)*j/nplan), 2*math.sin((math.pi/2)*j/nplan)]) for j in range(nplan+1)]

m = json.load(open(src))
v = m['volumes'][0]; v['plan'] = plan; v['top'] = {'points': top}; v['bottom'] = {'points': bot}
mat = m['materials'][1]; mat['gamma_unsat'] = 10.0; mat['gamma_sat'] = 10.0
m['free_water'] = H
m['element_size'] = h
m['loads'] = [{'name': f'I{i}', 'geom': {'kind': 'point', 'at': rnd(nv)}, 'dir': rnd(nv)} for i, (nv, A) in enumerate(inner)]
ph0 = copy.deepcopy(m['phases'][0]); ph0['start_from'] = None
ph0['loads'] = [[False, 0.0]]*len(inner); ph0['name'] = 'Water confinement'
phases = [ph0]
for i, dp in enumerate(dps):
    ph = copy.deepcopy(ph0); ph['name'] = f'dp={dp:g}'; ph['start_from'] = i
    ph['loads'] = [[True, dp*A] for _, A in inner]
    phases.append(ph)
m['phases'] = phases
json.dump(m, open(dst, 'w'))
print('inner loads', len(inner), 'bottom pts', len(bot), 'top pts', len(top))
