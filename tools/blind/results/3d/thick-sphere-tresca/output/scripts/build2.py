"""Tellus3D octant model of the thick spherical shell (a=1 m, b=2 m), load at surface vertices.
Usage: build2.py base.tellus3d out.tellus3d N_theta_inner N_theta_outer H h dp1,dp2,...
- Cluster 'Shell': plan = quarter disc r<=2; bottom surface = inner sphere (plan r<1) and z=0 (1<=r<=2);
  top = outer sphere. Surfaces are piecewise linear through vertices on a theta-phi grid
  (N_theta rings, ring i has ~N_theta*sin(theta) intervals in phi) -> nearly uniform spacing.
- Symmetry planes x=0, y=0, z=0: rollers.
- Confinement against the MC tension cut-off: free water level H on all exposed faces + soil unit weight
  gamma = gamma_w = 10 (dry, phreatic level below) -> exact isotropic state sigma = -10 (H - z) I.
- Net internal pressure dp: radial point loads at every cavity-surface vertex, value dp * tributary area
  (ring band area shared by its vertices, end vertices on symmetry planes taking half shares)."""
import json, math, sys, copy
src, dst = sys.argv[1], sys.argv[2]
Ni, No, H, h = int(sys.argv[3]), int(sys.argv[4]), float(sys.argv[5]), float(sys.argv[6])
dps = [float(v) for v in sys.argv[7].split(',')]
def rnd(p): return [round(v, 6) for v in p]

def sphere_grid(R, N):
    """vertices [(xyz, unit normal, tributary area)] on the octant of a sphere of radius R."""
    out = [([0, 0, R], [0, 0, 1], R*R*(math.pi/2)*(1-math.cos(math.pi/4/N)))]
    for i in range(1, N+1):
        th = (math.pi/2)*i/N
        t0 = th - math.pi/4/N; t1 = min(th + math.pi/4/N, math.pi/2)
        band = R*R*(math.pi/2)*(math.cos(t0)-math.cos(t1))
        m = max(1, round(N*math.sin(th)))  # intervals in phi
        for j in range(m+1):
            ph = (math.pi/2)*j/m
            w = 0.5 if j in (0, m) else 1.0
            n = [math.sin(th)*math.cos(ph), math.sin(th)*math.sin(ph), math.cos(th)]
            out.append(([R*v for v in n], n, band*w/m))
    return out

inner, outer = sphere_grid(1.0, Ni), sphere_grid(2.0, No)
Ain = sum(a for _, _, a in inner)
bot = [rnd(p) for p, _, _ in inner]
nr = max(2, round(1/h))  # rings on z=0 between r=1 and r=2
for k in range(1, nr+1):
    R = 1 + k/nr
    if k == nr: continue  # the outer rim comes from the outer grid
    m = max(2, round(R*(math.pi/2)/h))
    for j in range(m+1):
        ph = (math.pi/2)*j/m; bot.append(rnd([R*math.cos(ph), R*math.sin(ph), 0]))
rim = [rnd(p) for p, _, _ in outer if abs(p[2]) < 1e-9]
bot += rim
top = [rnd(p) for p, _, _ in outer]
plan = [[0, 0]] + [[p[0], p[1]] for p in rim]   # rim runs phi = 0 .. 90 deg

m = json.load(open(src))
v = m['volumes'][0]; v['plan'] = plan; v['top'] = {'points': top}; v['bottom'] = {'points': bot}
mat = m['materials'][1]; mat['gamma_unsat'] = 10.0; mat['gamma_sat'] = 10.0
m['free_water'] = H
m['element_size'] = h
m['loads'] = [{'name': f'I{i}', 'geom': {'kind': 'point', 'at': rnd(p)}, 'dir': rnd(n)} for i, (p, n, a) in enumerate(inner)]
ph0 = copy.deepcopy(m['phases'][0]); ph0['start_from'] = None
ph0['loads'] = [[False, 0.0]]*len(inner); ph0['name'] = 'Water confinement'
phases = [ph0]
for i, dp in enumerate(dps):
    ph = copy.deepcopy(ph0); ph['name'] = f'dp={dp:g}'; ph['start_from'] = i
    ph['loads'] = [[True, dp*a] for _, _, a in inner]
    phases.append(ph)
m['phases'] = phases
json.dump(m, open(dst, 'w'))
print('inner vertices/loads', len(inner), 'area', round(Ain, 6), 'exact', round(math.pi/2, 6), '| bottom pts', len(bot), 'top pts', len(top))
