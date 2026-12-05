"""Tellus3D octant model of the thick spherical shell (a=1 m, b=2 m) - z-level aligned surfaces.
Usage: build4.py base.tellus3d out.tellus3d N_inner_rings ds q h dp1,dp2,...
Tellus3D meshes drawn clusters in vertical columns with horizontal layers at the levels of the
surface points, so the inner and outer sphere vertices are put on the SAME set of z levels
(z = cos(theta_i) of the inner rings, theta_i = i*90/N), plus extra levels above z = 1 for the outer cap.
- Symmetry planes x=0, y=0, z=0: rollers ('normal').
- Confinement against the Mohr-Coulomb tension cut-off: radial point loads q x tributary area on BOTH faces
  (argument H = q): isotropic state sigma = -q I; weightless soil.
- Net internal pressure dp: radial point loads at the cavity-surface vertices, dp x tributary area."""
import json, math, sys, copy
src, dst = sys.argv[1], sys.argv[2]
N, ds, H, h = int(sys.argv[3]), float(sys.argv[4]), float(sys.argv[5]), float(sys.argv[6])
dps = [float(v) for v in sys.argv[7].split(',')]
def rnd(p): return [round(v, 6) for v in p]
def ring(R, z, nphi):
    r = math.sqrt(max(R*R - z*z, 0))
    if r < 1e-9: return [[0, 0, z]]
    return [[r*math.cos((math.pi/2)*j/nphi), r*math.sin((math.pi/2)*j/nphi), z] for j in range(nphi+1)]
def nphi_for(r): return max(1, round(r*(math.pi/2)/ds))

zin = [math.cos((math.pi/2)*i/N) for i in range(N+1)]   # 1 ... 0
zin[-1] = 0.0
# inner sphere vertices + tributary areas (ring band in theta, shared equally, half at the ends)
inner = []
for i, z in enumerate(zin):
    th = (math.pi/2)*i/N
    t0 = max(th - math.pi/4/N, 0); t1 = min(th + math.pi/4/N, math.pi/2)
    band = (math.pi/2)*(math.cos(t0) - math.cos(t1))
    pts = ring(1.0, z, nphi_for(math.sin(th)))
    m = len(pts) - 1
    for j, p in enumerate(pts):
        w = 1.0 if m == 0 else ((0.5 if j in (0, m) else 1.0)/m)
        n = [p[0], p[1], p[2]]
        inner.append((p, n, band*w))
# outer sphere: same levels below z=1, then levels up to the pole at spacing ~ds along the arc
zout = sorted(set([round(z, 9) for z in zin]))
th1 = math.acos(1/2)                     # theta of z=1 on the outer sphere
k = max(1, round(2*th1/ds))
zout += [2*math.cos(th1*(1 - j/k)) for j in range(1, k+1)]
top = []; outer = []
ths = [math.acos(min(z/2, 1)) for z in zout]          # polar angles of the outer rings (pi/2 ... 0)
for k_, z in enumerate(zout):
    r = math.sqrt(max(4 - z*z, 0)); pts = ring(2.0, z, nphi_for(r)); top += pts
    th = ths[k_]
    ta = ths[k_-1] if k_ > 0 else th          # neighbour towards the equator
    tb = ths[k_+1] if k_+1 < len(ths) else th # neighbour towards the pole
    t1 = 0.5*(th + ta); t0 = 0.5*(th + tb)    # band [t0, t1]
    band = 4*(math.pi/2)*(math.cos(t0) - math.cos(t1))
    mm = len(pts) - 1
    for j, p in enumerate(pts):
        w = 1.0 if mm == 0 else ((0.5 if j in (0, mm) else 1.0)/mm)
        outer.append((p, [-c/2 for c in p], band*w))
bot = [p for p, _, _ in inner]
nr = max(2, round(1/ds))
for kk in range(1, nr):
    R = 1 + kk/nr; bot += [[R*math.cos((math.pi/2)*j/nphi_for(R)), R*math.sin((math.pi/2)*j/nphi_for(R)), 0] for j in range(nphi_for(R)+1)]
rim = ring(2.0, 0.0, nphi_for(2.0)); bot += rim
plan = [[0, 0]] + [[p[0], p[1]] for p in rim]
m = json.load(open(src))
v = m['volumes'][0]; v['plan'] = [rnd(p) for p in plan]; v['top'] = {'points': [rnd(p) for p in top]}; v['bottom'] = {'points': [rnd(p) for p in bot]}
mat = m['materials'][1]; mat['gamma_unsat'] = 0.0; mat['gamma_sat'] = 0.0
m['free_water'] = None; q = H; m['element_size'] = h
m['loads'] = [{'name': f'I{i}', 'geom': {'kind': 'point', 'at': rnd(p)}, 'dir': rnd(n)} for i, (p, n, a) in enumerate(inner)] + \
             [{'name': f'O{i}', 'geom': {'kind': 'point', 'at': rnd(p)}, 'dir': rnd(n)} for i, (p, n, a) in enumerate(outer)]
nL = len(inner) + len(outer)
def vals(pi, po): return [[True, pi*a] for _, _, a in inner] + [[True, po*a] for _, _, a in outer]
ph0 = copy.deepcopy(m['phases'][0]); ph0['start_from'] = None
ph0['loads'] = vals(q, q); ph0['name'] = f'Confinement q={q:g}'
phases = [ph0]
for i, dp in enumerate(dps):
    ph = copy.deepcopy(ph0); ph['name'] = f'dp={dp:g}'; ph['start_from'] = i
    ph['loads'] = vals(q+dp, q); phases.append(ph)
m['phases'] = phases
json.dump(m, open(dst, 'w'))
print('loads', len(inner), len(outer), 'outer area', round(sum(a for _,_,a in outer),5), round(2*math.pi,5), 'area', round(sum(a for _, _, a in inner), 6), 'pi/2', round(math.pi/2, 6), '| bot', len(bot), 'top', len(top), '| z levels', len(zout))
