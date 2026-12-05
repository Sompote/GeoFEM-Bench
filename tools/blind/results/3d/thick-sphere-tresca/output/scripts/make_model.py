"""Build the Tellus3D octant model of the thick sphere.
Pressure on the inner (r=1) and outer (r=2) spherical faces is applied as radial point loads
on equal-area patches (n^2 patches per octant: band k has 2k+1 patches, cos(theta_k)=1-k^2/n^2).
Phase 1: uniform confining pressure q on both faces (homogeneous isotropic stress -q, no deviator).
Following phases: inner pressure q+dp, outer q  ->  dp is the net internal pressure."""
import json, math, sys, copy
src, dst = sys.argv[1], sys.argv[2]
n_in, n_out, q = int(sys.argv[3]), int(sys.argv[4]), float(sys.argv[5])
dps = [float(v) for v in sys.argv[6].split(',')]

def patches(n, R):
    out = []
    for k in range(n):
        c0, c1 = 1 - k**2/n**2, 1 - (k+1)**2/n**2
        th = math.acos(0.5*(c0+c1))
        m = 2*k+1
        A = R*R*(math.pi/2)*(c0-c1)/m
        for j in range(m):
            ph = (j+0.5)*(math.pi/2)/m
            out.append(([math.sin(th)*math.cos(ph), math.sin(th)*math.sin(ph), math.cos(th)], A))
    return out

m = json.load(open(src))
inner, outer = patches(n_in, 1.0), patches(n_out, 2.0)
print('inner', len(inner), sum(a for _, a in inner), math.pi/2, ' outer', len(outer), sum(a for _, a in outer), 2*math.pi)
loads = []
for i, (nv, A) in enumerate(inner):   # acts outwards (away from centre) on the cavity face
    loads.append({'name': f'I{i}', 'geom': {'kind': 'point', 'at': [round(v, 6) for v in nv]}, 'dir': [round(v, 6) for v in nv]})
for i, (nv, A) in enumerate(outer):   # acts inwards (pressure) on the outer face
    loads.append({'name': f'O{i}', 'geom': {'kind': 'point', 'at': [round(2*v, 6) for v in nv]}, 'dir': [round(-v, 6) for v in nv]})
m['loads'] = loads
def vals(pin, pout):
    return [[True, pin*A] for _, A in inner] + [[True, pout*A] for _, A in outer]
ph0 = copy.deepcopy(m['phases'][0]); ph0['loads'] = [[False, 0.0]]*len(loads); ph0['start_from'] = None
ph = copy.deepcopy(ph0); ph['name'] = f'Confining q={q:g}'; ph['loads'] = vals(q, q)
phases = [ph]
for i, dp in enumerate(dps):
    ph = copy.deepcopy(ph0); ph['name'] = f'dp={dp:g}'; ph['start_from'] = i; ph['loads'] = vals(q+dp, q)
    phases.append(ph)
m['phases'] = phases
json.dump(m, open(dst, 'w'))
