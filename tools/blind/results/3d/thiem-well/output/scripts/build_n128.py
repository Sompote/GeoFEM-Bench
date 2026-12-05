"""Build the Tellus3D project for the Thiem well (quarter-annulus plan model)."""
import json, math, sys
fac = float(sys.argv[1]) if len(sys.argv) > 1 else 1.0   # mesh size factor
cap = (sys.argv[2] == 'cap') if len(sys.argv) > 2 else False
out = sys.argv[3] if len(sys.argv) > 3 else 'thiem.tellus3d'
D = 10.0           # modelled slab thickness (flow is horizontal: heads independent of D)
H0, HW = 40.0, 35.0  # heads at r = R and at the well face (arbitrary, solution linear)
radii = [0.1, 0.3, 1, 3, 10, 30, 100, 300, 500]
NSEG = 128
k_aq = 1e-4 * 86400  # m/day
base = json.load(open('probe.tellus3d'))
def arc(r):
    return [[r*math.cos(0.5*math.pi*i/NSEG), r*math.sin(0.5*math.pi*i/NSEG)] for i in range(NSEG+1)]
vols = []
for i in range(len(radii)-1):
    ri, ro = radii[i], radii[i+1]
    poly = arc(ro) + arc(ri)[::-1]
    poly = [[round(x, 6), round(y, 6)] for x, y in poly]
    size = min(0.4*ri, 10.0)*fac
    vols.append({"name": f"A{i}", "min": [0, 0, 0], "max": [ro, ro, D], "material": 0,
                 "plan": poly, "top": D, "bottom": 0.0, "size": size})
mats = base['materials']
mats[0].update({"name": "Aquifer", "model": "linear_elastic", "e": 1e5, "nu": 0.25,
                "k_h": k_aq, "k_v": k_aq, "gamma_sat": 20, "gamma_unsat": 20})
mats[1].update({"name": "Confining", "model": "linear_elastic", "e": 1e5, "nu": 0.25,
                "k_h": 1e-7, "k_v": 1e-7})
if cap:
    for i in range(len(radii)-1):
        v = dict(vols[i]); v = json.loads(json.dumps(v))
        v.update({"name": f"C{i}", "material": 1, "bottom": {"on": f"A{i}", "face": "top", "offset": 0.0},
                  "top": 1.5*D, "size": min(2*v["size"], 10.0*fac)})
        vols.append(v)
R = 500.0; e = 0.2
pools = [{"name": "Outer1", "rect": [e, 0, R, R]}, {"name": "Outer2", "rect": [0, e, R, R]},
         {"name": "Well", "rect": [0, 0, e, e]}]
n = len(vols)
m = base
m.update({"element_size": 10*fac, "extent": [0, 0, R, R], "volumes": vols, "materials": mats, "pools": pools})
m['initial'].update({"volumes_on": [True]*n, "head": H0, "seepage": False, "pools": [[False, H0]]*3})
ph = m['phases'][0]
ph.update({"name": "Steady pumping", "volumes_on": [True]*n, "seepage": True, "head": H0,
           "pools": [[True, H0], [True, H0], [True, HW]]})
json.dump(m, open(out, 'w'), indent=1)
print(out, n, 'clusters')
