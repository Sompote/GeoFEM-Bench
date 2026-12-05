"""Build the Tellus3D project for the Thiem well (quarter-annulus plan model)."""
import json, math, sys, os
fac = float(sys.argv[1]) if len(sys.argv) > 1 else 1.0   # mesh size factor
cap = sys.argv[2] if len(sys.argv) > 2 else 'nocap'   # nocap | cap (all rings) | cap0 (cap on the first ring only)
WELLF = float(sys.argv[4]) if len(sys.argv) > 4 else 1.001
POOLS = sys.argv[5] if len(sys.argv) > 5 else 'big'   # big: 3 rectangles covering the model; facets
CAPF = float(sys.argv[6]) if len(sys.argv) > 6 else 1.0
out = sys.argv[3] if len(sys.argv) > 3 else 'thiem.tellus3d'
D = 10.0           # modelled slab thickness (flow is horizontal: heads independent of D)
H0, HW = 40.0, 35.0  # heads at r = R and at the well face (arbitrary, solution linear)
radii = [0.1, 0.3, 1, 3, 10, 30, 100, 300, 500]
NSEG = 32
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
if cap != 'nocap':
    for i in (range(len(radii)-1) if cap == 'cap' else [0]):
        v = dict(vols[i]); v = json.loads(json.dumps(v))
        v.update({"name": f"C{i}", "material": 1, "bottom": {"on": f"A{i}", "face": "top", "offset": 0.0},
                  "top": 1.5*D, "size": v["size"]*CAPF})
        vols.append(v)
R = 500.0
def facet_rects(r, inward, outward, tag):
    """one water body per polygon facet of the arc r: the facet's bounding box,
    grown by 'inward' towards the well axis side that holds no soil and by a tiny
    'outward' margin into the soil, so no internal cluster face lies inside it"""
    pts = arc(r); out = []
    for i in range(NSEG):
        (x1, y1), (x2, y2) = pts[i], pts[i+1]
        x0, x1b = min(x1, x2), max(x1, x2); y0, y1b = min(y1, y2), max(y1, y2)
        if tag == 'Outer':   # soil inside (smaller r): grow outward (no soil there)
            out.append({"name": f"{tag}{i}", "rect": [round(x0 - outward, 6), round(y0 - outward, 6),
                        round(x1b + inward, 6), round(y1b + inward, 6)]})
        else:                # well: soil outside (larger r): grow towards the axis
            out.append({"name": f"{tag}{i}", "rect": [round(max(x0 - inward, 0), 6), round(max(y0 - inward, 0), 6),
                        round(x1b + outward, 6), round(y1b + outward, 6)]})
    return out
outer = facet_rects(R, 5.0, 0.01, 'Outer')
well = [{"name": "Well", "rect": [0, 0, round(radii[0]*WELLF, 6), round(radii[0]*WELLF, 6)]}]
pools = outer + well
if POOLS == 'facet02':
    well = [{"name": "Well", "rect": [0, 0, 0.2, 0.2]}]
    pools = outer + well
if POOLS == 'big':
    e = float(os.environ.get("EWB", "0.2"))
    outer = [{"name": "Outer1", "rect": [e, 0, R, R]}, {"name": "Outer2", "rect": [0, e, R, R]}]
    well = [{"name": "Well", "rect": [0, 0, e, e]}]
    pools = outer + well
levels = [[True, H0]]*len(outer) + [[True, HW]]*len(well)
n = len(vols)
m = base
m.update({"element_size": 10*fac, "extent": [0, 0, R, R], "volumes": vols, "materials": mats, "pools": pools})
m['initial'].update({"volumes_on": [True]*n, "head": H0, "seepage": False, "pools": [[False, H0]]*len(pools)})
ph = m['phases'][0]
ph.update({"name": "Steady pumping", "volumes_on": [True]*n, "seepage": True, "head": H0,
           "pools": levels})
json.dump(m, open(out, 'w'), indent=1)
print(out, n, 'clusters')
