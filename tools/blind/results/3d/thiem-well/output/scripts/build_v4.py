"""Tellus3D project for the Thiem well, v4: ONE aquifer cluster (quarter annulus
0.1 m <= r <= 500 m) + ONE low-permeability cap cluster; mesh graded with nested
refinement boxes around the well (structured background grid, conforming mesh)."""
import json, math, sys
fac = float(sys.argv[1]) if len(sys.argv) > 1 else 1.0
out = sys.argv[2] if len(sys.argv) > 2 else 'v4.tellus3d'
D = float(sys.argv[3]) if len(sys.argv) > 3 else 10.0     # modelled aquifer thickness
NSEG = int(sys.argv[4]) if len(sys.argv) > 4 else 64
H0, HW = 40.0, 35.0
RW, R = 0.1, 500.0
k_aq = 1e-4 * 86400
base = json.load(open('probe.tellus3d'))
def arc(r):
    return [[round(r*math.cos(0.5*math.pi*i/NSEG), 6), round(r*math.sin(0.5*math.pi*i/NSEG), 6)] for i in range(NSEG+1)]
poly = arc(R) + arc(RW)[::-1]
mats = base['materials']
mats[0].update({"name": "Aquifer", "model": "linear_elastic", "e": 1e5, "nu": 0.25, "k_h": k_aq, "k_v": k_aq,
                "gamma_sat": 20, "gamma_unsat": 20})
mats[1].update({"name": "Confining", "model": "linear_elastic", "e": 1e5, "nu": 0.25, "k_h": 1e-7, "k_v": 1e-7})
vols = [{"name": "Aquifer", "min": [0, 0, 0], "max": [R, R, D], "material": 0, "plan": poly, "top": D, "bottom": 0.0},
        {"name": "Cap", "min": [0, 0, D], "max": [R, R, 1.5*D], "material": 1, "plan": poly,
         "top": 1.5*D, "bottom": {"on": "Aquifer", "face": "top", "offset": 0.0}}]
# nested refinement boxes: spacing ~ 0.3 x distance from the well
boxes = [(0.3, 0.03), (1, 0.1), (3, 0.3), (10, 1.0), (30, 3.0), (100, 10.0)]
refine = [{"name": f"Ref{i}", "min": [0, 0, 0], "max": [b, b, 1.5*D], "size": s*fac} for i, (b, s) in enumerate(boxes)]
def facet_rects(r, grow):
    pts = arc(r); res = []
    for i in range(NSEG):
        (x1, y1), (x2, y2) = pts[i], pts[i+1]
        res.append({"name": f"Outer{i}", "rect": [round(min(x1, x2) - 0.01, 6), round(min(y1, y2) - 0.01, 6),
                                                  round(max(x1, x2) + grow, 6), round(max(y1, y2) + grow, 6)]})
    return res
pools = facet_rects(R, 5.0) + [{"name": "Well", "rect": [0, 0, round(RW*1.001, 6), round(RW*1.001, 6)]}]
levels = [[True, H0]]*(len(pools)-1) + [[True, HW]]
m = base
m.update({"element_size": 30*fac, "extent": [0, 0, R, R], "volumes": vols, "materials": mats,
          "pools": pools, "refine": refine})
m['initial'].update({"volumes_on": [True]*2, "head": H0, "seepage": False, "pools": [[False, H0]]*len(pools)})
m['phases'][0].update({"name": "Steady pumping", "volumes_on": [True]*2, "seepage": True, "head": H0, "pools": levels})
json.dump(m, open(out, 'w'), indent=1)
print(out)
