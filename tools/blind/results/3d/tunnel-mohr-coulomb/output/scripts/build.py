"""Build Tellus3D project files for the circular tunnel benchmark (plane-strain slice, axis along y).
usage: build.py out.tellus3d --full/--half --model mohr_coulomb|linear_elastic [--W 0.25 --d 0.1 --dth 5 --ring 0.1 --near 0.2 --mid 0.5 --far 1.5 --L 60]
Caquot-shifted problem: p0' = p0 - pi = 1900 kPa, pi' = 0, c' = c + pi tan(phi)."""
import json, math, argparse, copy
import numpy as np
ap = argparse.ArgumentParser()
ap.add_argument('out'); ap.add_argument('--full', action='store_true')
ap.add_argument('--model', default='mohr_coulomb')
ap.add_argument('--W', type=float, default=0.25); ap.add_argument('--d', type=float, default=0.1)
ap.add_argument('--dth', type=float, default=5.0); ap.add_argument('--ring', type=float, default=0.1)
ap.add_argument('--near', type=float, default=0.2); ap.add_argument('--mid', type=float, default=0.5)
ap.add_argument('--far', type=float, default=1.5); ap.add_argument('--L', type=float, default=60.0)
ap.add_argument('--zlev', default='4,8,18'); ap.add_argument('--zsize', default='0.1,0.3,0.6'); ap.add_argument('--arc', type=float, default=0.0); ap.add_argument('--mcz', type=float, default=18)
ap.add_argument('--pi', type=float, default=0.0); ap.add_argument('--stages', default=''); ap.add_argument('--loadpath', default='')
ap.add_argument('--p', type=float, default=1900.0); ap.add_argument('--c', type=float, default=150 + 100*math.tan(math.radians(25)))
a = ap.parse_args()
R = 3.0; L = a.L; zc = L; H = 2*L; W = a.W; d = a.d
# circle points (crown -> springline), avoid narrow columns
ths = list(np.arange(0, 90, a.dth)) + [90.0]
xc = [R*math.sin(math.radians(t)) for t in ths]
keep = [0]
for i in range(1, len(xc)):
    if xc[i] - xc[keep[-1]] >= 0.4*d: keep.append(i)
    elif i == len(xc) - 1: keep[-1] = i
xc = [round(xc[i], 5) for i in keep]
lo = [[x, round(zc - math.sqrt(max(R*R - x*x, 0)), 5)] for x in xc]
up = [[x, round(2*zc - z, 5)] for x, z in lo]
g = list(np.arange(0, 7.5, d)) + list(np.arange(7.5, 12, 2.5*d)) + list(np.arange(12, 20, 5*d)) + list(np.arange(20, L, a.far)) + [L]
g = [round(x, 4) for x in g]
xs = sorted(set(xc) | {x for x in g if x == 0 or all(abs(x - c) >= 0.4*d for c in xc)})
def mirror(pts):
    o = sorted([[-p[0], p[1]] for p in pts if p[0] > 0] + pts)
    return o
if a.full:
    xs = sorted(set([-x for x in xs] + xs)); lo = mirror(lo); up = mirror(up)
x0 = -L if a.full else 0.0
plan = [[x, 0.0] for x in xs] + [[x, W] for x in reversed(xs)]
def rect(x1, x2): return [[x1, 0.0], [x2, 0.0], [x2, W], [x1, W]]
xr = (lambda r: (-r if a.full else 0.0, r))
mat0 = {"name": "Ground_MC", "colour": [230, 200, 120], "model": a.model, "gamma_unsat": 0.0, "gamma_sat": 0.0, "e": 200000.0, "nu": 0.3,
        "c": a.c, "phi": 25.0, "psi": 0.0, "k0": None, "hs": None, "ssc": None, "drainage": "drained", "k_h": 1.0, "k_v": 1.0, "rayleigh": [0.0, 0.0]}
mat1 = dict(mat0, name="Ground_elastic_far", colour=[150, 170, 210], model="linear_elastic")
zl = [float(v) for v in a.zlev.split(',')]   # half-heights of horizontal layer boundaries around the axis
sz = [float(v) for v in a.zsize.split(',')]  # element size per band (inner -> outer)
vols = [{"name": "Far", "min": [x0, 0, 0], "max": [L, W, H], "material": 1, "plan": plan, "top": H, "bottom": 0.0, "size": a.far}]
def arc_surface(Rb, h0, sign):
    """z = zc + sign*max(sqrt(Rb^2-x^2), h0) sampled at the plan columns (full plan width)."""
    pts = []
    for x in xs:
        v = max(math.sqrt(max(Rb*Rb - x*x, 0.0)), h0)
        pts.append([x, round(zc + sign*v, 5)])
    return {"section": {"along": "x", "points": pts}}
for i in range(len(zl)-1, -1, -1):
    h = zl[i]
    top, bot = zc+h, zc-h
    if i == 0 and a.arc > 0:
        top, bot = arc_surface(a.arc, h, +1), arc_surface(a.arc, h, -1)
    vols.append({"name": f"Band{i}", "min": [x0, 0, zc-max(h, a.arc)], "max": [L, W, zc+max(h, a.arc)], "material": 0 if h <= a.mcz else 1,
                 "plan": plan, "top": top, "bottom": bot, "size": sz[i]})
vols.append({"name": "Core", "min": [xr(3)[0], 0, zc-3], "max": [3, W, zc+3], "material": 0, "plan": rect(*xr(3)),
     "top": {"section": {"along": "x", "points": up}}, "bottom": {"section": {"along": "x", "points": lo}}, "size": a.ring})

loads = [{"name": "TopP", "geom": {"kind": "surface", "rect": [x0, 0.0, L, W], "z": H}, "dir": [0, 0, 1]},
         {"name": "BotP", "geom": {"kind": "surface", "rect": [x0, 0.0, L, W], "z": 0.0}, "dir": [0, 0, 1]},
         {"name": "SideP", "geom": {"kind": "side", "axis": 0, "at": L, "span": [0.0, W], "zs": [0.0, H]}, "dir": [1, 0, 0]}]
lv = [[True, -a.p], [True, a.p], [True, -a.p]]
if a.full:
    loads.append({"name": "SideM", "geom": {"kind": "side", "axis": 0, "at": -L, "span": [0.0, W], "zs": [0.0, H]}, "dir": [-1, 0, 0]})
    lv.append([True, -a.p])
# internal support pressure as lumped nodal loads (corner nodes only, so the mesh is unchanged) on the wall (6-node triangle faces:
# corner nodes 0, mid-side nodes 1/3 of each triangle's force; per wall strip: chord mid-points (y=0, y=W) F/6 each,
# strip centre F/3, mid-height node on each strip edge F/6 from each adjacent strip)
ptl = []
if a.pi > 0:
    half = [p for p in up if p[0] >= 0]            # crown -> springline (x ascending)
    lower = [p for p in lo if p[0] >= 0]
    poly = half + list(reversed(lower))[1:]          # crown -> springline -> invert (right half)
    polys = [poly]
    if a.full:
        lh = [[-p[0], p[1]] for p in poly]
        polys.append(lh)
    for P in polys:
        edge_load = {}
        for k in range(len(P)-1):
            (x1, z1), (x2, z2) = P[k], P[k+1]
            lk = math.hypot(x2-x1, z2-z1); F = a.pi*lk*W
            nx, nz = (z2-z1)/lk, -(x2-x1)/lk          # a normal of the chord
            mx, mz = (x1+x2)/2, (z1+z2)/2
            if nx*(mx-0.0) + nz*(mz-zc) < 0: nx, nz = -nx, -nz   # point away from the tunnel centre (onto the soil)
            for (xx, zz) in ((x1, z1), (x2, z2)):      # lumped: F/4 to each corner of the wall strip
                key = (round(xx, 6), round(zz, 6))
                e = edge_load.setdefault(key, [0.0, 0.0])
                e[0] += F/4*nx; e[1] += F/4*nz
        for (xx, zz), (fx, fz) in edge_load.items():
            f = math.hypot(fx, fz)
            for yy in (0.0, W):
                ptl.append(((xx, yy, zz), f, (fx/f, fz/f)))
    for i, (at, f, (nx, nz)) in enumerate(ptl):
        loads.append({"name": f"pi{i}", "geom": {"kind": "point", "at": list(at)}, "dir": [nx, 0.0, nz]})
    print("support point loads:", len(ptl), "sum |F| =", round(sum(f for _, f, _ in ptl), 3))
dyn = {"time": 1.0, "dt": None, "newmark": [0.25, 0.5], "x_min": "viscous", "x_max": "viscous", "y_min": "viscous", "y_max": "viscous", "base": "viscous",
       "relaxation": [1.0, 1.0], "base_x": None, "base_y": None, "base_z": None, "base_scale": 9.81, "loads": [], "bedrock": None}
def phase(name, on, pil=False, scale=1.0):
    L_ = copy.deepcopy(lv) + [[pil, f*scale if pil else 0.0] for (_, f, _) in ptl]
    return {"name": name, "calc": "plastic", "start_from": None, "layers_on": [], "volumes_on": on, "loads": L_, "plates_on": [], "piles_on": [],
            "tunnels": [], "drains": [], "head": -1000.0, "from_boreholes": False, "time": 0.0, "seepage": False, "pools": [], "calculate": True, "dynamic": copy.deepcopy(dyn)}
m = {"format": "tellus3d-project", "version": 1, "extent": [x0, 0.0, L, W], "materials": [mat0, mat1], "layers": [], "boreholes": [], "loads": loads,
     "plates": [], "piles": [], "tunnels": [], "drains": [], "pools": [], "open_sides": [False]*5,
     "initial": {"method": "k0", "head": -1000.0, "from_boreholes": False, "layers_on": [], "volumes_on": [True]*len(vols), "seepage": False, "pools": []},
     "phases": [phase("InSitu", [True]*len(vols))] + [phase(f"Excavate_pi{int(q)}" if a.stages else "Excavate", [True]*(len(vols)-1) + [False], a.pi > 0, q/a.pi if a.pi > 0 else 1) for q in ([float(v) for v in a.stages.split(",")] if a.stages else [a.pi])],
     "element_size": a.far, "refine": [], "pore_profile": [], "free_water": None, "signals": [], "monitors": [],
     "sides": {"x_min": "free" if a.full else "normal", "x_max": "free", "y_min": "normal", "y_max": "normal", "bottom": "free"},
     "supports": [{"name": "PinTop", "line": [[x0, 0.0], [x0, W]], "z": [H-1.5, H], "condition": "fixed"}],
     "volumes": vols}
if a.loadpath:
    # hole present from the start; far-field pressure raised in stages (same final state as unloading the cavity)
    ph = []
    for q in [float(v) for v in a.loadpath.split(",")]:
        P = phase(f"Load_p{int(q)}", [True]*(len(vols)-1) + [False])
        P["loads"][0][1] = -q; P["loads"][1][1] = q; P["loads"][2][1] = -q
        if a.full: P["loads"][3][1] = -q
        ph.append(P)
    m["phases"] = ph
    m["initial"]["volumes_on"] = [True]*(len(vols)-1) + [False]
json.dump(m, open(a.out, 'w'), indent=1)
print("written", a.out, "circle pts", len(lo), "plan cols", len(xs))
