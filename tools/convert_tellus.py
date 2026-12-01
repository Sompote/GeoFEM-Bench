"""Turn a Tellus3D project file into a software-neutral problem description (problem.json).

Only geometry, soil and structural parameters, water conditions and the construction
sequence are kept. Program-specific settings (colours, mesh options, solver switches) are
dropped, model names are mapped to their standard names, and each stage is written as a list
of plain-language changes relative to the previous stage.
"""
import json
import sys

MODEL = {"mohr_coulomb": "Mohr-Coulomb", "hardening_soil": "Hardening Soil (Schanz et al. 1999)",
         "hs_small": "Hardening Soil small-strain (Benz 2007)", "soft_soil": "Soft Soil (modified Cam-clay type, Brinkgreve 1994)",
         "soft_soil_creep": "Soft Soil Creep (Vermeer & Neher 1999)", "linear_elastic": "linear elastic"}
UNITS = {"gamma_unsat": "kN/m3", "gamma_sat": "kN/m3", "e": "kPa", "c": "kPa", "phi": "deg", "psi": "deg",
         "k_h": "m/day", "k_v": "m/day", "e50_ref": "kPa", "eoed_ref": "kPa", "eur_ref": "kPa", "p_ref": "kPa",
         "g0_ref": "kPa", "pop": "kPa", "d": "m", "w": "kN/m2 (plate weight per area)"}


def clean(o):
    if isinstance(o, dict):
        return {k: clean(v) for k, v in o.items() if v is not None and k not in ("colour",)}
    if isinstance(o, list):
        return [clean(v) for v in o]
    return o


def material(m):
    out = {"name": m["name"], "model": MODEL.get(m["model"], m["model"]), "drainage": m.get("drainage", "drained")}
    for k in ("gamma_unsat", "gamma_sat", "e", "nu", "c", "phi", "psi", "k0", "k_h", "k_v"):
        if m.get(k) is not None:
            out[k] = m[k]
    if m.get("hs"):
        out["hardening_soil"] = clean(m["hs"])
    if m.get("ssc"):
        out["soft_soil"] = clean(m["ssc"])
    if m["model"] in ("hardening_soil", "hs_small", "soft_soil", "soft_soil_creep"):
        out.pop("e", None)
    return out


def stage_changes(prev, ph, d):
    ch = []
    names = {"volumes_on": [v["name"] for v in d.get("volumes", [])], "plates_on": [p["name"] for p in d.get("plates", [])],
             "piles_on": [p["name"] for p in d.get("piles", [])], "layers_on": [f"layer {i}" for i in range(len(d.get("layers", [])))]}
    for key, label in (("layers_on", "soil layer"), ("volumes_on", "soil volume"), ("plates_on", "plate"), ("piles_on", "pile")):
        b = ph.get(key, [])
        a = prev.get(key) or ([False] * len(b) if key in ("plates_on", "piles_on") else [])
        for i, (x, y) in enumerate(zip(a, b)):
            if x != y:
                ch.append(f"{'place / activate' if y else 'excavate / remove'} {label} '{names[key][i] if i < len(names[key]) else i}'")
    if prev.get("head") != ph.get("head") and ph.get("head") is not None:
        ch.append(f"phreatic level to {ph['head']} m")
    for i, dr in enumerate(ph.get("drains") or []):
        names_d = [x["name"] for x in d.get("drains", [])]
        active, vac = (dr + [None, None])[:2] if isinstance(dr, list) else (dr.get("active"), dr.get("vacuum"))
        prev_dr = (prev.get("drains") or [])
        if prev_dr[i:i + 1] != [dr]:
            nm = names_d[i] if i < len(names_d) else f"drain set {i}"
            ch.append(f"drains '{nm}' {'active' if active else 'inactive'}" + (f", vacuum {vac} kPa (suction) applied at the drains" if vac else ", no vacuum"))
    if ph.get("loads"):
        ch.append(f"loads: {json.dumps(clean(ph['loads']))}")
    if ph.get("calc") == "consolidation":
        ch.append(f"consolidation for {ph.get('time', 0)} days")
    return ch


def convert(path, title, source):
    d = json.load(open(path))
    prob = {
        "title": title,
        "source": source,
        "units": "kN, m, kPa, days; z is elevation (negative downwards), ground surface at z = 0 unless stated",
        "model_extent_xy_m": d.get("extent"),
        "symmetry_note": "x = 0 and y = 0 planes are planes of symmetry where the extent starts at 0 (quarter or half model)",
        "boreholes": clean(d.get("boreholes")),
        "materials": [material(m) for m in d["materials"]],
        "layer_materials_top_down": d.get("layers"),
        "volumes": clean(d.get("volumes")),
        "plates": clean(d.get("plates")),
        "piles": clean(d.get("piles")),
        "drains": clean(d.get("drains")),
        "pore_pressure_profile_z_kPa": d.get("pore_profile"),
        "initial_state": clean(d.get("initial")),
        "stages": [],
    }
    prev = d.get("initial", {})
    for i, ph in enumerate(d["phases"]):
        prob["stages"].append({"index": i + 1, "name": ph["name"], "type": ph.get("calc"),
                               "time_days": ph.get("time") or None, "changes": stage_changes(prev, ph, d) or ["no change of geometry"]})
        prev = ph
    return {k: v for k, v in prob.items() if v not in (None, [], {})}


if __name__ == "__main__":
    print(json.dumps(convert(sys.argv[1], sys.argv[2], sys.argv[3]), indent=1))
